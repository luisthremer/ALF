#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Stored decisions of the CPU code for every model and every kind of move, against the present build.

CPU and GPU share one acceptance rule and one update order, so breaking either breaks both and they still agree with each
other. A forced replay takes the decision from its file, and exact results cannot see another update order. The judge is
therefore the record of the unbroken CPU code in decision_records/<case>.<generator>.txt.

A record holds four walkers with walker_group_size = 4. The same record judges four groups of one walker, and walker 0 alone
(N_walkers = 1). Today only the cases of GROUP_ROUTE update the four walkers as a real group, with one slot call per group.
The others loop over the walkers inside the group, so for them width 4 says nothing about a grouped decision. The info file
must name the expected route; a case that changes its route fails until GROUP_ROUTE is changed.

Every kind of move in a record has accepted and rejected proposals, and at least one decision that a 25 % larger weight would
turn, so that a wrong acceptance cannot pass because the record is too short. Where ALF refuses four walkers the record holds
one walker and the text of the refusal: lifting the refusal fails this test until the case is recorded for four walkers.

For each case and generator: the trace has every kind of move the case names and agrees with the record
(decision_trace.first_difference: visits, draws and decisions exactly, numbers within 1e-10); the checkpoints equal those
of --production byte for byte (tracing changes no field and no draw). The phase check in the info file must be a number,
also after HMC and global MALA moves whose weight ratio underflows (FAR_MOVES, luisthremer/ALF#526).

decision_records/PROVENANCE.json names the commit, compiler and libraries of each record. The comparison ignores it; the test
only requires that it names every record file and no other.

usage: decision_records.py <traced ALF> [--production ALF.out] [--build serial|mpi|tempering] [--launcher "mpirun ..."]
                           [--gpu-build] [--rng fortran|philox] [--cases a,b]
                           [--record --toolchain <name in PROVENANCE.json>]

--record writes the records of the chosen cases after two identical runs. Use it only with the unbroken CPU code (GPU=none,
gfortran for the Fortran generator), and say in the commit why the old record is wrong.
"""
import argparse
import json
from pathlib import Path
import re
import sys
import tempfile

import decision_trace
from decision_trace import TraceError, require
from walker_gate import execute, group_report, make_text, prepare, with_group

HERE = Path(__file__).resolve().parent
START = HERE.parents[1] / "Scripts_and_Parameters_files" / "Start"
RECORDS = HERE / "decision_records"
PROVENANCE = RECORDS / "PROVENANCE.json"
SEEDS = (814342, 7253, 919131, 55511)      # one line per walker
COMMON = dict(NSweep=1, NBin=1, Ltau=0, Nwrap=2, Dtau=0.1, Beta=0.4, L1=2, L2=2)
REFUSED_CONTINUOUS = "N_walkers > 1 is not supported (yet) with Langevin, HMC or MALA updates."

CHAIN = dict(Model="Hubbard", Lattice_type="N_leg_ladder", L1=4, L2=1)
CONTINUOUS = dict(CHAIN, Continuous=True, Mz=False, Amplitude=4.0)
# name: (parameters, kinds of move that must appear, refusal of four walkers)
CASES = {
    "hubbard_mz": (dict(CHAIN, Mz=True), ["local"], None),
    "hubbard_su2": (dict(CHAIN, Mz=False), ["local"], None),
    "hubbard_continuous": (CONTINUOUS, ["local"], None),
    "hubbard_global": (dict(CONTINUOUS, Global_moves=True, N_Global=8, ham_U=8.0), ["local", "global"], None),
    "hubbard_global_tau": (dict(CONTINUOUS, Global_tau_moves=True, N_Global_tau=2, Nt_sequential_start=1,
                                Nt_sequential_end=4), ["local", "global_tau"], None),
    "hubbard_hmc": (dict(CONTINUOUS, HMC=True, Leapfrog_steps=3, N_HMC_sweeps=30, Delta_t_Langevin_HMC=0.9), ["local", "hmc"], REFUSED_CONTINUOUS),
    "hubbard_mala_seq": (dict(CONTINUOUS, Sequential_MALA=True, Delta_t_MALA_sequential=1.0,
                              Max_Force_MALA_sequential=10.0), ["mala_seq"], REFUSED_CONTINUOUS),
    "hubbard_mala_gtau": (dict(CONTINUOUS, Global_tau_MALA_moves=True, N_Global_tau_MALA=3, Nt_sequential_start=1,
                               Nt_sequential_end=4, Delta_t_MALA_global_tau=1.0, Max_Force_MALA_global_tau=10.0), ["local", "mala_gtau"], REFUSED_CONTINUOUS),
    "hubbard_mala_global": (dict(CONTINUOUS, Global_MALA_moves=True, N_Global_MALA_sweeps=30, Delta_t_MALA_global=0.4,
                                 Max_Force_MALA_global=10.0), ["local", "mala_global"],
                            REFUSED_CONTINUOUS),
    "plain_vanilla": (dict(Model="Hubbard_Plain_Vanilla", Lattice_type="Square"), ["local"], None),
    "kondo": (dict(Model="Kondo", Lattice_type="Bilayer_square", Ham_Uf=1.0, Beta=0.2), ["local"], None),
    "tv": (dict(Model="tV", Lattice_type="Square", N_SUN=1, Ham_V=-1.0, Beta=0.2), ["local"], None),
    "lrc": (dict(Model="LRC", Lattice_type="Square", ham_alpha=0.1, Amplitude=4.0), ["local"], None),
    # The model replaces the sequential range by nint(1/Percent_change) global-tau moves of nint(Percent_change N) sites.
    # It draws them in the eigenbasis of the interaction. With a Coulomb tail LAPACK chooses the signs and the basis of the
    # degenerate eigenvectors, so another library proposes other fields. Without the tail the matrix is diagonal.
    "lrc_global_tau": (dict(Model="LRC", Lattice_type="Square", ham_alpha=0.0, Global_tau_moves=True, Percent_change=0.5),
                       ["global_tau"], None),
    "z2_matter": (dict(Model="Z2_Matter", Lattice_type="Square", Beta=0.2), ["local"], None),
    "z2_matter_s0_tau": (dict(Model="Z2_Matter", Lattice_type="Square", Beta=2.0, Dtau=0.5, NSweep=4, Propose_S0=True, Global_tau_moves=True,
                              N_Global_tau=2, Nt_sequential_start=1, Nt_sequential_end=8), ["local", "global_tau"], None),
    "spin_peierls": (dict(Model="Spin_Peierls", Lattice_type="Square", N_SUN=2, N_FL=1, Beta=0.3), ["local"], None),
}
# Moves so far from acceptance that the weight ratio underflows to zero (luisthremer/ALF#526). hubbard_hmc has such moves too.
FAR_MOVES = {"mala_global": dict(CONTINUOUS, Global_MALA_moves=True, N_Global_MALA_sweeps=12, Delta_t_MALA_global=8.0,
                                 Max_Force_MALA_global=1000.0),
             "hmc": CASES["hubbard_hmc"][0]}
# Two parameter sets with one rank each
TEMPERING = {
    "tempering": ([dict(CHAIN, Mz=True, ham_U=8.0, Beta=0.8), dict(CHAIN, Mz=True, ham_U=1.0, Beta=0.8)],
                  dict(Tempering_calc_det=True), ["local", "tempering"]),
}
# Cases whose sequential vertices take all walkers of a group in one slot call (Wrapgr_group_supported: diagonal vertices with
# a discrete field, the plain vertex loop). Every other case with four walkers loops over them.
GROUP_ROUTE = ("hubbard_mz", "hubbard_su2", "plain_vanilla")
# Models whose vertices a device block decides (one flavour, vertices that are not diagonal): checked with the CPU record
VERTEX_BLOCKS = ("kondo", "tv", "spin_peierls")


def accel(text, settings):
    """Add settings to the acceleration file (the comment line of with_group)."""
    return re.sub(r"(?m)^(! accel: .*)$", lambda m: m.group(1) + "; " + settings, text, count=1)


class Runner:
    def __init__(self, args, work):
        self.args, self.work, self.count = args, work, 0

    def run(self, exe, rng, sets, walkers, width, common=None, block=False):
        """One run of `walkers` walkers in groups of `width`; (directory, exit code)."""
        template = (START / "parameters").read_text()
        texts = []
        for pars in sets:
            edits = dict(COMMON, **(common or {}))
            edits.update(pars, N_walkers=walkers)
            text, missing = make_text(template, edits)
            require(not missing, f"unknown parameters {missing}")
            text = with_group(text, width, self.args.gpu_build and not block)
            settings = f'rng = "{rng}"'
            if block:
                settings += "; allow_experimental = .true.; gpu_vxb_nat = 1; gpu_vxb_m = 8"
                settings += '; Sequential_scheme = "auto"'      # the blocks belong to the automatic choice
            texts.append(accel(text, settings))
        self.count += 1
        directory = self.work / f"run{self.count}"
        seeds = self.work / "seeds"
        # Walkers read the lines from the last to the first.
        ranks = len(sets)
        seeds.write_text("".join(f"{s}\n" for s in reversed(SEEDS[:walkers * ranks])))
        prepare(directory, texts, seeds, 1, "tempering" if ranks > 1 else "serial")
        return directory, execute(str(Path(exe).resolve()), directory, self.args.launcher, ranks)

    def trace(self, rng, sets, walkers, width, moves, **options):
        """The rows of a complete traced run whose checkpoints equal those of the production program."""
        directory, rc = self.run(self.args.exe, rng, sets, walkers, width, **options)
        log = (directory / "stdout").read_text(errors="replace")
        require(rc == 0, f"exit {rc}: {log[-1500:]}")
        check_phase_lines(directory)
        rows = []
        files = sorted(directory.glob("**/trace_updates*.txt"))
        require(len(files) == len(sets), f"{len(files)} trace files")
        for name in files:
            rows += decision_trace.read(name)
        decision_trace.parse([" ".join(map(str, row)) for row in rows], moves)
        require(len({(row.group, row.walker) for row in rows}) == walkers * len(sets), "wrong number of walkers")
        if options.get("block"):
            info = (directory / "info").read_text()
            require("GPU vertex blocks (P2.11): ACTIVE" in info, "vertex blocks not active")
        if self.args.production:
            other, rc = self.run(self.args.production, rng, sets, walkers, width, **options)
            require(rc == 0, f"production exit {rc}")
            check_phase_lines(other)
            mine, theirs = ({p.relative_to(d): p.read_bytes() for p in d.glob("**/confout_*")} for d in (directory, other))
            require(len(mine) == walkers * len(sets), f"checkpoints {sorted(mine)}")
            require(mine == theirs, "tracing changed a checkpoint")
            require(not list(other.glob("**/trace_updates*")), "the production program wrote a trace")
        return rows, files

    def refusal(self, rng, sets, text):
        directory, rc = self.run(self.args.exe, rng, sets, 4, 1)
        require(rc != 0, "four walkers run now: record this case for four walkers")
        log = (directory / "stdout").read_text(errors="replace")
        require(text in log, f"another refusal than recorded: {log[-800:]}")


def check_route(info, grouped):
    """The info file says whether the group was updated in one slot call, and counts these slices."""
    how, count = group_report(info)
    expected = "one slot call per group" if grouped else "loop over the walkers"
    require(how is not None and how.startswith(expected) and count is not None and (count > 0) == grouped,
            f"width 4 took another route (see GROUP_ROUTE): expected '{expected}', found '{how}', {count} grouped slices")


def check_phase_lines(directory):
    """The phase check in the info file is a number, also after a move whose ratio underflowed (luisthremer/ALF#526)."""
    for info in directory.glob("**/info"):
        bad = [line.strip() for line in info.read_text(errors="replace").splitlines()
               if "phase" in line.lower() and re.search(r"\b(nan|infinity)\b", line.lower())]
        require(not bad, f"phase check without a number (#526): {bad}")


def check_far_moves(runner):
    for move, pars in FAR_MOVES.items():
        for rng in [runner.args.rng] if runner.args.rng else ["fortran", "philox"]:
            rows, _ = runner.trace(rng, [pars], 1, 1, [move])
            lost = sum(row.weight == 0 for row in rows if row.move == move)
            require(lost, f"no {move} move with a vanishing ratio ({rng})")
            print(f"PASS phase check after {lost} {move} moves with a vanishing ratio ({rng})", flush=True)


def check_provenance():
    manifest = json.loads(PROVENANCE.read_text())
    files = {path.name for path in RECORDS.glob("*.txt")}
    require(files == manifest["records"].keys(), f"{PROVENANCE.name} and the records differ: "
            f"{sorted(files ^ manifest['records'].keys())}")
    unknown = set(manifest["records"].values()) - manifest["toolchains"].keys()
    require(not unknown, f"{PROVENANCE.name}: unknown toolchains {sorted(unknown)}")


def record_path(name, rng):
    return RECORDS / f"{name}.{rng}.txt"


def write_record(path, header, files, toolchain):
    RECORDS.mkdir(exist_ok=True)
    # repr is the shortest text that returns the same double.
    text = "".join(" ".join(map(str, row)) + "\n" for f in files for row in decision_trace.read(f))
    path.write_text("# " + json.dumps(header, sort_keys=True) + "\n" + text)
    manifest = json.loads(PROVENANCE.read_text())
    manifest["records"][path.name] = toolchain
    PROVENANCE.write_text(json.dumps(manifest, indent=1, sort_keys=True) + "\n")


def read_record(path, moves):
    lines = path.read_text().splitlines()
    require(lines and lines[0].startswith("# "), f"{path.name}: no header")
    # Each rank counts its own walkers, so the rows of the file parse as one trace.
    return json.loads(lines[0][2:]), decision_trace.parse(lines[1:], moves)


def agree(record, rows, label):
    found = decision_trace.first_difference(record, rows)
    require(found is None, f"{label}: {found and found[1]}")


def check(runner, name, rng, record_mode):
    if name in TEMPERING:
        sets, common, moves = TEMPERING[name]
        layouts, refused = ((1, 1),), None
        common = dict(common, N_exchange_steps=12, N_Tempering_frequency=1)
        options = dict(common=common)
    else:
        pars, moves, refused = CASES[name]
        sets, options = [pars], {}
        layouts = ((1, 1),) if refused else ((4, 4), (4, 1), (1, 1))      # walkers, walkers per group
    path = record_path(name, rng)
    header = dict(case=name, rng=rng, walkers=layouts[0][0], refused=refused)
    if record_mode:
        first, files = runner.trace(rng, sets, *layouts[0], moves, **options)
        _, again = runner.trace(rng, sets, *layouts[0], moves, **options)
        require([f.read_bytes() for f in files] == [f.read_bytes() for f in again], "two runs wrote different traces")
        write_record(path, header, files, runner.args.toolchain)
    require(path.exists(), f"no record {path.name}")
    stored, record = read_record(path, moves)
    require(stored == header, f"{path.name} holds {stored}, expected {header}")
    for move in moves:
        chosen = [row for row in record if row.move == move]
        require({row.decision for row in chosen} == {0, 1}, f"need accepted and rejected {move} moves")
        require(any(row.weight <= row.draw < 1.25 * row.weight for row in chosen), f"no {move} move near its threshold")
    problems = []      # every layout is judged, also after a failure of another one
    for walkers, width in layouts:
        rows, files = runner.trace(rng, sets, walkers, width, moves, **options)
        if width > 1:
            check_route(files[0].parent / "info", name in GROUP_ROUTE)
        judge = [row for row in record if row.walker < walkers]
        found = decision_trace.first_difference(judge, rows)
        if found:
            problems.append(f"{walkers} walkers, width {width}: {found[1]}")
    require(not problems, "\n".join(problems))
    if refused:
        runner.refusal(rng, sets, refused)
    blocks = ""
    if runner.args.gpu_build and name in VERTEX_BLOCKS:
        rows, _ = runner.trace(rng, sets, 4, 1, ["vertex_block"], block=True)
        require({row.move for row in rows} == {"vertex_block"}, "a vertex left the block")
        agree(record, rows, "vertex blocks, 4 walkers, width 1")
        blocks = ", vertex blocks"
    route = "" if refused or name in TEMPERING else ", width 4 as a group" if name in GROUP_ROUTE else ", width 4 in a loop"
    print(f"PASS {name} {rng}: {len(record)} decisions, {sum(row.decision for row in record)} accepted, walkers and widths "
          f"{layouts}{route}{blocks}" + (", four walkers refused" if refused else ""), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("exe")
    parser.add_argument("--production")
    parser.add_argument("--build", default="serial", choices=("serial", "mpi", "tempering"))
    parser.add_argument("--launcher")
    parser.add_argument("--gpu-build", action="store_true")
    parser.add_argument("--rng", choices=("fortran", "philox"))
    parser.add_argument("--cases")
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--toolchain", help="with --record: the entry of PROVENANCE.json that describes this build")
    args = parser.parse_args()
    if args.record and args.gpu_build:
        parser.error("records come from the CPU code (GPU=none)")
    if args.record and args.toolchain not in json.loads(PROVENANCE.read_text())["toolchains"]:
        parser.error("--record needs --toolchain with an entry of PROVENANCE.json: describe the build there first")
    names = list(TEMPERING if args.build == "tempering" else CASES)
    if args.cases:
        names = args.cases.split(",")
    failed = []
    with tempfile.TemporaryDirectory(prefix="decisions-") as work:
        runner = Runner(args, Path(work))
        for name in names:
            for rng in [args.rng] if args.rng else ["fortran", "philox"]:
                try:
                    check(runner, name, rng, args.record)
                except TraceError as exc:
                    failed.append(f"{name} {rng}")
                    print(f"FAIL {name} {rng}: {exc}", flush=True)
        extra = {"provenance": check_provenance}
        if args.build != "tempering" and not args.cases:
            extra["far moves"] = lambda: check_far_moves(runner)
        for name, test in extra.items():
            try:
                test()
            except TraceError as exc:
                failed.append(name)
                print(f"FAIL {name}: {exc}")
    print(f"{'FAIL ' + ', '.join(failed) if failed else 'PASS all'} ({len(names)} cases)")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
