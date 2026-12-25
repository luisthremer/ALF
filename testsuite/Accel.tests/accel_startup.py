#!/usr/bin/env python3
"""Seam S4, start-up decision on the acceleration file (ticket luisthremer/ALF#15, ADR 0004).

Each case starts ALF.out on the small Scripts_and_Parameters_files/Start run (2 sweeps, 1 bin) with one acceleration
file, then checks the outcome: a bad file must stop the run (exit status != 0) with its message; a good file must run
and show every setting with its source in the GPU INFO box of the info file.

The debug namelist (ticket luisthremer/ALF#17) has its own cases: a debug build announces itself with a red banner in the
terminal and the info file and reads the namelist named by Debug_file; a non-debug build stops on a Debug_file; the old
environment switches that moved into the namelist stop the run in every build.

Usage: accel_startup.py ALF_DIR ALF_EXE WORK_DIR [--mpiexec "mpiexec -n 1"] [--only CASE,CASE] [--debug-build | --replay-build]
Prints one line per case and "FAILED: <n>" at the end; exit status 1 if a case failed.
"""
import argparse
import glob
import os
import re
import shlex
import shutil
import subprocess
import sys

ACCEL = 'Accel_file = "accel"'

# (name, VAR_QMC line(s) to add or None, acceleration file text or None, "stop"/"run", regex in stdout+stderr or info)
CASES = [
    ("unknown-name", ACCEL, '&ACCEL\nN_dalay = 4\n/\n', "stop",
     r"unknown setting N_dalay \(known: allow_experimental, (\w+, )*Sequential_scheme, N_delay, cgr_phase"),  # backend settings may come between
    ("out-of-range", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\nN_delay = -3\n/\n', "stop",
     r"N_delay = -3 is out of range -1 \.\."),
    ("unused-by-variant", ACCEL, '&ACCEL\nN_delay = 8\n/\n', "stop",
     r"N_delay is not used by Sequential_scheme = standard"),
    ("unknown-variant", ACCEL, '&ACCEL\nSequential_scheme = "fastest"\n/\n', "stop",
     r'Sequential_scheme = "fastest" is not a variant.*standard, delayed, submatrix, auto'),
    ("wrong-type", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\nN_delay = many\n/\n', "stop",
     r"N_delay = many is not an integer"),
    ("set-twice", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\nN_delay = 4\nN_delay = 8\n/\n', "stop",
     r"N_delay is set twice"),
    ("no-equal-sign", ACCEL, '&ACCEL\nN_delay 4\n/\n', "stop", r"line 2: expected name = value"),
    ("no-group", ACCEL, 'N_delay = 4\n', "stop", r"must start with &ACCEL"),
    ("no-end", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\n', "stop", r"no closing /"),
    ("missing-file", 'Accel_file = "no_such_file"', None, "stop", r"cannot open the acceleration file no_such_file"),
    ("old-key-in-VAR_QMC", 'Sequential_scheme = "delayed"', None, "stop",
     r"(?s)moved from &VAR_QMC to the acceleration file.*cannot read namelist &VAR_QMC"),
    # CR2-2: the moved-key hint looks only inside &VAR_QMC; a broken &VAR_QMC with N_delay set in another group gets no hint
    ("no-hint-other-group", "Bogus_key = 1\n@end:&OTHER\nN_delay = 4\n/", None, "stop",
     r"(?s)\A(?!.*moved from &VAR_QMC).*cannot read namelist &VAR_QMC"),
    # CR2-1: a line longer than the reader's buffer (256 characters) stops the run, naming the line (a cut comment too)
    ("long-line", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\nN_delay = 4 ! ' + 'x' * 300 + '\n/\n', "stop", r"line 3: line longer than 256 characters"),
    ("line-at-limit", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\nN_delay = 4 ! ' + 'x' * 242 + '\n/\n', "run",
     r"(?s)GPU INFO.*N_delay\s*= 4\s+\(file\)"),
    ("long-line-value", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\nN_delay = ' + '1' * 300 + '\n/\n', "stop",
     r"line 3: line longer than 256 characters"),
    # CRLF files: the CR does not count toward the 256 characters
    ("crlf-at-limit", ACCEL, '&ACCEL\r\nSequential_scheme = "delayed"\r\nN_delay = 4 ! ' + 'x' * 242 + '\r\n/\r\n', "run",
     r"(?s)GPU INFO.*N_delay\s*= 4\s+\(file\)"),
    ("crlf-over-limit", ACCEL, '&ACCEL\r\nSequential_scheme = "delayed"\r\nN_delay = 4 ! ' + 'x' * 243 + '\r\n/\r\n', "stop",
     r"line 3: line longer than 256 characters"),
    # CR2-2: the group ends at &End (any case) and at a / closing a value line (extra lines go in reverse order under &VAR_QMC)
    ("no-hint-after-end", "N_delay = 4\n&End\nBogus_key = 1", None, "stop",
     r"(?s)\A(?!.*moved from &VAR_QMC).*cannot read namelist &VAR_QMC"),
    ("no-hint-after-slash", "N_delay = 4\nBogus_key = 1 /", None, "stop",
     r"(?s)\A(?!.*moved from &VAR_QMC).*cannot read namelist &VAR_QMC"),
    ("hint-before-end", "&End\nN_delay = 4", None, "stop", r"(?s)moved from &VAR_QMC to the acceleration file.*cannot read namelist &VAR_QMC"),
    ("cgr-lu-experimental", ACCEL, '&ACCEL\ncgr_phase = "lu"\n/\n', "stop",
     r'cgr_phase = lu is experimental; set allow_experimental = \.true\.'),
    ("cgr-lu-allowed", ACCEL, '&ACCEL\nallow_experimental = .true.\ncgr_phase = "lu"\n/\n', "run",
     r"(?s)GPU INFO.*allow_experimental\s*= \.true\..*cgr_phase\s*= lu\s+\(file\)\s+experimental"),
    ("cgr-unknown-variant", ACCEL, '&ACCEL\ncgr_phase = "7"\n/\n', "stop",
     r'cgr_phase = "7" is not a variant; choose one of: tracked, lu \(experimental\)'),
    ("threshold-bad", "Unstable_threshold = -1.0", None, "stop", r"Unstable_threshold not a positive number"),
    ("threshold-ok", "Unstable_threshold = 5.0", None, "run", r"(?s)GPU INFO"),
    ("untuned-defaults", None, None, "run",
     r"(?s)GPU INFO.*Acceleration file\s*: none.*Sequential_scheme\s*= standard\s+\(untuned default\)"
     r".*N_delay\s*= 0\s+\(untuned default"),
    ("from-file", ACCEL, '&ACCEL ! comment\n  sequential_scheme = "Delayed",\n  N_delay = 4  ! fixed\n/\n', "run",
     r"(?s)GPU INFO.*Acceleration file\s*: accel.*Sequential_scheme\s*= delayed\s+\(file\).*N_delay\s*= 4\s+\(file\)"),
    # stabilisation dispatcher (ticket #24): the scheme from the file; a scheme this build does not offer stops the run
    # (a scheme without this build's STAB storage layout: testsuite/Prog.tests/69-stab-dispatch layout)
    ("stab-scheme-default", None, None, "run", r"(?s)GPU INFO.*stab_scheme\s*= householder_qr\s+\(untuned default\)"),
    ("stab-scheme-file", ACCEL, '&ACCEL\nstab_scheme = "householder_qr"\n/\n', "run",
     r"(?s)GPU INFO.*stab_scheme\s*= householder_qr\s+\(file\)"),
    ("stab-scheme-unknown", ACCEL, '&ACCEL\nstab_scheme = "cholesky_qr2"\n/\n', "stop",
     r'stab_scheme = "cholesky_qr2" is not a variant; choose one of: householder_qr'),
    # Even at the default group width, reject empty walker arrays before setup uses walker 1.
    ("walkers-zero", "N_walkers = 0", None, "stop", r"Error: N_walkers must be >= 1, got\s+0\b"),
    ("walkers-negative", "N_walkers = -1", None, "stop", r"Error: N_walkers must be >= 1, got\s+-1\b"),
    # walker groups (ticket #31): walker_group_size must divide N_walkers. Default: all walkers of the
    # process on the host (cpu-walker-group-default), 1 in a GPU build (walker-group-gpu-default) until #517
    ("walker-group-default", None, None, "run", r"(?s)GPU INFO.*walker_group_size\s*= 1\s+\(untuned default\)"),
    ("walker-group-not-divisor", ACCEL + "\nN_walkers = 2", '&ACCEL\nwalker_group_size = 3\n/\n', "stop",
     r"walker_group_size = +3 \(acceleration file\) must divide N_walkers = +2"),
]

# Walker setup (ticket #380) must report the capability refusal before force setup reads unallocated fields.
for _update, _sequential in (("HMC", ".F."), ("Langevin", ".F."), ("Global_MALA_moves", ".F."),
                             ("Sequential_MALA", ".T."), ("Global_tau_MALA_moves", ".T.")):
    CASES.append(("walkers-" + _update.lower().replace("_", "-"),
                  ACCEL + "\nN_walkers = 4\nContinuous = .T.\nSequential = %s\n%s = .T." % (_sequential, _update),
                  '&ACCEL\nwalker_group_size = 2\n/\n', "stop",
                  r"Error: N_walkers > 1 is not supported \(yet\) with Langevin, HMC or MALA updates\."))

DEBUG = 'Debug_file = "debug"'

# cases of a GPU build that is a debug build: (name, VAR_QMC line, acceleration file, debug file, "stop"/"run", regex)
# ALF_GPU_FAULT=ownloop (gpu_fault = ownloop): the probe sees the first scalar observable read G in a loop of its own
DEBUG_GPU_CASES = [
    ("coverage-ownloop-strict-stops", ACCEL + "\n" + DEBUG, '&ACCEL\ncoverage_strict = .true.\n/\n', '&DEBUG\ngpu_fault = ownloop\n/\n', "stop",
     r"(?s)coverage_strict = \.true\., but this run would use host variants.*HOST VARIANT\s+observable Kin\s+own loop: reads G outside"),
    ("coverage-ownloop-runs-without-strict", ACCEL + "\n" + DEBUG, '&ACCEL\n/\n', '&DEBUG\ngpu_fault = ownloop\n/\n', "run",
     r"(?s)DEVICE COVERAGE.*HOST VARIANT\s+observable Kin\s+own loop: reads G outside.*Host variants: [1-9]"),
]
for _f, _item in (("mala-seq", "sequential MALA sweeps"), ("mala-tau", "global tau MALA sweeps"),
                  ("hmc", "fermion determinants of HMC / global MALA")):
    # the registration of the host-by-construction updates (the fault makes the report behave as if the run used the update)
    DEBUG_GPU_CASES.append(("coverage-%s-reported" % _f, ACCEL + "\n" + DEBUG, '&ACCEL\n/\n', '&DEBUG\ngpu_fault = %s\n/\n' % _f, "run",
                            r"(?s)DEVICE COVERAGE.*HOST VARIANT\s+%s.*Host variants: [1-9]" % _item))
    DEBUG_GPU_CASES.append(("coverage-strict-%s" % _f, ACCEL + "\n" + DEBUG, '&ACCEL\ncoverage_strict = .true.\n/\n',
                            '&DEBUG\ngpu_fault = %s\n/\n' % _f, "stop",
                            r"(?s)coverage_strict = \.true\., but this run would use host variants.*HOST VARIANT\s+%s" % _item))
RED = r"\x1b\[1;31m"

# debug namelist cases: (name, build "debug"/"prod"/"any", VAR_QMC line, debug file text, environment, "stop"/"run",
#                        where the regex is searched "all"/"stdout"/"info", regex)
DEBUG_CASES = [
    ("debug-in-production", "prod", DEBUG, '&DEBUG\nreplay = "record"\n/\n', {}, "stop", "all",
     r"Debug_file.*not a debug build"),
    # replay build (configure.sh REPLAY, macro ALF_REPLAY_BUILD, ticket #52): reads the debug namelist, but only its key replay
    ("replay-build-takes-replay", "replay", DEBUG, '&DEBUG\nreplay = "record"\n/\n', {}, "run", "info",
     r"(?s)REPLAY BUILD.*Debug namelist\s*: debug.*replay\s*= record"),
    ("replay-build-refuses-other-key", "replay", DEBUG, '&DEBUG\ngpu_fault = "upd"\n/\n', {}, "stop", "all",
     r"gpu_fault is a debug setting: this REPLAY build reads only replay"),
    ("replay-build-bad-value", "replay", DEBUG, '&DEBUG\nreplay = bogus\n/\n', {}, "stop", "all",
     r"replay = bogus is invalid \(record or replay\)"),
    ("replay-build-no-banner", "replay", None, None, {}, "run", "stdout", r"(?s)\A(?!.*1;31m).*GPU build"),
    ("production-quiet", "prod", None, None, {}, "run", "all", r"(?s)\A(?!.*DEBUG BUILD).*GPU INFO"),
    ("debug-banner-terminal", "debug", None, None, {}, "run", "stdout", RED + r".*DEBUG BUILD"),
    ("debug-banner-info", "debug", None, None, {}, "run", "info", r"DEBUG BUILD"),
    ("debug-listing", "debug", DEBUG, '&DEBUG ! comment\n  GPU_Fault = "upd",\n/\n', {}, "run", "info",
     r"(?s)DEBUG BUILD.*Debug namelist\s*: debug.*gpu_fault\s*= upd"),
    ("debug-default-file", "debug", DEBUG, "@Debug_default", {}, "run", "info", r"(?s)DEBUG BUILD.*Debug namelist\s*: debug"),
    ("debug-unknown-name", "debug", DEBUG, '&DEBUG\ngpu_fualt = upd\n/\n', {}, "stop", "all",
     r"debug namelist debug, line 2: unknown setting gpu_fualt \(known: .*gpu_fault"),
    ("debug-bad-value", "debug", DEBUG, '&DEBUG\nreplay = bogus\n/\n', {}, "stop", "all",
     r"replay = bogus is invalid \(record or replay\)"),
    # CR2-1 for the debug namelist (ticket #181): both files share one reader, a line over 256 characters stops the run
    ("debug-long-line", "debug", DEBUG, '&DEBUG\nreplay = "record" ! ' + 'x' * 300 + '\n/\n', {}, "stop", "all",
     r"debug namelist debug, line 2: line longer than 256 characters"),
    ("debug-line-at-limit", "debug", DEBUG, '&DEBUG\nreplay = "record" ! ' + 'x' * 236 + '\n/\n', {}, "run", "info",
     r"(?s)DEBUG BUILD.*replay\s*= record"),
    ("debug-no-group", "debug", DEBUG, 'replay = record\n', {}, "stop", "all", r"must start with &DEBUG"),
    ("debug-missing-file", "debug", 'Debug_file = "no_such_file"', None, {}, "stop", "all",
     r"cannot open the debug namelist no_such_file"),
    ("env-replay-moved", "any", None, None, {"ALF_REPLAY": "record"}, "stop", "all",
     r"ALF_REPLAY moved to the debug namelist: set replay = \"record\" there"),
    ("env-fault-moved", "any", None, None, {"ALF_CGR_FAULT": "det"}, "stop", "all",
     r"ALF_CGR_FAULT moved to the debug namelist"),
    ("env-gpu-debug-removed", "any", None, None, {"ALF_GPU_DEBUG": "1"}, "stop", "all",
     r"ALF_GPU_DEBUG was removed: configure a debug build"),
    ("env-count-moved", "any", None, None, {"ALFSB_COUNT": "1"}, "stop", "all",
     r"ALFSB_COUNT moved to the debug namelist: set queue_count = \.true\. there"),
    # a value longer than the read buffer (64 characters) still stops the run
    ("env-long-value-moved", "any", None, None, {"ALF_CGR_FAULT": "det" + "x" * 80}, "stop", "all",
     r"ALF_CGR_FAULT moved to the debug namelist"),
]

# variables that moved into the acceleration file, the parameters file or the debug namelist stop the run in every build
# (the variables of a backend's own settings stop the run in that backend's builds only: Debug_declare_env, ticket #35)
ENV_MOVED = [("ALF_GPU_DISABLE", "1", "acceleration file: set gpu_disable"), ("ALF_GPU_TL", "8", "acceleration file: set gpu_tl"),
             ("ALF_GPU_VXB_NAT", "0", "acceleration file: set gpu_vxb_nat"),
             ("ALF_CGR_LU", "1", "acceleration file: set cgr_phase"),
             ("ALF_GPU_CGR_LU", "0", "acceleration file: set cgr_phase"),
             ("ALF_SHM_CHUNK_SIZE_GB", "1", "acceleration file: set shm_chunk_gb"),
             ("ALF_UNSTABLE_THRESHOLD", "5", "parameters file: set Unstable_threshold in &VAR_QMC")]
DEBUG_CASES += [("env-%s-moved" % n.lower(), "any", None, None, {n: v}, "stop", "all", r"%s moved to the %s" % (n, msg))
                for n, v, msg in ENV_MOVED]

# cases of a GPU build (GPU=host included): the settings of the device path; a build without GPU does not know them
GPU_CASES = [
    ("gpu-tl-experimental", ACCEL, '&ACCEL\ngpu_tl = 4\n/\n', "stop",
     r"gpu_tl is experimental; set allow_experimental = \.true\. in the acceleration file"),
    ("gpu-tl-allowed", ACCEL, '&ACCEL\nallow_experimental = .true.\ngpu_tl = 4\n/\n', "run",
     r"(?s)GPU INFO.*gpu_tl\s*= 4\s+\(file\)\s+experimental.*gpu_tr\s*= 2\s+\(untuned default\)\s+experimental"),
    ("gpu-tl-range", ACCEL, '&ACCEL\nallow_experimental = .true.\ngpu_tl = 0\n/\n', "stop", r"gpu_tl = 0 is out of range 1 \.\."),
    ("gpu-vxb-nat-range", ACCEL, '&ACCEL\nallow_experimental = .true.\ngpu_vxb_nat = 2\n/\n', "stop",
     r"gpu_vxb_nat = 2 is out of range -1 \.\. +1"),
    ("gpu-hostft-stable", ACCEL, '&ACCEL\ngpu_hostft = .true.\n/\n', "run", r"(?s)GPU INFO.*gpu_hostft\s*= \.true\.\s+\(file\)\s*\n"),
    ("gpu-disable", ACCEL, '&ACCEL\ngpu_disable = .true.\n/\n', "run",
     r"(?s)gpu_disable\s*= \.true\.\s+\(file\).*INACTIVE, reason: disabled by gpu_disable = \.true\."),
    # slot propagate_slice (ticket #20): the device variant by default; the host variant only with the GPU path off
    ("propagate-default-gpu", None, None, "run", r"(?s)GPU INFO.*propagate_slice\s*= openmp_offload\s+\(untuned default\)"),
    ("propagate-host-gpu-on", ACCEL, '&ACCEL\npropagate_slice = "host"\n/\n', "stop",
     r"propagate_slice = host needs the GPU path off \(gpu_disable = \.true\.\)"),
    ("propagate-host-gpu-off", ACCEL, '&ACCEL\ngpu_disable = .true.\npropagate_slice = "host"\n/\n', "run",
     r"(?s)GPU INFO.*propagate_slice\s*= host\s+\(file\)"),
    # slots langevin_forces and walker_sync (ticket #29): the device variant by default; host only with the GPU path off
    ("forces-default-gpu", None, None, "run",
     r"(?s)GPU INFO.*langevin_forces\s*= openmp_offload\s+\(untuned default\).*walker_sync\s*= openmp_offload\s+\(untuned default\)"),
    ("forces-host-gpu-on", ACCEL, '&ACCEL\nlangevin_forces = "host"\n/\n', "stop",
     r"langevin_forces = host needs the GPU path off \(gpu_disable = \.true\.\)"),
    ("sync-host-gpu-on", ACCEL, '&ACCEL\nwalker_sync = "host"\n/\n', "stop",
     r"walker_sync = host needs the GPU path off \(gpu_disable = \.true\.\)"),
    ("forces-host-gpu-off", ACCEL, '&ACCEL\ngpu_disable = .true.\nlangevin_forces = "host"\nwalker_sync = "host"\n/\n', "run",
     r"(?s)GPU INFO.*langevin_forces\s*= host\s+\(file\).*walker_sync\s*= host\s+\(file\)"),
    # example experimental variant of the experiment protocol (ticket #32): not selectable without permission
    ("propagate-noop-experimental", ACCEL, '&ACCEL\ngpu_disable = .true.\npropagate_slice = "noop"\n/\n', "stop",
     r"propagate_slice = noop is experimental; set allow_experimental = \.true\. in the acceleration file"),
    ("propagate-noop-allowed", ACCEL, '&ACCEL\nallow_experimental = .true.\ngpu_disable = .true.\npropagate_slice = "noop"\n/\n',
     "run", r"(?s)GPU INFO.*propagate_slice\s*= noop\s+\(file\)\s+experimental"),
    # slot measure (ticket #27): the device variant by default since #28; the host variant keeps the GPU path, observables on the host
    ("measure-default-gpu", None, None, "run", r"(?s)GPU INFO.*measure\s*= openmp_offload\s+\(untuned default\)"),
    ("measure-host-gpu-on", ACCEL, '&ACCEL\nmeasure = "host"\n/\n', "run",
     r"(?s)GPU INFO.*measure\s*= host\s+\(file\).*GPU observables \(step 1e\): HOST, reason: measure = host"),
    # slot time_displaced (ticket #26): the device variant by default (it hands over to the host variant when the device
    # tau pass is off); the host variant may be chosen with the GPU path on (TAU_M then reads G on the host)
    ("time-displaced-default-gpu", None, None, "run", r"(?s)GPU INFO.*time_displaced\s*= openmp_offload\s+\(untuned default\)"),
    ("time-displaced-host-gpu", ACCEL, '&ACCEL\ntime_displaced = "host"\n/\n', "run",
     r"(?s)GPU INFO.*time_displaced\s*= host\s+\(file\)"),
    # walker groups (ticket #31): a group of two needs the resident schedule or the device path off
    ("walker-group-gpu-on", ACCEL + "\nN_walkers = 2", '&ACCEL\nwalker_group_size = 2\n/\n', "stop",
     r"walker_group_size > 1 requires experimental gpu_resident or gpu_disable = \.true\.|N_walkers > 1 is not supported \(yet\) in GPU"),
    ("walker-group-gpu-default", ACCEL + "\nN_walkers = 2", '&ACCEL\ngpu_disable = .true.\n/\n', "run",
     r"(?s)GPU INFO.*walker_group_size\s*= 1\s+\(untuned default\)"),
    ("walker-group-gpu-off", ACCEL + "\nN_walkers = 2", '&ACCEL\ngpu_disable = .true.\nwalker_group_size = 2\n/\n', "run",
     r"(?s)GPU INFO.*walker_group_size\s*= 2\s+\(file\)"),
    # device coverage (ticket #40, ADR 0011): the report is in the info file; the strict setting stops a device run that has a host variant
    ("coverage-report-gpu", None, None, "run",
     r"(?s)DEVICE COVERAGE.*measure\s+openmp_offload\s+device.*device\s+observable Green.*Host variants: 0"),
    ("coverage-gpu-disable-rows", ACCEL, '&ACCEL\ngpu_disable = .true.\n/\n', "run",
     r"(?s)DEVICE COVERAGE.*measure\s+openmp_offload\s+host variant: the device path is inactive.*HOST VARIANT\s+every step and observable"),
    ("coverage-strict-clean", ACCEL, '&ACCEL\ncoverage_strict = .true.\n/\n', "run",
     r"(?s)coverage_strict\s*= \.true\.\s+\(file\).*DEVICE COVERAGE.*Host variants: 0"),
    ("coverage-host-measure-reported", ACCEL, '&ACCEL\nmeasure = "host"\n/\n', "run",
     r"(?s)DEVICE COVERAGE.*measure\s+host\s+host variant.*HOST VARIANT\s+observable Kin\s+measure = host.*Host variants: [1-9]"),
    ("coverage-strict-host-measure", ACCEL, '&ACCEL\ncoverage_strict = .true.\nmeasure = "host"\n/\n', "stop",
     r"(?s)coverage_strict = \.true\., but this run would use host variants.*HOST VARIANT\s+observable Kin"),
    ("coverage-global-moves-reported", ACCEL + "\nGlobal_moves = .T.", '&ACCEL\n/\n', "run",
     r"(?s)DEVICE COVERAGE.*HOST VARIANT\s+global moves \(Global_Updates\).*Host variants: [1-9]"),
    ("coverage-strict-global-moves", ACCEL + "\nGlobal_moves = .T.", '&ACCEL\ncoverage_strict = .true.\n/\n', "stop",
     r"(?s)coverage_strict = \.true\., but this run would use host variants.*HOST VARIANT\s+global moves \(Global_Updates\)"),
    ("coverage-strict-time-displaced-host", ACCEL + "\nLtau = 1", '&ACCEL\ncoverage_strict = .true.\ntime_displaced = "host"\n/\n', "stop",
     r"(?s)HOST VARIANT\s+observable Green \(time-displaced\)\s+the time-displaced pass is on the host: time_displaced = host"),
    ("coverage-strict-hostft-assisted", ACCEL + "\nLtau = 1", '&ACCEL\ncoverage_strict = .true.\ngpu_hostft = .true.\n/\n', "run",
     r"(?s)DEVICE COVERAGE.*host-assisted\s+Fourier transform of tau-resolved observables\s+optional host switch: gpu_hostft = \.true\..*Host variants: 0"),
    # QR without the vendor routine (#55): the panel Cholesky runs on the host, so each kind is a host-assisted entry that names
    # its setting; strict does not stop; with the settings off no such entry
    ("coverage-qr-bgs-assisted", ACCEL, '&ACCEL\nallow_experimental = .true.\ncoverage_strict = .true.\ngpu_stab_bgs = .true.\n'
     'gpu_stab_bgs_cgr = .true.\n/\n', "run",
     r"(?s)DEVICE COVERAGE.*host-assisted\s+la_zpotrf \(decompose\)\s+[^\n]*gpu_stab_bgs = \.true\."
     r".*host-assisted\s+la_zpotrf \(CGR\)\s+[^\n]*gpu_stab_bgs_cgr = \.true\..*Host variants: 0"),
    ("coverage-qr-bgs-off", ACCEL, '&ACCEL\n/\n', "run",
     r"(?s)DEVICE COVERAGE(?:(?!la_zpotrf).)*Host variants: 0"),
    # gpu_vxb_host (#56): a stable setting, a list of models; Hubbard (Start) has no vertex blocks, so naming it is a no-op, said
    # in the info file; naming another model leaves the chain on the device
    ("vxb-host-no-effect", ACCEL, '&ACCEL\ncoverage_strict = .true.\ngpu_vxb_host = "Hubbard"\n/\n', "run",
     r'(?s)gpu_vxb_host\s*= "Hubbard"\s+\(file\).*gpu_vxb_host = "Hubbard" has no effect.*DEVICE COVERAGE.*Host variants: 0'),
    ("vxb-host-other-model", ACCEL, '&ACCEL\ngpu_vxb_host = "tV, Kondo"\n/\n', "run",
     r'(?s)gpu_vxb_host = "tV, Kondo" does not name Hubbard'),
    ("coverage-strict-gpu-disable", ACCEL, '&ACCEL\ncoverage_strict = .true.\ngpu_disable = .true.\n/\n', "stop",
     r"(?s)coverage_strict = \.true\., but this run would use host variants.*HOST VARIANT\s+every step and observable\s+disabled by gpu_disable"),
]
# GPU builds with the host QR (STABLOG, STAB3): host-assisted on every backend (ADR 0011), listed, strict does not stop
STAB_CASES = [
    ("coverage-stab-host-qr-reported", ACCEL, '&ACCEL\n/\n', "run",
     r"(?s)DEVICE COVERAGE.*host-assisted\s+la_zgeqp3 \(CGR\).*Host variants: 0"),
    ("coverage-strict-stab-host-qr", ACCEL, '&ACCEL\ncoverage_strict = .true.\n/\n', "run",
     r"(?s)coverage_strict\s*= \.true\.\s+\(file\).*DEVICE COVERAGE.*host-assisted\s+la_zgeqp3 \(CGR\).*Host variants: 0"),
]
# ... and of a build without GPU
CPU_CASES = [
    ("cpu-no-gpu-keys", ACCEL, '&ACCEL\ngpu_disable = .true.\n/\n', "stop", r"unknown setting gpu_disable"),
    ("cpu-propagate-default", None, None, "run", r"(?s)GPU INFO.*propagate_slice\s*= host\s+\(untuned default\)"),
    ("cpu-no-offload-variant", ACCEL, '&ACCEL\npropagate_slice = "openmp_offload"\n/\n', "stop",
     r'propagate_slice = "openmp_offload" is not a variant; choose one of: host'),
    ("cpu-forces-default", None, None, "run",
     r"(?s)GPU INFO.*langevin_forces\s*= host\s+\(untuned default\).*walker_sync\s*= host\s+\(untuned default\)"),
    ("cpu-forces-no-offload", ACCEL, '&ACCEL\nlangevin_forces = "openmp_offload"\n/\n', "stop",
     r'langevin_forces = "openmp_offload" is not a variant; choose one of: host'),
    ("cpu-propagate-noop-experimental", ACCEL, '&ACCEL\npropagate_slice = "noop"\n/\n', "stop",
     r"propagate_slice = noop is experimental; set allow_experimental = \.true\. in the acceleration file"),
    ("cpu-propagate-noop-allowed", ACCEL, '&ACCEL\nallow_experimental = .true.\npropagate_slice = "noop"\n/\n', "run",
     r"(?s)GPU INFO.*propagate_slice\s*= noop\s+\(file\)\s+experimental"),
    ("cpu-measure-default", None, None, "run", r"(?s)GPU INFO.*measure\s*= host\s+\(untuned default\)"),
    ("cpu-measure-host", ACCEL, '&ACCEL\nmeasure = "host"\n/\n', "run", r"(?s)GPU INFO.*measure\s*= host\s+\(file\)"),
    ("cpu-measure-unknown", ACCEL, '&ACCEL\nmeasure = "openmp_offload"\n/\n', "stop",
     r'measure = "openmp_offload" is not a variant; choose one of: host'),
    ("cpu-time-displaced-default", None, None, "run", r"(?s)GPU INFO.*time_displaced\s*= host\s+\(untuned default\)"),
    ("cpu-time-displaced-unknown", ACCEL, '&ACCEL\ntime_displaced = "openmp_offload"\n/\n', "stop",
     r'time_displaced = "openmp_offload" is not a variant; choose one of: host'),
    ("cpu-walker-group-default", "N_walkers = 3", None, "run",
     r"(?s)Walker groups, wrap and local update: one slot call per group.*GPU INFO.*walker_group_size\s*= 3\s+\(untuned default\)"),
    ("cpu-walker-group", ACCEL + "\nN_walkers = 2", '&ACCEL\nwalker_group_size = 2\n/\n', "run",
     r"(?s)GPU INFO.*walker_group_size\s*= 2\s+\(file\)"),
    ("cpu-coverage-host", None, None, "run", r"(?s)DEVICE COVERAGE.*Host build: every slot is a host variant.*measure\s+host\s+host variant"),
    ("cpu-no-strict-key", ACCEL, '&ACCEL\ncoverage_strict = .true.\n/\n', "stop", r"unknown setting coverage_strict"),
]

SHORT = {"NSweep": "2", "NBin": "1", "Ltau": "0"}

DEVICE_PREFIX = ("gpu_", "sycl_", "hip_", "shm_")


def file_settings(text):
    """The (name, value) pairs of the &ACCEL group of an acceleration file text; quotes and ! comments removed."""
    out, inside = [], False
    for line in text.splitlines():
        line = line.split("!")[0].strip()
        if line.lower().startswith("&accel"):
            inside = True
        elif line == "/":
            inside = False
        elif inside and "=" in line:
            k, v = line.split("=", 1)
            out.append((k.strip(), v.strip().rstrip(",").strip().strip('"')))
    return out


def missing_settings(settings, info):
    """Settings of a machine file that the GPU INFO box of the info text does not list with their value and source (file)."""
    return [k for k, v in settings if k.lower() != "allow_experimental" and
            re.search(r'(?im)^\s*%s\s*=\s*"?%s"?\s+\(file\)' % (re.escape(k), re.escape(v)), info) is None]


def info_regex(settings):
    """Regex for run_case: every setting of the file is listed with its value and (file)."""
    return "(?s)GPU INFO" + "".join(r'(?=.*\n\s*%s\s*= "?%s"?\s+\(file\))' % (re.escape(k), re.escape(v))
                                    for k, v in settings if k.lower() != "allow_experimental")


def machine_selfcheck():
    """The checker above must catch a planted defect: an info text with one setting dropped, or with a changed value."""
    good = '&ACCEL\nSequential_scheme = "auto"\ngpu_vxb_host = "tV, Kondo"\n/\n'
    st = file_settings(good)
    info = 'GPU INFO\n  Sequential_scheme = auto  (file)\n  gpu_vxb_host = "tV, Kondo"  (file)\n'
    cases = [("clean", info, []),
             ("dropped", info.replace('  gpu_vxb_host = "tV, Kondo"  (file)\n', ""), ["gpu_vxb_host"]),
             ("value-changed", info.replace("tV, Kondo", "tV"), ["gpu_vxb_host"]),
             ("untuned-source", info.replace("Sequential_scheme = auto  (file)", "Sequential_scheme = auto  (untuned default)"),
              ["Sequential_scheme"])]
    bad = 0
    for n, text, want in cases:
        got = missing_settings(st, text)
        ok = got == want and (not want) == (re.search(info_regex(st), text) is not None)
        print("%-20s %s" % ("machine-selfcheck-" + n, "ok" if ok else "FAIL (got %s)" % got))
        bad += not ok
    return bad


def check_machine_contents(alf):
    """What each machine file must and must not switch on (ticket #58); the numbers are in the file's comments."""
    d = os.path.join(alf, "Scripts_and_Parameters_files")
    want = {
        "Accel_SuperMUC-NG-Phase2": {"allow_experimental": ".true.", "gpu_stab_bgs": ".true.", "gpu_stab_bgs_cgr": ".true.",
                                     "gpu_vxb_host": "tV, Kondo"},
        "Accel_A30": {},
    }
    off = ("gpu_stab_bgs", "gpu_stab_bgs_cgr", "gpu_vxb_host", "gpu_meas_symm_fact")   # A30: slower or unproven; Symm OFF in both
    bad = 0
    for f, exp in want.items():
        path = os.path.join(d, f)
        ok, why = os.path.exists(path), "missing file"
        if ok:
            text = open(path).read()
            st = dict(file_settings(text))
            ok, why = True, ""
            for k, v in exp.items():
                if st.get(k) != v:
                    ok, why = False, "%s should be %s, is %s" % (k, v, st.get(k))
            if f == "Accel_A30":
                for k in off:
                    if k in st:
                        ok, why = False, "%s must not be set in the A30 file" % k
            if st.get("gpu_meas_symm_fact", ".false.") != ".false.":
                ok, why = False, "Symm setting must stay off"
            if not re.search(r"(?m)^\s*!\s*gpu_meas_symm_fact\s*=\s*\.true\.", text):
                ok, why = False, "no commented gpu_meas_symm_fact = .true. line"
            if not re.search(r"Nwrap 10", text):
                ok, why = False, "no measurement cited (Nwrap 10)"
        print("%-20s %s" % ("machine-content-" + f[len("Accel_"):], "ok" if ok else "FAIL (%s)" % why))
        bad += not ok
    return bad


def parameters_text(alf, extra):
    with open(os.path.join(alf, "Scripts_and_Parameters_files", "Start", "parameters")) as f:
        text = f.read()
    for k, v in SHORT.items():
        text, n = re.subn(r"(?im)^(\s*%s\s*=\s*)[^!\n]*" % k, lambda m: m.group(1) + v + " ", text)
        assert n == 1, k
    tail = []
    lines = extra.split("\n") if extra else []
    for i, line in enumerate(lines):  # "key = value": replaces the key's line, else is added to &VAR_QMC
        if line.startswith("@end:"):    # "@end:<line>" and every later line of the case go to the end of the file
            tail = [lines[i][len("@end:"):]] + lines[i + 1:]
            break
        key = line.split("=")[0].strip()
        text, n = re.subn(r"(?im)^\s*%s\s*=.*$" % key, lambda m: line, text)
        if n == 0:
            text, n = re.subn(r"(?im)^(\s*&VAR_QMC\b.*)$", lambda m: m.group(1) + "\n" + line, text)
        assert n == 1
    return text + "".join(l + "\n" for l in tail)


def run_case(alf, exe, work, mpiexec, case, debug_text=None, env=None, where="all"):
    name, extra, accel, expect, regex = case
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(os.path.join(d, "parameters"), "w") as f:
        f.write(parameters_text(alf, extra))
    shutil.copy(os.path.join(alf, "Scripts_and_Parameters_files", "Start", "seeds"), d)
    if accel is not None:
        with open(os.path.join(d, "accel"), "w") as f:
            f.write(accel)
    if debug_text is not None:
        if debug_text.startswith("@"):      # a file next to the job scripts
            debug_text = open(os.path.join(alf, "Scripts_and_Parameters_files", debug_text[1:])).read()
        with open(os.path.join(d, "debug"), "w") as f:
            f.write(debug_text)
    e = {k: v for k, v in os.environ.items() if not k.startswith(("ALF_GPU_", "ALF_CGR_", "ALF_REPLAY", "ALF_HIP_", "ALFSH_", "ALFSB_",
                                                                  "ALF_UNSTABLE_", "ALF_SHM_"))}
    e.update(env or {})
    p = subprocess.run(mpiexec + [exe], cwd=d, capture_output=True, text=True, timeout=300, env=e)
    text = p.stdout + p.stderr if where != "info" else ""
    info = os.path.join(d, "info")
    if os.path.exists(info) and where != "stdout":
        with open(info, errors="replace") as f:
            text += f.read()
    stopped = p.returncode != 0
    ok = (stopped == (expect == "stop")) and re.search(regex, text) is not None
    why = "" if ok else " (rc %d, expected %s, message %s)" % (p.returncode, expect,
                                                                "found" if re.search(regex, text) else "missing")
    print("%-20s %s%s" % (name, "ok" if ok else "FAIL", why))
    if not ok:
        print("  ---- output (last 15 lines) ----\n  " + "\n  ".join(text.strip().splitlines()[-15:]))
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("alf")
    ap.add_argument("exe")
    ap.add_argument("work")
    ap.add_argument("--mpiexec", default="")
    ap.add_argument("--only", default="")
    ap.add_argument("--debug-build", action="store_true", help="the binary is a debug build (configure.sh DEBUG)")
    ap.add_argument("--stab-host-qr", action="store_true", help="the build is STABLOG or STAB3 (host ZGEQP3 in the stabilisation)")
    ap.add_argument("--replay-build", action="store_true", help="the binary is a replay build (configure.sh REPLAY, no DEBUG)")
    ap.add_argument("--gpu-build", action="store_true", help="the binary has the GPU code path (configure.sh GPU=...)")
    ap.add_argument("--walkers-refused", action="store_true",
                    help="the backend refuses N_walkers > 1 in this build, also with the device path off (GPU=amd; GPU=intel with MPI, "
                         "HDF5, STAB or LOG: limits walkers, walkers_builds)")
    a = ap.parse_args()
    only = set(a.only.split(",")) if a.only else None
    kind = "debug" if a.debug_build else "replay" if a.replay_build else "prod"
    # every machine file next to the job scripts must pass the start-up checks, and in a GPU build every setting of the file
    # must appear in the GPU INFO box with source (file) (ticket #58). A build without GPU stops on the first device setting.
    machine = []
    for f in sorted(glob.glob(os.path.join(a.alf, "Scripts_and_Parameters_files", "Accel_*"))):
        text = open(f).read()
        name = "machine-" + os.path.basename(f)[len("Accel_"):]
        dev = [k for k, _ in file_settings(text) if k.lower().startswith(DEVICE_PREFIX)]
        if a.gpu_build or not dev:
            machine.append((name, ACCEL, text, "run", info_regex(file_settings(text))))
        else:
            machine.append((name, ACCEL, text, "stop", r"unknown setting " + dev[0]))
    failed_self = machine_selfcheck()
    gpu_cases = GPU_CASES
    if a.stab_host_qr:
        # STABLOG / STAB3: the host QR of the CGR is a host-assisted entry on every backend; strict-clean is replaced by the
        # same check with the entry listed
        # (the QR settings of #55 are ignored there: no la_zpotrf entry)
        gpu_cases = [c for c in GPU_CASES if c[0] not in ("coverage-strict-clean", "coverage-qr-bgs-assisted")] + STAB_CASES
    if a.walkers_refused:
        gpu_cases = [c if c[0] != "walker-group-gpu-off" else c[:3] + ("stop", r"N_walkers > 1 is not supported \(yet\) in GPU=amd/intel builds")
                     for c in gpu_cases]
    restrictions = []
    if a.mpiexec or (a.gpu_build and not a.walkers_refused):
        reason = "a noMPI build" if a.mpiexec else "the standard host"
        restrictions.append(("walker-parallel-refused", ACCEL + "\nN_walkers = 2",
                             "&ACCEL\nallow_experimental = .true.\nwalker_parallel = .true.\nwalker_group_size = 2\n/\n",
                             "stop", "walker_parallel requires " + reason))
    cases = [c for c in CASES + machine + restrictions + (gpu_cases if a.gpu_build else CPU_CASES)
             if only is None or c[0] in only]
    os.makedirs(a.work, exist_ok=True)
    alf, exe, mpi = os.path.abspath(a.alf), os.path.abspath(a.exe), shlex.split(a.mpiexec)
    failed = failed_self + check_machine_contents(a.alf) + sum(not run_case(alf, exe, a.work, mpi, c) for c in cases)
    for name, build, extra, dtext, env, expect, where, regex in DEBUG_CASES:
        if (only is not None and name not in only) or build not in ("any", kind):
            continue
        failed += not run_case(alf, exe, a.work, mpi, (name, extra, None, expect, regex), dtext, env, where)
    if a.debug_build and a.gpu_build:
        for name, extra, accel, dtext, expect, regex in DEBUG_GPU_CASES:
            if only is None or name in only:
                failed += not run_case(alf, exe, a.work, mpi, (name, extra, accel, expect, regex), dtext, None, "all")
    print("FAILED: %d" % failed)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
