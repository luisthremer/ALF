"""Check the B13 driver output against the independent reference (issue #375).

Reference independence: every expected value comes from philox_reference.py (pure Python, frozen B1 constants)
and the fixed manifest. expected() has no access to any ALF output. The one comparison of two ALF values is
"the saved spare has the same bits after export and restore"; it can only add a failure, the value itself is
checked against the reference as well.

Driver: philox_cases_mod.F90 (85-resident, mode `cases <manifest> <section> <width> <fault> <spare bits>`). Record lines start with "PC"; integers in decimal, binary64 as
16 hex digits. <i> = zero-based manifest line. Harness choices not fixed by the manifest:
  S1/S2: the case owner sits in lane w-1 if its ID > 2^31-1-(w-1), else lane 0; the other lanes are consecutive
         IDs with the same key and position and demand 0. S3/S4/H/X: IDs 0..3, parameter group 7.
  S3/S4: seed 4711. S4: the perturbed owner takes one raw word before step 0; demand 1 + step % 4 for all.
  H with spare: a real Gaussian drawn one block earlier; at counter zero there is no earlier block, and the
         frozen constant SPARE is installed instead.
  X (not in the manifest): one chain over widths 1, 2, 4 with the same four owners, see chain().

  PC W <w> <i> <ok> <on_host> w1..w8 u1..u4
  PC S <i> <w> <owner> w1..w8 u1..u4 c0 c1 c2 c3 p position
  PC H <i> <w> <leg> <owner> gcos saved ndev w1..w8 du1..du4 nh hu1..hu4 odd drawn refused c0 c1 c2 c3 p position
  PC X <stage> <w> <owner> (same fields as H from gcos on)
  PC R <i> <w> <refused> <state_equal> <bytes> <control_ok>
"""
import argparse
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "Prog.tests")]
import philox_manifest as manifest  # noqa: E402
import philox_reference as ref  # noqa: E402

SECTIONS = ("W", "S", "H", "R", "X")
SEED, GROUP, IDS = 4711, 7, (0, 1, 2, 3)
SPARE = float(ref.GAUSSIANS[3][3])
ZERO = "0" * 16


def bits(x):
    return struct.pack(">d", x).hex()


def number(h):
    return struct.unpack(">d", bytes.fromhex(h))[0]


def rows():
    return [line.split() for line in manifest.text().splitlines()]


def pad(values, n, fill):
    return list(values) + [fill] * (n - len(values))


def uniforms(raw):
    return [bits(ref.uniform(raw[j], raw[j + 1])) for j in range(0, len(raw) - 1, 2)]


def window(k, c, p, n):
    """One Philox_window request: (ok, words, uniform bits)."""
    refused = (0, [0] * 8, [ZERO] * 4)
    if not all(0 <= x <= ref.U32_MAX for x in (*k, *c)) or not 0 <= p <= 4 or not 0 <= n <= 4:
        return refused
    try:
        raw = ref.take_words(k, c, p, 2 * n)[0]
    except (ValueError, OverflowError):
        return refused
    return 1, pad(raw, 8, 0), pad(uniforms(raw), 4, ZERO)


def lane_of(owner, w):
    return w - 1 if owner > ref.I32_MAX - (w - 1) else 0


def s_record(key, c, p, n, position):
    raw, after, q = ref.take_words(key, c, p, 2 * n)
    return [*pad(raw, 8, 0), *pad(uniforms(raw), 4, ZERO), *after, q, position + n], after, q


def expected_w(data, w):
    out = {}
    for i, row in enumerate(data):
        if row[0][0] == "W":
            k0, k1, *c, p, n = map(int, row[1:])
            ok, words, us = window((k0, k1), tuple(c), p, n)
            out["W", w, i] = [ok, 0, *words, *us]
    return out


def expected_s(data, w):
    out, streams = {}, {}
    for i, row in enumerate(data):
        if row[0][0] != "S" or int(row[1]) != w:
            continue
        v = list(map(int, row[2:]))
        if row[0] in ("S1", "S2"):
            if row[0] == "S1":
                k0, k1, c0, c1, target, group, p, n = v
                key, low, advance = (k0, k1), (c0, c1), 0
            else:
                seed, group, target, advance, n = v
                key, low, p = ref.fresh(seed, group, target)[0], (0, 0), 0
            lane = lane_of(target, w)
            for j in range(w):
                c = (*low, target - lane + j, group)
                q = p
                if advance:
                    _, c, q = ref.take_words(key, c, q, advance)
                out["S", i, w, j] = s_record(key, c, q, n if j == lane else 0, 0)[0]
            continue
        if row[0] == "S3":
            step, _, *demand = v
            stream = "S3"
        else:
            perturbed, step, _ = v
            stream, demand = ("S4", perturbed), [1 + step % 4] * 4
        if step == 0:
            streams[stream] = []
            for j in IDS:
                key, c = ref.fresh(SEED, GROUP, j)
                p = 0
                if row[0] == "S4" and j == perturbed:
                    _, c, p = ref.take_words(key, c, p, 1)
                streams[stream].append([key, c, p, 0])
        for j in IDS:
            key, c, p, position = streams[stream][j]
            record, after, q = s_record(key, c, p, demand[j], position)
            out["S", i, w, j] = record
            streams[stream][j] = [key, after, q, position + demand[j]]
    return out


def left(c, p):
    """Words from the cursor to the end of the following block (only the rest of the last block)."""
    return 4 - p if c[:2] == ref.LAST[:2] else 8 - p


class Owner:
    """Reference stream with the event position."""

    def __init__(self, key, c, p=0):
        self.key, self.c, self.p, self.position, self.spare = key, c, p, 0, None

    def words(self, n):
        raw, self.c, self.p = ref.take_words(self.key, self.c, self.p, n)
        return list(raw)

    def uniforms(self, n):
        self.position += n
        return self.words(2 * n)

    def gaussian(self):
        if self.spare is not None:
            value, self.spare = self.spare, None
            return value
        raw = self.uniforms(2)
        value, self.spare = ref.gaussian_pair(*(ref.uniform(*raw[j:j + 2]) for j in (0, 2)))
        return value


def tail(o, ndev, by_host, gcos, saved):
    """Fields gcos..position of an H or X record. Gaussians are Decimal (tolerance), the rest exact."""
    nh, hu, odd = 0, [], -1
    n = left(o.c, o.p)
    raw = o.uniforms(ndev)
    du = uniforms(raw)
    if by_host:
        n = left(o.c, o.p)
        nh = n // 2
        hu = uniforms(o.uniforms(nh))
    else:
        n -= 2 * ndev
    if n % 2:
        odd = o.words(1)[0]
    drawn = o.gaussian() if o.spare is not None else ZERO
    refused = 0
    if o.c[:2] == ref.LAST[:2]:
        try:
            ref.take_words(o.key, o.c, o.p, 2)
        except (ValueError, OverflowError):
            refused = 1
    return [gcos, saved, ndev, *pad(raw, 8, 0), *pad(du, 4, ZERO), nh, *pad(hu, 4, ZERO), odd, drawn,
            refused, *o.c, o.p, o.position]


def expected_h(data, w):
    out = {}
    for i, row in enumerate(data):
        if row[0] != "H" or int(row[1]) != w:
            continue
        _, _, tag, *v = row
        k0, k1, c0, c1, p, spare = map(int, v)
        for leg in ("h2d", "d2h"):
            for j in IDS:
                o = Owner((k0, k1), (c0, c1, j, GROUP), p)
                gcos = saved = ZERO
                if spare:
                    if tag == "start":
                        o.spare, saved = number(bits(SPARE)), bits(SPARE)
                    else:
                        # Four words back: the same position in the previous block (p = 4 is position 0).
                        o.c, o.p = ((c0, c1, j, GROUP), 0) if p == 4 else ((c0 - 1, c1, j, GROUP), p)
                        gcos = o.gaussian()
                        saved = o.spare
                if leg == "h2d":
                    record = tail(o, left(o.c, o.p) // 2, False, gcos, saved)
                else:
                    rest = 4 * (2**64 - (o.c[1] << 32) - o.c[0]) - o.p if o.p < 4 else 0
                    record = tail(o, 1 if rest >= 2 else 0, True, gcos, saved)
                out["H", i, w, leg, j] = record
    return out


def chain():
    """gaussian; width 1: 1 uniform; raw word; width 2: 2 uniforms; width 4: 3 uniforms; host tail and spare."""
    out = {}
    for j in IDS:
        o = Owner(*ref.fresh(SEED, GROUP, j))
        gcos = o.gaussian()
        saved = o.spare
        for stage, w, n in ((1, 1, 1), (2, 2, 2), (3, 4, 3)):
            if stage == 2:
                o.words(1)
            raw = o.uniforms(n)
            out["X", stage, w, j] = [gcos, saved, n, *pad(raw, 8, 0), *pad(uniforms(raw), 4, ZERO), 0,
                                     *[ZERO] * 4, -1, ZERO, 0, *o.c, o.p, o.position]
        m = left(o.c, o.p)
        hu = uniforms(o.uniforms(m // 2))
        odd = o.words(1)[0] if m % 2 else -1
        drawn = o.gaussian()
        out["X", 4, 0, j] = [gcos, saved, 0, *[0] * 8, *[ZERO] * 4, m // 2, *pad(hu, 4, ZERO), odd, drawn, 0,
                             *o.c, o.p, o.position]
    return out


def expected(section, w):
    data = rows()
    if section == "X":
        return chain()
    if section == "R":
        return {("R", i, w): [1, 1, 0, 1] for i, row in enumerate(data) if row[0] == "R" and int(row[1]) == w}
    return {"W": expected_w, "S": expected_s, "H": expected_h}[section](data, w)


# gcos, saved and drawn inside an H/X record
GCOS, SAVED, DRAWN = 0, 1, 21
KEYS = {"W": 3, "S": 4, "H": 5, "X": 4, "R": 3}


def parse(text):
    out = {}
    for line in text.splitlines():
        if not line.startswith("PC "):
            continue
        f = line.split()[1:]
        n = KEYS[f[0]]
        key = (f[0], *(x if x.isalpha() or x in ("h2d", "d2h") else int(x) for x in f[1:n]))
        if key in out:
            raise AssertionError(f"duplicate record {key}")
        out[key] = [x.lower() if len(x) == 16 and all(c in "0123456789abcdefABCDEF" for c in x) else int(x)
                    for x in f[n:]]
    return out


def differences(actual, want, on_host):
    """Yield (key, field index, got, expected). on_host: the value the in-kernel witness must report (W)."""
    for key in sorted(set(want) - set(actual), key=str):
        yield key, "missing", None, None
    for key in sorted(set(actual) - set(want), key=str):
        yield key, "extra", None, None
    for key in sorted(set(want) & set(actual), key=str):
        got, exp = actual[key], list(want[key])
        if key[0] == "W":
            exp[1] = on_host
        if len(got) != len(exp):
            yield key, "length", len(got), len(exp)
            continue
        for i, (a, b) in enumerate(zip(got, exp)):
            if key[0] in "HX" and i in (GCOS, SAVED, DRAWN) and not isinstance(b, str):
                try:
                    ref.check_gaussian(number(a), b)
                except (AssertionError, TypeError, ValueError):
                    yield key, i, a, str(b)
            elif a != b:
                yield key, i, a, b
        # Restore invariance, only where the reference left a tolerance: the same bits come back.
        if key[0] in "HX" and not isinstance(exp[SAVED], str) and not isinstance(exp[DRAWN], str) \
                and got[DRAWN] != got[SAVED]:
            yield key, "spare-bits", got[DRAWN], got[SAVED]


def check(text, section, w, on_host):
    want = expected(section, w)
    bad = list(differences(parse(text), want, on_host))
    if bad:
        kind = "executed on host" if any(b[1] == 1 and b[0][0] == "W" for b in bad) else "mismatch"
        raise AssertionError(f"{kind}: {len(bad)} differences, first {bad[0]}")
    return len(want)


def check_control(text, fault, w, on_host):
    """A device fault control passes only if the differences have exactly its own signature."""
    want = expected("H" if fault[0] == "h" else "W", w)
    actual = parse(text)
    bad = list(differences(actual, want, on_host))
    if not bad:
        raise AssertionError(f"control {fault} went undetected")
    for key, i, got, exp in bad:
        if fault == "h1":      # one word too far: any value of the first owner only
            if key[4] != 0:
                raise AssertionError(f"control h1: another owner differs: {key} {i}")
            continue
        if fault == "h2":      # one bit of the saved Gaussian of the first owner: the drawn spare only
            if key[4] != 0 or i not in (DRAWN, "spare-bits"):
                raise AssertionError(f"control h2: wrong signature {key} {i}")
            continue
        if isinstance(i, str):
            raise AssertionError(f"control {fault}: unrelated failure {key} {i}")
        if fault == "c1":      # C0/C1 of two lanes swapped: words (and their uniforms) only
            good = i >= 2
        elif fault == "c2":    # bit 0 of word 2: that word only, uniforms unchanged
            good = i == 3 and got ^ exp == 1
        else:                  # c3: a record carries another case's result
            good = i != 1 and any(o[i] == got for k, o in want.items() if k != key)
        if not good:
            raise AssertionError(f"control {fault}: wrong signature {key} field {i}: {got} for {exp}")
    return len(bad)


def host_requests():
    """GNU host leg: W1..W4 and S as word requests to the scalar driver Prog.tests/philox_host.F90."""
    data = rows()
    for i, row in enumerate(data):
        if row[0] in ("W1", "W2", "W3", "W4"):
            k0, k1, *c, p, n = map(int, row[1:])
            yield (k0, k1), tuple(c), p, 2 * n
    for key, record in expected_s(data, 1).items():
        # Recover the start cursor of each record from the reference cursor after it.
        row = data[key[1]]
        after, q, n = tuple(record[12:16]), record[16], sum(1 for u in record[8:12] if u != ZERO)
        end = 4 * ((after[1] << 32) + after[0]) + q - 2 * n
        block = min(end // 4, 2**64 - 1)
        if row[0] == "S1":
            k = (int(row[2]), int(row[3]))
        else:
            k = ref.fresh(int(row[2]) if row[0] == "S2" else SEED, after[3], after[2])[0]
        yield k, (block & ref.U32_MAX, block >> 32, *after[2:]), end - 4 * block, 2 * n


def check_host(executable):
    requests = list(host_requests())
    want = []
    for k, c, p, n in requests:
        try:
            raw, after, q = ref.take_words(k, c, p, n)
            want.append((1, k, after, q, list(raw)))
        except OverflowError:
            want.append((0, k, c, p, [-1] * n))
    data = "".join(" ".join(map(str, (*k, *c, p, n))) + "\n" for k, c, p, n in requests)
    run = subprocess.run([executable], input=data, text=True, stdout=subprocess.PIPE, timeout=90, check=True)
    lines = run.stdout.splitlines()
    if len(lines) != len(want):
        raise AssertionError(f"{len(lines)} of {len(want)} host responses")
    for line, (k, c, p, n), (ok, key, after, q, words) in zip(lines, requests, want):
        block, result = line.split("|")
        ref.check_words(map(int, block.split()), ref.BLOCKS.get((k, c), ref.block(k, c)))
        if list(map(int, result.split())) != [ok, *key, *after, q, *words]:
            raise AssertionError(f"host request {(k, c, p, n)}")
    return len(lines)


REFUSAL = "invalid or exhausted Philox group"
TERMINATING = ("exhausted", "event-overflow", "pending-ticket")


def drive(command, section, width, fault="none", device=False):
    """Run the driver once and judge its records. command: how to start 85-resident."""
    with tempfile.TemporaryDirectory() as tmp:
        cases = Path(tmp) / "manifest.txt"
        cases.write_text(manifest.text())
        run = subprocess.run([*command, "cases", str(cases), section, str(width), fault, bits(SPARE)], cwd=tmp,
                             text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=600, check=False)
    out = run.stdout
    print("\n".join(line for line in out.splitlines() if not line.startswith("PC "))[-3000:])
    on_host = 0 if device or "initial device=F" in out else 1
    if section == "T":
        # A refusal ends the run; a signal or an unrelated failure does not count.
        if not 0 < run.returncode < 126 or REFUSAL not in out or "philox cases failed" in out \
                or "Program received signal" in out:
            raise AssertionError(f"missing refusal of the {fault} group: rc={run.returncode}")
        print(f"PASS refusal {fault} width {width}")
        return out
    if run.returncode or f"philox cases done {section} width {width}" not in out:
        raise AssertionError(f"driver {section} width {width} failed: rc={run.returncode} {out[-1500:]}")
    if fault == "none":
        print(f"PASS {section} width {width}: {check(out, section, width, on_host)} records")
    else:
        count = check_control(out, fault, width, on_host)
        print(f"PASS control {fault} width {width}: detected, {count} differences of its own signature")
    return out


def run_section(command, section, width, fault, device):
    """All widths of one CTest, or the one given."""
    widths = [width] if width else {"X": [1], "T": [4]}.get(section, manifest.WIDTHS)
    if not width and fault in ("c1", "c3"):
        widths = [w for w in widths if w > 1]
    for w in widths:
        for f in TERMINATING if section == "T" and fault == "none" else [fault]:
            drive(command, section, w, f, device)


def render(records):
    """Format records as driver lines (selftest only)."""
    return "".join("PC " + " ".join(map(str, (*k, *(x if isinstance(x, (int, str)) else bits(float(x))
                                                    for x in v)))) + "\n" for k, v in records.items())


def selftest():
    def rejects(name, fn, text=""):
        try:
            fn()
        except AssertionError as error:
            if text and text not in str(error):
                raise AssertionError(f"{name}: failed for another reason: {error}") from None
            return
        raise AssertionError(f"planted fault not detected: {name}")

    planted = 0
    for section, w in [(s, w) for s in "WSHR" for w in manifest.WIDTHS] + [("X", 0)]:
        want = expected(section, w)
        check(render(want), section, w, 0)
        key = next(k for k, v in want.items() if section == "R" or any(x not in (0, ZERO) for x in v[3:11]))
        good = render(want)
        lines = good.splitlines(True)
        for name, text in (("missing", "".join(lines[1:])), ("duplicate", good + lines[0])):
            rejects(f"{section} {name}", lambda: check(text, section, w, 0))
            planted += 1
        for i in range(len(want[key])):
            wrong = {k: list(v) for k, v in want.items()}
            x = wrong[key][i]
            if isinstance(x, str):
                wrong[key][i] = bits(number(x) + 2.0**-43) if x != ZERO else bits(1.0)
            elif isinstance(x, int):
                wrong[key][i] = x ^ 1
            else:
                wrong[key][i] = bits(float(x) + 2.0**-43)
            if section == "W" and i == 1:
                rejects("host witness", lambda: check(render(wrong), section, w, 0), "executed on host")
            else:
                rejects(f"{section} field {i}", lambda: check(render(wrong), section, w, 0))
            planted += 1
    # Controls: each signature accepted, any other fault under that name rejected.
    want = expected("W", 4)
    keys = list(want)[:2]
    c1, c2, c3 = ({k: list(v) for k, v in want.items()} for _ in range(3))
    for k in keys:
        c1[k][2:6] = ref.block(ref.ZERO_KEY, (9, 9, 9, k[2]))
    c2[keys[0]][3] ^= 1
    c3[keys[0]], c3[keys[1]] = list(want[keys[1]]), list(want[keys[0]])
    for fault, records in (("c1", c1), ("c2", c2), ("c3", c3)):
        check_control(render(records), fault, 4, 0)
        rejects(f"{fault} undetected", lambda: check_control(render(want), fault, 4, 0))
        planted += 1
    rejects("c2 with c1 output", lambda: check_control(render(c1), "c2", 4, 0), "wrong signature")
    # A wrong value that ALF agrees on with itself is still wrong: saved and drawn spare changed together,
    # and the same wrong word in every width.
    h = expected("H", 2)
    key = next(k for k, v in h.items() if not isinstance(v[SAVED], str))
    wrong = {k: list(v) for k, v in h.items()}
    wrong[key][SAVED] = wrong[key][DRAWN] = bits(float(h[key][DRAWN]) + 2.0**-20)
    rejects("self-consistent spare", lambda: check(render(wrong), "H", 2, 0))
    for w in manifest.WIDTHS:
        records = expected("W", w)
        records[next(iter(records))][2] ^= 1
        rejects("same wrong word in all widths", lambda: check(render(records), "W", w, 0))
    # A copied seed under ID 0 is not a reference for another owner.
    records = expected("S", 4)
    copied = {k: records[(*k[:3], 0)] if (*k[:3], 0) in records else v for k, v in records.items()}
    rejects("ID-0 reference for another owner", lambda: check(render(copied), "S", 4, 0))
    # The handoff controls: their own signature only.
    want = expected("H", 1)
    key = next(k for k, v in want.items() if k[4] == 0 and not isinstance(v[DRAWN], str))
    for fault, field in (("h1", 3), ("h2", DRAWN)):
        wrong = {k: list(v) for k, v in want.items()}
        wrong[key][field] = bits(2.0) if field == DRAWN else wrong[key][field] + 1
        check_control(render(wrong), fault, 1, 0)
        rejects(f"{fault} undetected", lambda: check_control(render(want), fault, 1, 0))
        other = (*key[:4], 1)
        wrong[other] = wrong[key]
        rejects(f"{fault} other owner", lambda: check_control(render(wrong), fault, 1, 0))
    host = list(host_requests())
    print(f"selftest PASS: {planted + 10} planted faults detected; manifest {manifest.SHA256[:12]}; "
          f"host requests {len(host)}; records " +
          " ".join(f"{s}{w}={len(expected(s, w))}" for s in "WSHR" for w in manifest.WIDTHS) +
          f" X={len(chain())}")


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("command", choices=("selftest", "run", "check", "control", "host", "manifest"))
    cli.add_argument("path", nargs="?", help="check/control: driver output; host: the scalar driver")
    cli.add_argument("--driver", nargs="+", help="run: how to start 85-resident (launcher and path)")
    cli.add_argument("--device", action="store_true", help="run: require execution on the device")
    cli.add_argument("--section", choices=(*SECTIONS, "T"))
    cli.add_argument("--width", type=int, default=0)
    cli.add_argument("--fault", default="none", choices=("none", "c1", "c2", "c3", "h1", "h2", *TERMINATING))
    cli.add_argument("--on-host", type=int, default=0, help="1 for GNU GPU=host, 0 for a device run")
    a = cli.parse_args()
    if a.command == "run":
        run_section(a.driver, a.section, a.width, a.fault, a.device)
        return
    if a.command == "selftest":
        selftest()
    elif a.command == "manifest":
        print(manifest.text(), end="")
    elif a.command == "host":
        print(f"PASS {check_host(a.path)} host requests")
    elif a.command == "check":
        print(f"PASS {check(Path(a.path).read_text(), a.section, a.width, a.on_host)} records")
    else:
        print(f"PASS control {a.fault}: {check_control(Path(a.path).read_text(), a.fault, a.width, a.on_host)} differences")


if __name__ == "__main__":
    main()
