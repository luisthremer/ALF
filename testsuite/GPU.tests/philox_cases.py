"""Check the B13 driver output against the independent reference (issue #375).

Reference independence: every expected value comes from philox_reference.py (pure Python, frozen B1 constants)
and the fixed manifest. expected() has no access to any ALF output. The one comparison of two ALF values is
"the saved spare has the same bits after export and restore"; it can only add a failure, the value itself is
checked against the reference as well.

Driver: any program with the mode `cases <manifest> <section> <width> <fault> <spare bits>` (the device driver of the removed
GPU route is gone; `host` and `selftest` are what the ctest runs). Record lines start with "PC"; integers in decimal, binary64 as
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
      returned moved1 moved2   (returned: value of the refused uniform, -1 if none was tried; moved1, moved2: first and
      second exchange gave a new ticket generation (1), 2 if the cursor cannot prepare one, -1 if no exchange)
  PC X <stage> <w> <owner> (same fields as H from gcos on)
  PC R <i> <w> <refused> <bytes> <control_ok> <asked> then per owner k0 k1 c0 c1 c2 c3 p position has_spare
      (the state after the refused call, judged here against the reference; asked: request columns the refused
      call filled; 0 for width 1, wrong-group and swapped-owners at width 2, where no lane precedes the refusal)
  PC Q <i> <w> <owner> <held1> <held2> u1 u2 u3 c0 c1 c2 c3 p position moved   (<i>: line of philox_supplement.py)
"""
import argparse
import contextlib
import io
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "Prog.tests")]
import philox_manifest as manifest  # noqa: E402
import philox_reference as ref  # noqa: E402
import philox_supplement as supplement  # noqa: E402

SECTIONS = ("W", "S", "H", "R", "X", "Q")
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

    def probe(self):
        """1 if a ticket can be prepared at this cursor, else 2."""
        try:
            ref.take_words(self.key, self.c, self.p, 2)
        except (ValueError, OverflowError):
            return 2
        return 1

    def gaussian(self):
        if self.spare is not None:
            value, self.spare = self.spare, None
            return value
        raw = self.uniforms(2)
        value, self.spare = ref.gaussian_pair(*(ref.uniform(*raw[j:j + 2]) for j in (0, 2)))
        return value


def asked(fault, w):
    """Lanes accepted before the refused one. The faulty owner is the last lane of the group; a foreign group
    handle already fails the view check, before any request."""
    if fault == "wrong-group":
        return 0
    if fault == "swapped-owners":
        return max(w - 2, 0)
    return w - 1


def refused_states(fault):
    """The four owners after a refused call: fresh, the last one as the fault of the case left it."""
    out = []
    for j in IDS:
        o = Owner(*ref.fresh(SEED, GROUP, j))
        if j == IDS[-1]:
            if fault == "exhausted":
                o.c, o.p = (*ref.LAST[:2], j, GROUP), 3
            elif fault == "event-overflow":
                o.position = 2**63 - 1
            elif fault in ("pending-ticket", "open-window"):     # one uniform, already consumed
                o.uniforms(1)
        out += [*o.key, *o.c, o.p, o.position, 0]
    return out


def expected_q(w):
    out = {}
    for i, row in enumerate(supplement.text().splitlines()):
        _, width, kind = row.split()
        if int(width) != w:
            continue
        for j in IDS:
            o = Owner(*ref.fresh(SEED, GROUP, j))
            if kind == "queued-window":
                us = uniforms(o.uniforms(2))
            elif kind == "prepared-ticket":
                us = uniforms(o.uniforms(1)) + [ZERO]
            else:      # one raw word, then a staged window of the two given draws
                o.words(1)
                o.uniforms(2)
                us = [bits(0.5), bits(0.25)]
            us += uniforms(o.uniforms(1))
            out["Q", i, w, j] = [1, 1, *us, *o.c, o.p, o.position, 1]
    return out


def tail(o, ndev, by_host, gcos, saved):
    """Fields gcos..position of an H or X record. Gaussians are Decimal (tolerance), the rest exact."""
    nh, hu, odd = 0, [], -1
    n = left(o.c, o.p)
    first = o.probe()
    raw = o.uniforms(ndev)
    du = uniforms(raw)
    second = o.probe() if by_host else -1
    if by_host:
        n = left(o.c, o.p)
        nh = n // 2
        hu = uniforms(o.uniforms(nh))
    else:
        n -= 2 * ndev
    if n % 2:
        odd = o.words(1)[0]
    drawn = o.gaussian() if o.spare is not None else ZERO
    refused, returned = 0, bits(-1.0)
    if o.c[:2] == ref.LAST[:2]:
        returned = bits(0.0)
        try:
            ref.take_words(o.key, o.c, o.p, 2)
        except (ValueError, OverflowError):
            refused = 1
    return [gcos, saved, ndev, *pad(raw, 8, 0), *pad(du, 4, ZERO), nh, *pad(hu, 4, ZERO), odd, drawn,
            refused, *o.c, o.p, o.position, returned, first, second]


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
            moved = o.probe()
            raw = o.uniforms(n)
            out["X", stage, w, j] = [gcos, saved, n, *pad(raw, 8, 0), *pad(uniforms(raw), 4, ZERO), 0,
                                     *[ZERO] * 4, -1, ZERO, 0, *o.c, o.p, o.position, bits(-1.0), moved, -1]
        m = left(o.c, o.p)
        moved = o.probe()
        hu = uniforms(o.uniforms(m // 2))
        odd = o.words(1)[0] if m % 2 else -1
        drawn = o.gaussian()
        out["X", 4, 0, j] = [gcos, saved, 0, *[0] * 8, *[ZERO] * 4, m // 2, *pad(hu, 4, ZERO), odd, drawn, 0,
                             *o.c, o.p, o.position, bits(-1.0), moved, -1]
    return out


def expected(section, w):
    data = rows()
    if section == "X":
        return chain()
    if section == "R":
        return {("R", i, w): [1, 0, 1, asked(row[2], w), *refused_states(row[2])]
                for i, row in enumerate(data) if row[0] == "R" and int(row[1]) == w}
    if section == "Q":
        return expected_q(w)
    return {"W": expected_w, "S": expected_s, "H": expected_h}[section](data, w)


# gcos, saved and drawn inside an H/X record
GCOS, SAVED, DRAWN = 0, 1, 21
KEYS = {"W": 3, "S": 4, "H": 5, "X": 4, "R": 3, "Q": 4}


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
        try:
            out[key] = [x.lower() if len(x) == 16 and all(c in "0123456789abcdefABCDEF" for c in x) else int(x)
                        for x in f[n:]]
        except ValueError:
            raise AssertionError(f"broken record {key}: {line!r}") from None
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
        # Restore invariance: the saved spare that is drawn after the exchange has the same bits, also where the
        # value itself has only the tolerance of a fresh Gaussian.
        if key[0] in "HX" and exp[SAVED] != ZERO and exp[DRAWN] != ZERO and got[DRAWN] != got[SAVED]:
            yield key, "spare-bits", got[DRAWN], got[SAVED]
    # The width chain restores one spare four times: the bits of the first one, not only within the tolerance.
    for key in sorted(k for k in actual if k[0] == "X" and k[1] > 1):
        first = actual.get(("X", 1, 1, key[3]))
        if first and len(actual[key]) > SAVED and actual[key][SAVED] != first[SAVED]:
            yield key, "spare-bits", actual[key][SAVED], first[SAVED]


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
        elif fault == "c2":    # bit 0 of word 2: that word only, the uniforms computed from it unchanged
            good = i == 3 and got ^ exp == 1 and want[key][10] != ZERO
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
    run = subprocess.run([executable], input=data, text=True, stdout=subprocess.PIPE, timeout=900, check=True)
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
    """Run the driver once and judge its records. command: how to start it."""
    with tempfile.TemporaryDirectory() as tmp:
        cases = Path(tmp) / "manifest.txt"
        cases.write_text(supplement.text() if section == "Q" else manifest.text())
        run = subprocess.run([*command, "cases", str(cases), section, str(width), fault, bits(SPARE)], cwd=tmp,
                             text=True, capture_output=True, timeout=600, check=False)
    # The streams stay apart: a status message on stderr must not land inside a record. Records come from stdout
    # only; the error texts count on either stream.
    out, err = run.stdout, run.stderr
    both = out + "\n" + err
    print("\n".join(line for line in out.splitlines() if not line.startswith("PC "))[-3000:], flush=True)
    print(err[-3000:], file=sys.stderr, flush=True)
    if device and ("initial device=F" not in out or "initial device=T" in both):
        raise AssertionError(f"missing offload confirmation for {section} width {width}")
    on_host = 0 if "initial device=F" in both else 1
    if section == "T":
        # A refusal ends the run; a signal or an unrelated failure does not count.
        if not 0 < run.returncode < 126 or REFUSAL not in both or "philox cases failed" in both \
                or "Program received signal" in both:
            raise AssertionError(f"missing refusal of the {fault} group: rc={run.returncode}")
        print(f"PASS refusal {fault} width {width}")
        return out
    if run.returncode or f"philox cases done {section} width {width}" not in out:
        raise AssertionError(f"driver {section} width {width} failed: rc={run.returncode} {both[-1500:]}")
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
    for section, w in [(s, w) for s in "WSHRQ" for w in manifest.WIDTHS] + [("X", 0)]:
        want = expected(section, w)
        check(render(want), section, w, 0)
        key = next(k for k, v in want.items() if section in "RQ" or any(x not in (0, ZERO) for x in v[3:11]))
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
    planted += 10 + selftest_records(rejects) + selftest_drive(rejects) + selftest_host(rejects)
    host = list(host_requests())
    print(f"selftest PASS: {planted} planted faults detected; manifest {manifest.SHA256[:12]}; "
          f"supplement {supplement.SHA256[:12]} with {len(list(supplement.cases()))} cases; "
          f"host requests {len(host)}; records " +
          " ".join(f"{s}{w}={len(expected(s, w))}" for s in "WSHRQ" for w in manifest.WIDTHS) +
          f" X={len(chain())}")


def selftest_records(rejects):
    """Extra records, record length, spare bits (also across the width chain) and the c1/c2 signatures."""
    want = expected("W", 4)
    key = next(iter(want))
    extra = dict(want)
    extra["W", 4, 10**6] = want[key]
    rejects("extra record", lambda: check(render(extra), "W", 4, 0), "extra")
    longer = {k: list(v) for k, v in want.items()}
    longer[key] += [0]
    rejects("record length", lambda: check(render(longer), "W", 4, 0), "length")
    wrong = {k: list(v) for k, v in want.items()}
    wrong[key][0] ^= 1
    rejects("c1 in the ok flag", lambda: check_control(render(wrong), "c1", 4, 0), "wrong signature")
    empty = next(k for k, v in want.items() if v[10] == ZERO)
    wrong = {k: list(v) for k, v in want.items()}
    wrong[empty][3] ^= 1
    rejects("c2 without a uniform to keep", lambda: check_control(render(wrong), "c2", 4, 0), "wrong signature")
    # One unit in the last place passes the tolerance of a fresh Gaussian and must still fail as a restore.
    h = expected("H", 1)
    key = next(k for k, v in h.items() if not isinstance(v[DRAWN], str))
    both = {k: [bits(float(x)) if i in (GCOS, SAVED, DRAWN) and not isinstance(x, str) else x
                for i, x in enumerate(v)] for k, v in h.items()}
    check(render(both), "H", 1, 0)
    wrong = {**both, key: [f"{int(y, 16) ^ 1:016x}" if i == DRAWN else y for i, y in enumerate(both[key])]}
    rejects("restored spare one bit off", lambda: check(render(wrong), "H", 1, 0), "spare-bits")
    x = {k: [bits(float(y)) if i in (GCOS, SAVED, DRAWN) and not isinstance(y, str) else y
             for i, y in enumerate(v)] for k, v in expected("X", 0).items()}
    check(render(x), "X", 0, 0)
    key = ("X", 2, 2, 0)
    wrong = {**x, key: [f"{int(y, 16) ^ 1:016x}" if i == SAVED else y for i, y in enumerate(x[key])]}
    rejects("spare changed across widths", lambda: check(render(wrong), "X", 0, 0), "spare-bits")
    silent = {k: [*v[:3], 0, *v[4:]] for k, v in expected("R", 4).items()}
    rejects("refused call never made", lambda: check(render(silent), "R", 4, 0))
    # An owner that advanced is found in every lane; a probe that never ran is not a new generation.
    r = expected("R", 2)
    for owner in IDS:
        moved = {k: list(v) for k, v in r.items()}
        moved[next(iter(moved))][4 + 9 * owner + 7] += 1
        rejects(f"owner {owner} advanced", lambda: check(render(moved), "R", 2, 0))
    for section, field in (("H", -2), ("H", -1), ("Q", -1)):
        records = expected(section, 2)
        key = next(k for k, v in records.items() if v[field] == 1)
        unprobed = {k: [bits(float(x)) if not isinstance(x, (int, str)) else x for x in v] for k, v in records.items()}
        unprobed[key][field] = 2
        rejects(f"{section} exchange not probed", lambda: check(render(unprobed), section, 2, 0))
    return 14


def selftest_drive(rejects):
    """The judgement of one driver run: exit code, completion line and the refusal of section T."""
    good = render(expected("R", 1)) + "philox cases done R width 1\n"
    with tempfile.TemporaryDirectory() as tmp:
        def fake(text, rc):
            f = Path(tmp) / "fake.py"
            f.write_text(f"import sys\nsys.stdout.write({text!r})\nsys.exit({rc})\n")
            return [sys.executable, "-B", str(f)]

        def run(text, rc, section="R", fault="none", device=False):
            with contextlib.redirect_stdout(io.StringIO()):
                drive(fake(text, rc), section, 1, fault, device)

        run(good, 0)
        run("initial device=F\n" + good, 0, device=True)
        for marker in ("", "initial device=T\n", "initial device=F\ninitial device=T\n"):
            rejects("missing or conflicting offload witness", lambda: run(marker + good, 0, device=True), "offload")
        run(REFUSAL + "\n", 1, "T", "exhausted")
        # A status message between two writes of one record: on stderr it must not reach the record, on stdout it
        # leaves a broken record that must fail.
        middle = good.index("\n") // 2
        message = "Resident group mapping width=1\n"
        for stream in (2, 1):
            f = Path(tmp) / "split.py"
            f.write_text(f"import os\nos.write(1, {good[:middle].encode()!r})\nos.write({stream}, "
                         f"{message.encode()!r})\nos.write(1, {good[middle:].encode()!r})\n")
            split = [sys.executable, "-B", str(f)]
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                if stream == 2:
                    drive(split, "R", 1)
                else:
                    rejects("message inside a record on stdout", lambda: drive(split, "R", 1))
        # The error texts count on either stream.
        f = Path(tmp) / "err.py"
        f.write_text(f"import sys\nsys.stderr.write({REFUSAL + chr(10)!r})\nsys.exit(1)\n")
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            drive([sys.executable, "-B", str(f)], "T", 1, "exhausted")
        rejects("exit code", lambda: run(good, 1), "failed")
        rejects("no completion line", lambda: run(render(expected("R", 1)), 0), "failed")
        rejects("refusal with exit 0", lambda: run(REFUSAL + "\n", 0, "T", "exhausted"), "missing refusal")
        rejects("refusal then signal", lambda: run(REFUSAL + "\n", 134, "T", "exhausted"), "missing refusal")
    return 8


def selftest_host(rejects):
    """The host leg must compare the generator block as well as the word request."""
    lines = []
    for k, c, p, n in host_requests():
        try:
            raw, after, q = ref.take_words(k, c, p, n)
            result = (1, *k, *after, q, *raw)
        except OverflowError:
            result = (0, *k, *c, p, *[-1] * n)
        lines.append(" ".join(map(str, ref.BLOCKS.get((k, c), ref.block(k, c)))) + "|" +
                     " ".join(map(str, result)))
    with tempfile.TemporaryDirectory() as tmp:
        def fake(rows):
            (Path(tmp) / "out").write_text("\n".join(rows) + "\n")
            f = Path(tmp) / "fake.sh"
            f.write_text(f"#!/bin/sh\ncat > /dev/null\ncat '{Path(tmp) / 'out'}'\n")
            f.chmod(0o700)
            return str(f)

        check_host(fake(lines))
        block, result = lines[0].split("|")
        first = block.split()
        first[0] = str(int(first[0]) ^ 1)
        rejects("host block word", lambda: check_host(fake([" ".join(first) + "|" + result, *lines[1:]])))
    return 1


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("command", choices=("selftest", "run", "check", "control", "host", "manifest"))
    cli.add_argument("path", nargs="?", help="check/control: driver output; host: the scalar driver")
    launch = cli.add_mutually_exclusive_group()
    launch.add_argument("--driver", nargs="+", help="run: how to start the driver (launcher and path)")
    launch.add_argument("--launch", nargs=argparse.REMAINDER, help="run: launcher, flags and driver, last on command line")
    cli.add_argument("--device", action="store_true", help="run: require execution on the device")
    cli.add_argument("--section", choices=(*SECTIONS, "T"))
    cli.add_argument("--width", type=int, default=0)
    cli.add_argument("--fault", default="none", choices=("none", "c1", "c2", "c3", "h1", "h2", *TERMINATING))
    cli.add_argument("--on-host", type=int, default=0, help="1 for GNU GPU=host, 0 for a device run")
    a = cli.parse_args()
    if a.command == "run":
        if not (a.launch or a.driver): cli.error("run needs --driver or --launch")
        run_section(a.launch or a.driver, a.section, a.width, a.fault, a.device)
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
