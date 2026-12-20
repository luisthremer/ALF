#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Check the compiled conversions and mixed requests against #363."""
from pathlib import Path
import struct
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import philox_reference as ref

LIMIT = 2**63 - 1


def real(bits):
    return struct.unpack('>d', struct.pack('>q', bits))[0]


def pair(u):
    # Invert the midpoint map on an exact binary fraction. The twelve
    # discarded bits cannot affect either a uniform or a Gaussian.
    bin_index = int(u * 2**52)
    return divmod(bin_index << 12, 2**32)


def forced():
    for a, b, u, n, index in ref.UNIFORMS:
        yield (a, b, *pair(ref.DECISION)), u, n, index, ref.gaussian_pair(u, ref.DECISION)
    # 6361 * 1416003655831 = 2**53 - 1. The product is one ulp below
    # one, but adding 0.5 rounds to 1.5 and the legacy NINT would pick 2.
    u = 1416003655831 * 2.0**-53
    yield (*pair(u), 0, 0), u, 6361, 1, ref.gaussian_pair(u, ref.LO)
    for u, v, cosine, sine in ref.GAUSSIANS:
        yield (*pair(u), *pair(v)), u, 1, 1, (cosine, sine)


def scripts():
    start = ref.State(ref.ZERO_KEY, ref.START)
    # A proposal skips its decision or consumes the ticket even on rejection.
    yield start, "UGUG"
    yield start, "UTUR"
    for _, _, _, key, counter in ref.MAPPINGS:
        for p in range(4):
            yield ref.State(key, counter, p), "GURITNGGRRGUUGG"
    for p in range(4):
        carry = (ref.U32_MAX, 0, *ref.LAST[2:])
        yield ref.State(ref.HIGH_KEY, carry, p), "GURTG"
    for p in range(5):
        for sequence in ("GUTIRGG", "UGIGR", "TGRU"):
            yield ref.State(ref.HIGH_KEY, ref.LAST, p), sequence
    for remaining in range(3):
        for sequence in ("GUTIGRG", "UGTR", "TIGN"):
            yield start._replace(position=LIMIT - remaining), sequence


def check_step(state, op, row):
    ok, value, *actual = row
    key, counter, p, position, has_spare, spare = state
    cached = op == 'G' and has_spare
    fresh = op == 'G' and not cached
    events = 0 if cached or op == 'R' else (2 if fresh else 1)
    count = 1 if op == 'R' else 2 * events
    try:
        if op == 'N' or position + events > LIMIT:
            raise OverflowError
        words, after, q = ref.take_words(key, counter, p, count)
    except OverflowError:
        if ok or value != (-1 if op == 'R' else 0):
            raise AssertionError(f"partial or accepted request {op} at {state}")
    else:
        if ok != 1:
            raise AssertionError(f"refused {op} at {state}")
        counter, p, position = after, q, position + events
        if cached:
            ref.check_bits(real(value), spare)
            has_spare, spare = False, 0.0
        elif fresh:
            x, y = ref.gaussian_pair(ref.uniform(*words[:2]), ref.uniform(*words[2:]))
            ref.check_gaussian(real(value), x)
            ref.check_gaussian(real(actual[-1]), y)
            # Retain this build's sine. All subsequent copies must be exact.
            has_spare, spare = True, real(actual[-1])
        elif op == 'R':
            ref.check_words([value], words)
        elif op == 'I':
            expected = ref.choice(ref.uniform(*words), ref.I32_MAX)
            if value != expected:
                raise AssertionError(f"index {value} differs from {expected}")
        else:
            ref.check_bits(real(value), ref.uniform(*words))
    expected = (*key, *counter, p, position, int(has_spare))
    if tuple(actual[:-1]) != expected:
        raise AssertionError(f"cursor or spare after {op} at {state}: {actual[:-1]} != {expected}")
    ref.check_bits(real(actual[-1]), spare)
    return ref.State(key, counter, p, position, has_spare, spare)


def check(executable):
    cases = list(forced())
    requests = list(scripts())
    data = [str(len(cases))]
    data.extend(' '.join(map(str, (*words, n))) for words, _, n, _, _ in cases)
    data.extend(' '.join(map(str, (*s.key, *s.counter, s.p, s.position, script))) for s, script in requests)
    run = subprocess.run([executable], input='\n'.join(data) + '\n', text=True,
                         stdout=subprocess.PIPE, timeout=90, check=True)
    records = iter(run.stdout.splitlines())
    for _, expected, _, index, (x, y) in cases:
        u, chosen, cosine, sine = map(int, next(records).split())
        ref.check_bits(real(u), expected)
        if chosen != index:
            raise AssertionError(f"forced index {chosen} differs from {index}")
        ref.check_gaussian(real(cosine), x)
        ref.check_gaussian(real(sine), y)
    steps = refused = 0
    for start, script in requests:
        uninterrupted = [next(records) for _ in script]
        resumed = [next(records) for _ in script]
        if resumed != uninterrupted:
            raise AssertionError(f"split stream differs for {start} {script}")
        state = start
        for op, row in zip(script, uninterrupted):
            result = list(map(int, row.split()))
            state = check_step(state, op, result)
            steps += 1
            refused += result[0] == 0
    if next(records, None) is not None:
        raise AssertionError("extra results")
    print(f"PASS {len(cases)} forced pairs, {len(requests)} scripts, "
          f"{steps} requests uninterrupted and restored, {refused} refusals per path")


if __name__ == '__main__':
    check(sys.argv[1])
