#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Compare the compiled primitive, iterator and in-memory adapter to #363."""
from pathlib import Path
import random
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import philox_reference as ref


def cases():
    for (key, counter), expected in ref.BLOCKS.items():
        end = (counter[1] << 32) + counter[0] + 1
        after = (end & ref.U32_MAX, end >> 32, *counter[2:])
        if end == 2**64:
            yield key, counter, 0, 4, expected, counter, 4
        else:
            yield key, counter, 0, 4, expected, after, 0
    for key, c, p, expected, after, q in ref.resumes():
        yield key, c, p, len(expected), expected, after, q
    for distance in (0, 1, 2):
        c = (ref.U32_MAX - distance, *ref.LAST[1:])
        for p in range(4 if distance else 5):
            for count in range(15):
                try:
                    words, after, q = ref.take_words(ref.HIGH_KEY, c, p, count)
                except OverflowError:
                    words, after, q = None, c, p
                yield ref.HIGH_KEY, c, p, count, words, after, q
    rng = random.Random(365)
    for i in range(256):
        key = (rng.getrandbits(32), rng.getrandbits(32) if i % 2 else 0)
        c = (rng.getrandbits(32), rng.getrandbits(32), rng.getrandbits(31), rng.getrandbits(31))
        p, count = i % 4, rng.randrange(1, 65)
        yield key, c, p, count, *ref.take_words(key, c, p, count)


def check(executable):
    requests = list(cases())
    data = ''.join(' '.join(map(str, (*k, *c, p, n))) + '\n' for k, c, p, n, *_ in requests)
    run = subprocess.run([executable], input=data, text=True, stdout=subprocess.PIPE,
                         timeout=900, check=True)
    records = run.stdout.splitlines()
    if len(records) != len(requests):
        raise AssertionError(f"received {len(records)} of {len(requests)} responses")
    refused = consumed = 0
    for line, (k, c, p, n, words, after, q) in zip(records, requests):
        block, result = line.split('|')
        ref.check_words(map(int, block.split()), ref.BLOCKS.get((k, c), ref.block(k, c)))
        ok, *row = map(int, result.split())
        if ok != int(words is not None) or tuple(row[:7]) != (*k, *after, q):
            raise AssertionError(f"request {(k, c, p, n)} returned {ok, row}, expected {words, after, q}")
        if words is None:
            refused += 1
            if row[7:] != [-1] * n:
                raise AssertionError("partial result on exhaustion")
        else:
            ref.check_words(row[7:], words)
            consumed += n
    print(f"PASS {len(records)} blocks, {consumed} words, {refused} atomic refusals")


if __name__ == '__main__':
    check(sys.argv[1])
