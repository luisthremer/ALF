"""B13 case manifest (inputs only), fixed before the first result (issue #375).

Expected values are not here; philox_cases.py takes them from philox_reference.py. text() must hash to SHA256.
"""
import hashlib
import itertools
import random

import philox_reference as ref

SHA256 = "c3397cd3a2cbfa745d6ed31ad1e9a75afb2f062d0f1c60f7c947463e48b9f70e"
U, I = ref.U32_MAX, ref.I32_MAX
WIDTHS = (1, 2, 4)
FAULTS = ("exhausted", "event-overflow", "pending-ticket", "open-window", "swapped-owners",
          "wrong-group", "demand-5", "demand-negative")


def cursors():
    return (("start", (0, 0), (0, 0)), ("carry", ref.HIGH_KEY, (U, 0)), ("last", ref.HIGH_KEY, (U, U)))


def cases():
    for k, c in ref.BLOCKS:
        yield "W1", *k, *c, 0, 2
    seen = []
    for k, c, *_ in ref.resumes():
        if c != ref.LAST and (k, c) not in seen:
            seen.append((k, c))
    for (k, c), p, n in itertools.product(seen, range(4), range(5)):
        yield "W2", *k, *c, p, n
    for p, n in itertools.product(range(5), range(5)):
        yield "W3", *ref.HIGH_KEY, *ref.LAST, p, n
    rng = random.Random(375)
    for i in range(256):
        k = (rng.getrandbits(32), rng.getrandbits(32) if i % 2 else 0)
        c = (rng.getrandbits(32), rng.getrandbits(32), rng.getrandbits(31), rng.getrandbits(31))
        yield "W4", *k, *c, i % 4, i % 5
    for k0, c0, p, n in ((0, 0, 4, 1), (0, 0, 5, 1), (0, 0, 0, 5), (0, 0, 0, -1), (U + 1, 0, 0, 1), (0, U + 1, 0, 1)):
        yield "W5", k0, 0, c0, 0, 0, 0, p, n
    for w in WIDTHS:
        for k, c in ref.BLOCKS:
            if k[1] == 0 and c[2] <= I and c[3] <= I:
                yield "S1", w, *k, *c, 0, 2
        for seed, group, owner, *_ in ref.MAPPINGS:
            for p, n in itertools.product(range(4), range(5)):
                yield "S2", w, seed, group, owner, p, n
        for step, demand in enumerate(itertools.product(range(5), repeat=4)):
            yield "S3", w, step, step % 2, *demand
        for owner, step in itertools.product(range(4), range(16)):
            yield "S4", w, owner, step, step % 2
        for tag, k, c in cursors():
            for p, spare in itertools.product(range(5 if tag == "last" else 4), (0, 1)):
                yield "H", w, tag, *k, *c, p, spare
        for fault in FAULTS:
            yield "R", w, fault


def text():
    out = "".join(" ".join(map(str, row)) + "\n" for row in cases())
    if hashlib.sha256(out.encode()).hexdigest() != SHA256:
        raise AssertionError("the case manifest changed after it was fixed")
    return out


if __name__ == "__main__":
    print(text(), end="")
