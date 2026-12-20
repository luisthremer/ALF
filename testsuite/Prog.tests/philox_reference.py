#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Offline reference for Philox stream version 1 (docs/ai/DESIGN.md, #363).

Import BLOCKS, MAPPINGS, resumes(), UNIFORMS and GAUSSIANS for implementation
tests. Inputs and outputs are in array order, unsigned 32-bit words. Seed
inputs are signed. Only a newly computed Gaussian has an error allowance.
Run this file to check the oracle and its controls without linking ALF.

All 22 block outputs were computed externally with philox4x32_R(10,C,K)
from include/Random123/philox.h, D. E. Shaw Research, Random123 v1.14.0
https://github.com/DEShawResearch/random123/tree/726a093cd9a73f3ec3c8d7a70ff10ed8efec8d13
The first three also match tests/kat_vectors (zero, all ones, digits of
pi). The seven-round zero block is a negative control from the same run.
The upstream BSD-3-Clause LICENSE permits reuse subject to its notice and
non-endorsement conditions. We include numeric results only, with no
upstream source or binaries.
"""
import math
import unittest
from decimal import Decimal, localcontext
from fractions import Fraction
from typing import NamedTuple


# K0 K1    C0 C1 C2 C3    X0 X1 X2 X3, hexadecimal, independent of byte order
_RAW = """
00000000 00000000   00000000 00000000 00000000 00000000   6627e8d5 e169c58d bc57ac4c 9b00dbd8
ffffffff ffffffff   ffffffff ffffffff ffffffff ffffffff   408f276d 41c83b0e a20bc7c6 6d5451fd
a4093822 299f31d0   243f6a88 85a308d3 13198a2e 03707344   d16cfe09 94fdcceb 5001e420 24126ea1
00000000 00000000   00000001 00000000 00000000 00000000   f8e4cca4 5cb200db b1a574eb 097eff67
00000000 00000000   00000002 00000000 00000000 00000000   04faa329 51c732a6 241513ad 459135e4
00000000 00000000   00000000 00000000 00000001 00000000   844515e1 f08d6eaa 0f19c053 83f875f0
00000000 00000000   00000000 00000000 00000000 00000001   2dce73e5 1348e23f fcf8e0ec a287aadb
00000000 00000000   00000000 00000000 00000001 00000001   dedd2dc1 8f19a45a f0b90613 71220426
ffffffff 00000000   00000000 00000000 7fffffff 00000000   8d3f28bc 2fc4fccb 16c85fd8 3b173fd9
7fffffff 00000000   00000000 00000000 00000000 7fffffff   e5918869 6a2931a8 61432456 37006c4d
80000000 00000000   00000000 00000000 7fffffff 7fffffff   fe8a94fb 156c9f17 fa2c8295 256fc0bc
00abc123 00000000   00000000 00000000 76543210 12345678   39f7613d 3a0f5191 06effba7 7ddd2757
80000000 00000000   7fffffff 00000000 7fffffff 7fffffff   4ecd4816 adce1fa8 4128179b c16ee756
80000000 00000000   80000000 00000000 7fffffff 7fffffff   acabb403 1cc22a10 30708a2f de3e913e
80000000 00000000   ffffffff 00000000 7fffffff 7fffffff   9cca9bef 009151d9 7e150f25 89672387
80000000 00000000   00000000 00000001 7fffffff 7fffffff   32dc383a b47ff863 429f41f6 f7e6f3f5
80000000 00000000   ffffffff 7fffffff 7fffffff 7fffffff   73a97336 1adc4cfd f0001e51 71be3f5d
80000000 00000000   00000000 80000000 7fffffff 7fffffff   e74139a5 a5079107 9bd28ca8 7d117ea1
80000000 00000000   ffffffff fffffffe 7fffffff 7fffffff   43ed65d3 6e1de206 aec1713c 7eb00448
80000000 00000000   00000000 ffffffff 7fffffff 7fffffff   580809ae 4c4a63a6 f7b33f08 f208deea
80000000 00000000   fffffffe ffffffff 7fffffff 7fffffff   e229f5cb ab916ab7 781eaa92 05ce65a9
80000000 00000000   ffffffff ffffffff 7fffffff 7fffffff   79c0ded1 0f1e1b0a 096906aa b8102c03
"""
BLOCKS = {}
for row in _RAW.strip().splitlines():
    words = tuple(int(w, 16) for w in row.split())
    BLOCKS[words[:2], words[2:6]] = words[6:]

U32_MAX = 0xffffffff
I32_MAX = 0x7fffffff
ZERO_KEY = (0, 0)
START = (0, 0, 0, 0)
HIGH_KEY = (0x80000000, 0)
LAST = (U32_MAX, U32_MAX, I32_MAX, I32_MAX)

# Eight (seed, parameter group, logical ID, key, initial counter) cases.
# Negative seeds gain 2^32. The two owner components occupy C3 and C2.
MAPPINGS = (
    (0, 0, 0, ZERO_KEY, START),
    (0, 0, 1, ZERO_KEY, (0, 0, 1, 0)),
    (0, 1, 0, ZERO_KEY, (0, 0, 0, 1)),
    (0, 1, 1, ZERO_KEY, (0, 0, 1, 1)),
    (-1, 0, I32_MAX, (U32_MAX, 0), (0, 0, I32_MAX, 0)),
    (I32_MAX, I32_MAX, 0, (I32_MAX, 0), (0, 0, 0, I32_MAX)),
    (-2147483648, I32_MAX, I32_MAX, HIGH_KEY, (0, 0, I32_MAX, I32_MAX)),
    (0xabc123, 0x12345678, 0x76543210, (0xabc123, 0), (0, 0, 0x76543210, 0x12345678)),
)


def resumes():
    """Yield (key, counter, p, expected words, next counter, next p).

    Slice external answers at p=0..3. For each of six adjacent pairs
    stop on the boundary and one word beyond it, then test four suffixes
    of the final block. Only at exhaustion is the next position four.
    """
    for key, before, after in (
        (ZERO_KEY, START, (1, 0, 0, 0)),
        (HIGH_KEY, (I32_MAX, 0, I32_MAX, I32_MAX), (I32_MAX + 1, 0, I32_MAX, I32_MAX)),
        (HIGH_KEY, (U32_MAX, 0, I32_MAX, I32_MAX), (0, 1, I32_MAX, I32_MAX)),
        (HIGH_KEY, (U32_MAX, I32_MAX, I32_MAX, I32_MAX), (0, I32_MAX + 1, I32_MAX, I32_MAX)),
        (HIGH_KEY, (U32_MAX, U32_MAX - 1, I32_MAX, I32_MAX), (0, U32_MAX, I32_MAX, I32_MAX)),
        (HIGH_KEY, (U32_MAX - 1, U32_MAX, I32_MAX, I32_MAX), LAST),
    ):
        for p in range(4):
            suffix = BLOCKS[key, before][p:]
            yield key, before, p, suffix, after, 0
            yield key, before, p, suffix + BLOCKS[key, after][:1], after, 1
    for p in range(4):
        yield HIGH_KEY, LAST, p, BLOCKS[HIGH_KEY, LAST][p:], LAST, 4


# Nine (a, b, uniform, n, index) fixtures. Take the first 13 hex digits
# of a||b and append a midpoint bit, then place the point 53 bits left.
# Round n times this exact fraction to binary64 before taking its floor.
# In row seven, 3 times the value just below 2/3 rounds to 2 exactly.
UNIFORMS = (
    (0, 0, 2.0**-53, I32_MAX, 1),
    (U32_MAX, U32_MAX, 1 - 2.0**-53, I32_MAX, I32_MAX),
    (0, 0xfff, 2.0**-53, 1, 1),
    (0, 0x1000, 3 * 2.0**-53, 1, 1),
    (I32_MAX, U32_MAX, float.fromhex("0x1.ffffffffffffep-2"), 2, 1),
    (I32_MAX + 1, 0, float.fromhex("0x1.0000000000001p-1"), 2, 2),
    (0xaaaaaaaa, 0xaaaaa000, float.fromhex("0x1.5555555555555p-1"), 3, 3),
    (0x12345678, 0x9abcdef0, float.fromhex("0x1.23456789abcd8p-4"), 1234, 88),
    (0x6627e8d5, 0xe169c58d, float.fromhex("0x1.989fa35785a72p-2"), 17, 7),
)

# Four consecutive uniforms of the zero stream, derived as above.
PROPOSAL, DECISION, ANGLE, AFTER = map(float.fromhex, (
    "0x1.989fa35785a72p-2", "0x1.78af58993601bp-1",
    "0x1.f1c99948b9641p-1", "0x1.634ae9d612fdfp-1",
))

# Six (u, v, cosine result, sine result) tuples evaluated with MPFR
# 4.2.2 at 384 bits, round-to-nearest. Import the binary64 inputs and
# constant exactly before log, sqrt, multiplication, sin and cos.
LO, HI = 2.0**-53, 1 - 2.0**-53
GAUSSIANS = (
    (LO, LO, Decimal("8.571674348652904977451222226772723301"),
             Decimal("5.979374587171024934590879675459326987e-15")),
    (HI, HI, Decimal("1.490116119384765666359030627650724387e-8"),
             Decimal("-1.404439001427884421211711812674725213e-23")),
    (LO, HI, Decimal("8.571674348652904977451222226771001668"),
             Decimal("-8.078829298053275633012475925488596658e-15")),
    (PROPOSAL, DECISION, Decimal("-0.1215179759530820561824839459284332734"),
                         Decimal("-1.350032659857654981779153925922503235")),
    (DECISION, ANGLE, Decimal("0.7715871366159020202624901209231539023"),
                      Decimal("-0.1359567592591801118840762359109756131")),
    (float.fromhex("0x1.e7037b443c786p-2"), float.fromhex("0x1.2d20d55702050p-5"),
     Decimal("1.186790417162717145442642937916898283"),
     Decimal("0.2790842540036664871307572768996801674")),
)


def check_words(actual, expected):
    """Match every unsigned integer, including bits discarded by uniform()."""
    actual = tuple(actual)
    if actual != tuple(expected) or any(type(w) is not int or not 0 <= w <= U32_MAX for w in actual):
        raise AssertionError(f"raw words {actual} differ from {expected}")


def check_bits(actual, expected):
    """Compare binary64 uniforms and previously saved spares exactly."""
    if not math.isfinite(actual) or actual.hex() != expected.hex():
        raise AssertionError(f"{actual.hex()} differs from {expected.hex()}")


def check_gaussian(actual, expected):
    """Compare a new binary64 result to a high-precision Decimal reference."""
    if not math.isfinite(actual) or abs(Fraction(actual) - Fraction(expected)) > Fraction(1, 2**44):
        raise AssertionError(f"Gaussian {actual} outside 2^-44 of {expected}")


def block(key, counter):
    """Compute one raw block using exact, unbounded integer products."""
    a, b, c, d = counter
    for r in range(10):
        u, v = divmod(0xd2511f53 * a, 1 << 32)
        x, y = divmod(0xcd9e8d57 * c, 1 << 32)
        # Index the schedule directly from the original key at every round.
        k0 = (key[0] + r * 0x9e3779b9) & U32_MAX
        k1 = (key[1] + r * 0xbb67ae85) & U32_MAX
        a, b, c, d = x ^ b ^ k0, y, u ^ d ^ k1, v
    return a, b, c, d


def fresh(seed, group, logical_id):
    """Return (key, counter) for the owner's seed value and persistent ID."""
    if not (-2**31 <= seed <= I32_MAX and 0 <= group <= I32_MAX and 0 <= logical_id <= I32_MAX):
        raise ValueError("invalid seed or owner")
    return (seed % 2**32, 0), (0, 0, logical_id, group)


def take_words(key, counter, p, count):
    """Return (words, next counter, next p), or raise before crossing 2^66."""
    index = (counter[1] << 32) + counter[0]
    if count < 0 or not (0 <= p < 4 or (p == 4 and index == 2**64 - 1)):
        raise ValueError("invalid request or cursor")
    end = 4 * index + p + count
    if end > 2**66:
        raise OverflowError("stream exhausted")

    def address(i):
        return (i & U32_MAX, i >> 32, counter[2], counter[3])

    raw = tuple(w for i in range(index, (end + 3) // 4) for w in block(key, address(i)))
    next_index = min(end // 4, 2**64 - 1)
    return raw[p:p+count], address(next_index), end - 4 * next_index


def uniform(a, b):
    """Return the exact midpoint of a 52-bit bin."""
    return (((a << 32 | b) >> 12) + 0.5) / 2**52


def choice(u, n):
    """Use a binary64 product for a one-based index."""
    if not 1 <= n <= I32_MAX:
        raise ValueError("invalid number of choices")
    return 1 + min(n - 1, math.floor(n * u))


def gaussian_pair(u, v):
    """Return two Decimal variates, before rounding to binary64."""
    with localcontext() as ctx:
        ctx.prec = 80
        radius = (-2 * Decimal.from_float(u).ln()).sqrt()
        angle = Decimal.from_float(6.283185307179586) * Decimal.from_float(v)
        # Sum real and imaginary parts of exp(i*angle). For |angle| < 7
        # the Taylor remainder after 120 terms is at most 7^120 / 120! < 1e-96.
        cosine, sine, term = Decimal(1), Decimal(0), Decimal(1)
        for i in range(1, 120):
            term *= angle / i
            sign = 1 if i % 4 < 2 else -1
            if i % 2:
                sine += sign * term
            else:
                cosine += sign * term
        return radius * cosine, radius * sine


class State(NamedTuple):
    """Immutable test snapshot. Position counts consumed scalar uniforms."""
    key: tuple
    counter: tuple
    p: int = 0
    position: int = 0
    has_spare: bool = False
    spare: float = 0.0


def draw(state, request):
    """Return (binary64 value, new State) for a uniform or Gaussian request."""
    if request not in ("uniform", "gaussian"):
        raise ValueError(request)
    if request == "gaussian" and state.has_spare:
        return state.spare, state._replace(has_spare=False, spare=0.0)
    count = 2 if request == "uniform" else 4
    raw, c, p = take_words(state.key, state.counter, state.p, count)
    after = state._replace(counter=c, p=p, position=state.position + count // 2)
    u = uniform(*raw[:2])
    if request == "uniform":
        return u, after
    x, y = gaussian_pair(u, uniform(*raw[2:]))
    return float(x), after._replace(has_spare=True, spare=float(y))


class ReferenceTests(unittest.TestCase):
    def test_blocks(self):
        self.assertEqual(len(BLOCKS), 22)
        for (key, counter), expected in BLOCKS.items():
            with self.subTest(key=key, counter=counter):
                check_words(block(key, counter), expected)

    def test_mapping(self):
        self.assertEqual(len(MAPPINGS), 8)
        for seed, group, owner, key, counter in MAPPINGS:
            self.assertEqual(fresh(seed, group, owner), (key, counter))
            check_words(block(key, counter), BLOCKS[key, counter])
        for bad in ((-I32_MAX - 2, 0, 0), (I32_MAX + 1, 0, 0), (0, -1, 0),
                    (0, I32_MAX + 1, 0), (0, 0, -1), (0, 0, I32_MAX + 1)):
            with self.assertRaises(ValueError):
                fresh(*bad)

    def test_resume(self):
        self.assertEqual(len(list(resumes())), 52)
        for key, counter, p, expected, after, q in resumes():
            with self.subTest(counter=counter, p=p, count=len(expected)):
                raw, c, i = take_words(key, counter, p, len(expected))
                check_words(raw, expected)
                self.assertEqual((c, i), (after, q))
        for p in range(5):
            with self.assertRaises(OverflowError):
                take_words(HIGH_KEY, LAST, p, 5 - p)
        for p in (-1, 4, 5):
            with self.assertRaises(ValueError):
                take_words(ZERO_KEY, START, p, 1)

    def test_conversion(self):
        self.assertEqual((len(UNIFORMS), len(GAUSSIANS)), (9, 6))
        for a, b, expected, n, index in UNIFORMS:
            check_bits(uniform(a, b), expected)
            self.assertEqual(choice(expected, n), index)
        for n in (0, I32_MAX + 1):
            with self.assertRaises(ValueError):
                choice(LO, n)
        for u, v, x, y in GAUSSIANS:
            cosine, sine = gaussian_pair(u, v)
            for value, expected in ((cosine, x), (sine, y)):
                self.assertLess(abs(value - expected), abs(expected) * Decimal("1e-33"))
                check_gaussian(float(value), expected)

    def test_conditional_and_spare(self):
        # Both outcomes of the proposal gate in DESIGN.md. A reached
        # decision consumes one uniform even when the proposal is rejected.
        proposal, gate = draw(State(ZERO_KEY, START), "uniform")
        check_bits(proposal, PROPOSAL)
        self.assertEqual(gate, State(ZERO_KEY, START, 2, 1))
        decision, rejected = draw(gate, "uniform")
        check_bits(decision, DECISION)
        self.assertEqual(rejected, State(ZERO_KEY, (1, 0, 0, 0), 0, 2))

        # Skip acceptance, resume at word 2, then export across a block.
        first, saved = draw(gate, "gaussian")
        x, y = GAUSSIANS[4][2:]
        check_gaussian(first, x)
        check_gaussian(saved.spare, y)
        self.assertEqual(saved, State(ZERO_KEY, (1, 0, 0, 0), 2, 3, True, float(y)))
        value, resumed = draw(State(*saved), "uniform")
        check_bits(value, AFTER)
        check_bits(resumed.spare, saved.spare)
        second, done = draw(resumed, "gaussian")
        check_bits(second, saved.spare)
        self.assertEqual(done, State(ZERO_KEY, (2, 0, 0, 0), 0, 4))
        check_bits(done.spare, 0.0)

    def test_exhaustion(self):
        for request, needed in (("uniform", 2), ("gaussian", 4)):
            for p in range(5 - needed, 5):
                with self.assertRaises(OverflowError):
                    draw(State(HIGH_KEY, LAST, p), request)
        final_u, exhausted = draw(State(HIGH_KEY, LAST, 2), "uniform")
        check_bits(final_u, GAUSSIANS[-1][1])
        self.assertEqual(exhausted, State(HIGH_KEY, LAST, 4, 1))
        first, empty = draw(State(HIGH_KEY, LAST), "gaussian")
        check_gaussian(first, GAUSSIANS[-1][2])
        check_gaussian(empty.spare, GAUSSIANS[-1][3])
        second, done = draw(empty, "gaussian")
        check_bits(second, empty.spare)
        self.assertEqual(done, State(HIGH_KEY, LAST, 4, 2))

    def test_controls(self):
        zero = BLOCKS[ZERO_KEY, START]
        # All are plausible word sequences of the right length. The
        # single-bit change is invisible to the midpoint conversion.
        for fault, wrong, expected in (
            ("lane swap", (zero[1], zero[0], *zero[2:]), zero),
            ("seven rounds", (0x5f6fb709, 0x0d893f64, 0x4f121f81, 0x4f730a48), zero),
            ("one bit", (zero[0], zero[1] ^ 1, *zero[2:]), zero),
            ("lost carry", BLOCKS[HIGH_KEY, (0, 0, I32_MAX, I32_MAX)],
             BLOCKS[HIGH_KEY, (0, 1, I32_MAX, I32_MAX)]),
            ("duplicate stream", zero, BLOCKS[ZERO_KEY, (0, 0, 1, 0)]),
            ("late resume", zero[2:], zero[1:3]),
        ):
            with self.subTest(fault=fault), self.assertRaises(AssertionError):
                check_words(wrong, expected)
        # Equality at the exact tolerance must pass, the adjacent
        # binary64 above it must fail. Neither rule applies to a saved spare.
        check_gaussian(2.0**-44, Decimal(0))
        for wrong in (math.inf, math.nan, float.fromhex("0x1.0000000000001p-44")):
            with self.assertRaises(AssertionError):
                check_gaussian(wrong, Decimal(0))
        # A one-bit change to the saved sine is far below 2^-44.
        changed_spare = float.fromhex("-0x1.16707f5581affp-3")
        for wrong, expected in ((0.0, LO), (1.0, HI), (-0.0, 0.0), (ANGLE, DECISION),
                                (changed_spare, float(GAUSSIANS[4][3]))):
            with self.assertRaises(AssertionError):
                check_bits(wrong, expected)


if __name__ == "__main__":
    unittest.main()
