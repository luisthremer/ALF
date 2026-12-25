#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Independent arithmetic and corruption controls for the walker state probe."""
import unittest

from a1_probe import check_owners, check_schedule, check_events, check_raw, pooled, read_events


class Controls(unittest.TestCase):
    def test_pooling(self):
        # Three positive samples, one negative, one idle walker. Values already
        # include the phase and sign. Never average the two walker means.
        contributions = [(3, 3, 9 + 6j), (1, -1, -1 + 2j), (0, 0, 0j)]
        self.assertEqual(pooled(contributions), (4, 2, 8 + 8j))
        self.assertEqual(pooled([(0, 0, 0j)]), (0, 0, 0j))
        check_raw((4, 2, 8 + 8j), pooled(contributions), "bin 1")
        for record, reason in [((4, -2, 8 + 8j), "sign"),
                               ((3, 2, 8 + 8j), "count"),
                               ((4, 2, 8 - 8j), "imaginary"),
                               ((4, 2, complex(float("nan"), 8)), "nonfinite")]:
            with self.assertRaisesRegex(ValueError, reason):
                check_raw((4, 2, 8 + 8j), record, "bin 1")
        with self.assertRaisesRegex(ValueError, "bin 2.*real"):
            check_raw((1, 1, 2 - 1j), (1, 1, 10 + 7j), "bin 2")

    def test_crossed_owners(self):
        # The group row is unchanged. Check each constituent separately.
        a, b = (1, 1, 2+3j), (1, 1, 2-3j)
        singles = {0: {(0, (0,), "Part"): a}, 1: {(0, (0,), "Part"): b}}
        good = {(0, 0, "Part"): a, (0, 1, "Part"): b}
        bad = {(0, 0, "Part"): b, (0, 1, "Part"): a}
        self.assertEqual(pooled(good.values()), pooled(bad.values()))
        check_owners(singles, good, "owners")
        with self.assertRaisesRegex(ValueError, "ID 0.*imaginary"):
            check_owners(singles, bad, "owners")
        with self.assertRaisesRegex(ValueError, "inventory"):
            check_owners(singles, {(0, 0, "Part"): a}, "owners")

    def test_identity(self):
        check_schedule((2, 3, 2, 1, 0), 2, (3, 2, 1, 0))
        for record, reason in [((2, 3, 1, 2, 0), "swapped"),
                               ((2, 3, 2, 1), "missing"),
                               ((2, 3, 2, 2, 0), "duplicate"),
                               ((1, 3, 2, 1, 0), "bin")]:
            with self.assertRaisesRegex(ValueError, reason):
                check_schedule(record, 2, (3, 2, 1, 0))

    def test_rejection(self):
        # The two histories end with the same decision. Losing a rejection
        # changes neither the number of accepts nor the final fields.
        rows = ["0 0 1 local 1 1 1 0 0.1 0.2 0 1 0", "0 0 2 local 1 2 1 0 1.0 0.8 1 1 0"]
        events = read_events(rows)
        check_events(events, events, "ID 0")
        with self.assertRaisesRegex(ValueError, "decision count"):
            check_events(events, events[1:], "ID 0")
        with self.assertRaisesRegex(ValueError, "decision"):
            check_events(events, read_events(["0 0 1 local 1 1 1 0 0.1 0.2 1 1 0", rows[1]]), "ID 0")
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            read_events(["0 0 1 local 1 1 NaN 0 0.1 0.2 0 1 0"])
        with self.assertRaisesRegex(ValueError, "empty"):
            read_events([])


if __name__ == "__main__":
    unittest.main()
