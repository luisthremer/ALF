# rf-amd: cases_rf_intel.py (global tau moves, Propose_S0, projector, negative control) on GPU=amd; the global tau cases that
# abort on the MI210 (KNOWN_ISSUES R6) now expect the refusal.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cases_rf_intel as base
CASES = []
for (label, edits, expect, env, note) in base.CASES:
    if "gtau" in label and not label.startswith("fault"):
        expect = "refused:global tau moves"
    if label == "fault-gtau":
        expect, note = "refused:global tau moves", "negative control cannot act while the feature is refused"
    CASES.append((label, edits, expect, env, note))
