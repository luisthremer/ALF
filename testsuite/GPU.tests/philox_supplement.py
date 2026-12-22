"""B13 supplement (inputs only), declared after the harness review and before any device result (issue #375).

It adds the protocol sentence "no queued draw or prepared ticket crosses an export" and the refusal of a window
that does not belong to the cursor. The manifest of philox_manifest.py is unchanged. text() must hash to SHA256.
"""
import hashlib

SHA256 = "c7738a3b599deffdd3ef5cd03d8333e4c54699a2a43badf7f19294f8007bed79"
KINDS = ("queued-window", "prepared-ticket", "foreign-window")


def cases():
    for w in (1, 2, 4):
        for kind in KINDS:
            yield "Q", w, kind


def text():
    out = "".join(" ".join(map(str, row)) + "\n" for row in cases())
    if hashlib.sha256(out.encode()).hexdigest() != SHA256:
        raise AssertionError("the case supplement changed after it was fixed")
    return out


if __name__ == "__main__":
    print(text(), end="")
