#!/usr/bin/env python3
"""Tests of check_ai_docs.py (luisthremer/ALF#318): the real repository passes, and each planted violation is reported.

The scratch tree is a copy of the repository in which only the Markdown files have their text (the other files are
empty: the check needs them to exist, not their content).
"""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import check_ai_docs as chk  # noqa: E402


def write(root, path, text="x\n"):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w", encoding="utf-8") as f:
        f.write(text)


class AiDocs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        for f in chk.all_files(ROOT):
            if f.startswith(chk.SKIP_TREES):
                continue
            src, dst = os.path.join(ROOT, f), os.path.join(self.root, f)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            if os.path.islink(src):
                os.symlink(os.readlink(src), dst)
            elif f.lower().endswith(".md"):
                shutil.copyfile(src, dst)
            else:
                open(dst, "w").close()

    def tearDown(self):
        self.tmp.cleanup()

    def found(self, needle):
        bad = chk.violations(self.root)
        self.assertTrue(any(needle in b for b in bad), "not reported: %s; got %s" % (needle, bad[:5]))

    def test_real_repository_and_its_copy_pass(self):
        self.assertEqual(chk.violations(ROOT), [])
        self.assertEqual(chk.violations(self.root), [])

    def test_new_markdown_files_are_reported(self):
        for f in ("STATUS.md", "docs/ai/PLAN.md", "docs/NEW_RULES.md", "Prog/NOTES.md", "ai/README.md"):
            write(self.root, f)
            self.found(f + ":")
            os.remove(os.path.join(self.root, f))

    def test_record_trees_and_folder_readmes_are_allowed(self):
        write(self.root, "docs/archive/2027-report.md")
        write(self.root, "Prog/new_folder/README.md")
        self.assertEqual(chk.violations(self.root), [])

    def test_missing_listed_file(self):
        os.remove(os.path.join(self.root, "docs/ai/WHERE.md"))
        self.found("docs/ai/WHERE.md: on the list DOCS but missing")

    def test_dead_link_and_dead_path(self):
        with open(os.path.join(self.root, "AGENTS.md"), encoding="utf-8") as f:
            text = f.read()
        head = text[:text.index(chk.REVIEW_HEADING)]
        write(self.root, "AGENTS.md", head + "[x](docs/ai/GONE.md)\n\n" + text[len(head):])
        self.found("link to docs/ai/GONE.md does not resolve")
        write(self.root, "AGENTS.md", head + "`Prog/gone_mod.F90`\n\n" + text[len(head):])
        self.found("path `Prog/gone_mod.F90` does not exist")

    def test_size_and_shape_of_agents_md(self):
        with open(os.path.join(self.root, "AGENTS.md"), encoding="utf-8") as f:
            text = f.read()
        cut = text.index(chk.REVIEW_HEADING)
        write(self.root, "AGENTS.md", text[:cut] + "word " * 400 + "\n\n" + text[cut:])
        self.found("limit %d" % chk.MAX_AGENTS_BYTES)
        write(self.root, "AGENTS.md", text + "\n## One more section\n\ntext\n")
        self.found("must be the last section")
        write(self.root, "AGENTS.md", text.replace("**Integration branch:**", "Integration branch:"))
        self.found("exactly one is needed")

    def test_skill_link_without_skill_file(self):
        os.makedirs(os.path.join(self.root, chk.SKILL_LINKS, "empty-skill"))
        self.found("empty-skill: no SKILL.md behind it")

    def test_file_name_that_git_quotes(self):
        if subprocess.run(["git", "-C", self.root, "init", "-q"], capture_output=True).returncode != 0:
            self.skipTest("no git")
        write(self.root, "docs/Pr\u00fcfung.md")
        write(self.root, "docs/two words.md")
        self.found("docs/Pr\u00fcfung.md:")
        self.found("docs/two words.md:")


if __name__ == "__main__":
    unittest.main()
