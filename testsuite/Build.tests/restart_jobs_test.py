#!/usr/bin/env python3
"""Exercise the shipped job templates and Sims driver without a scheduler (#373)."""
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[2] / "Scripts_and_Parameters_files"
PLAIN = "out_to_in.sh"
TEMPER = "out_to_in_temper.sh"


def run_job(folder, command):
    env = dict(PATH=f"{folder}:/usr/bin:/bin", SLURM_NTASKS="1", SLURM_CPUS_PER_TASK="1")
    return subprocess.run(command, cwd=folder, env=env, stdin=subprocess.DEVNULL,
                          capture_output=True, text=True, timeout=10)


def stand_in(path, body):
    path.write_text("#!/bin/sh\n" + body + "\n")
    path.chmod(0o755)


class RestartJobs(unittest.TestCase):
    def test_templates(self):
        templates = sorted(SCRIPTS.glob("Jobfile*.sh"))
        self.assertTrue(templates)
        # Script that must run, files present, its exit code, expected launch, other script in the folder.
        cases = [(PLAIN, None, 0, True), (PLAIN, "confout_0", 0, True),
                 (TEMPER, "Temp_0/confout_1.h5", 0, True),
                 (None, None, 0, True), (None, "confin_0", 0, True),
                 (None, "confout_0", 0, False), (None, "confout.manifest", 0, True),
                 (None, "Temp_0/confout_2.g1.h5", 0, True),
                 (None, "confout.manifest.import", 0, True),
                 (PLAIN, "confout.manifest.import", 0, True),
                 (None, "confout.manifest", 7, True, PLAIN, TEMPER),
                 (None, "dangling", 7, True, PLAIN),
                 (None, "confout_1.g5", 0, True), (None, "confout.log", 0, True),
                 (None, "confout_0.h5.tmp.123", 0, True),
                 (PLAIN, "confout_0", 7, False), (TEMPER, None, 8, False),
                 (TEMPER, "Temp_0/confout_0", 0, True, PLAIN),
                 (None, "confout_0.h5", 0, False), (PLAIN, "confout_0.h5", 0, True),
                 # The plain script moves nothing in Temp_*, whatever lies in the run root.
                 (None, "Temp_0/confout_0", 0, False, PLAIN),
                 (None, "confout_0 Temp_0/confout_0", 0, False, PLAIN)]
        for template in templates:
            # Omit site login profiles, stub modules and launchers, keep the job logic intact.
            job = "\n".join(line for line in template.read_text().splitlines()
                            if not line.startswith(". /etc/")) + "\n"
            job = """module() { :; }
srun() { echo launch >> trace; }
mpiexec() { echo launch >> trace; }
""" + job
            for shell in (["sh"], ["sh", "-e"], ["bash"], ["bash", "-e"]):
                for script, output, status, launch, *other in cases:
                    with self.subTest(job=template.name, shell=shell, script=script, output=output, rc=status), \
                            tempfile.TemporaryDirectory() as tmp:
                        root = Path(tmp)
                        (root / "job.sh").write_text(job)
                        if output == "dangling":
                            (root / "confout.manifest").symlink_to("missing")
                            (root / "confout_0").touch()
                        else:
                            for path in [root / name for name in (output or "").split()]:
                                path.parent.mkdir(exist_ok=True)
                                path.touch()
                        for name in [script, *other]:
                            if name: (root / name).write_text(f'echo {name} >> trace\nexit {status}\n')
                        result = run_job(root, shell + ["job.sh"])
                        self.assertEqual(result.returncode == 0, launch, result.stderr)
                        trace = root / "trace"
                        self.assertEqual(trace.read_text().splitlines() if trace.exists() else [],
                                         ([script] if script else []) + (["launch"] if launch else []))

    def test_shipped_sims(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            start = root / "Start"
            start.mkdir()
            (root / "Sims").write_text((SCRIPTS / "Sims").read_text())
            (start / "parameters").write_text("Lx_R UH_R J_Red_R Beta_R Dtau_R CPU_R\n")
            (start / "job.sh").write_text("DIR_R Name_R\n")
            stand_in(root / "sbatch", 'cat "$1" > ../submitted')
            result = run_job(root, ["bash", "-e", str(SCRIPTS / "Start_chain.c")])
            self.assertEqual(result.returncode, 0, result.stderr)
            name = "Lx8_Ly2_JRe-0.3_JRo0.3_JYe0.2_JGr-0.2_U1_B20_dtau0.1"
            self.assertEqual((root / "submitted").read_text(), f"{name} {name}\n")
            self.assertEqual((root / name / "parameters").read_text(), "8 1.0 -0.3 20.0 0.1 0.0\n")

    def test_sims(self):
        for shell in (["bash"], ["bash", "-e"]):
            with self.subTest(shell=shell), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                start = root / "Start"
                start.mkdir()
                (start / "parameters").write_text("Lx_R\n")
                (start / "job.sh").write_text("DIR_R Name_R\n")
                (start / PLAIN).write_text("echo first >> ../trace\n")
                stand_in(root / "sbatch", 'echo "submit ${PWD##*/}" >> ../trace\n[ ! -f reject ]')
                names = [f"Lx{i}_Ly2_JRe1_JRo1_JYe1_JGr1_U1_B1_dtau0.1" for i in range(6)]
                (root / "Sims").write_text("".join(f"Y {i} 2 1 1 1 1 1 1 0.1 2 3 4 5\n"
                                                  for i in range(6)) + "stop\n")
                for name in names[1:]:
                    (root / name).mkdir()
                    (root / name / "job.sh").write_text("DIR_R Name_R\n")
                (root / names[1] / PLAIN).write_text("exit 7\n")
                (root / names[2] / TEMPER).write_text("echo temper >> ../trace\n")
                (root / names[3] / "confout_0").touch()
                (root / names[4] / "reject").touch()
                result = run_job(root, shell + [str(SCRIPTS / "Start_chain.c")])
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual((root / "trace").read_text().splitlines(),
                                 ["first", "submit " + names[0], "temper", "submit " + names[2],
                                  "submit " + names[4], "submit " + names[5]])
                summary = result.stderr.splitlines()[-1]
                self.assertEqual(summary.split()[3:], [names[i] for i in (1, 3, 4)])

    def sims(self, text, prepare=lambda root: None):
        """Return code and trace of the driver for a Sims file whose entries have a prepared folder."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "Start").mkdir()
            (root / "Start/parameters").write_text("Lx_R\n")
            (root / "Start/job.sh").write_text("DIR_R Name_R\n")
            # A submit command that reads its input must not swallow the rest of Sims.
            stand_in(root / "sbatch", 'cat > /dev/null; echo "submit ${PWD##*/}" >> ../trace')
            (root / "Sims").write_text(text)
            prepare(root)
            result = run_job(root, ["bash", str(SCRIPTS / "Start_chain.c")])
            trace = root / "trace"
            return result.returncode, [line.split("_Ly")[0] for line in
                                       (trace.read_text().splitlines() if trace.exists() else [])]

    def test_end_of_sims(self):
        one, two = ("Y %d 2 1 1 1 1 1 1 0.1 2 3 4 5" % i for i in (1, 2))
        both, first = ["submit Lx1", "submit Lx2"], ["submit Lx1"]
        for text, submitted in ((f"{one}\n{two}\n", both), (f"{one}\n{two}", both),
                                (f"{one}\nstop\n{two}\n", first), (f"{one}\n\n{two}\n", first)):
            with self.subTest(text=text):
                self.assertEqual(self.sims(text), (0, submitted))

    def test_entry_scripts(self):
        entry = "Y 1 2 1 1 1 1 1 1 0.1 2 3 4 5\nstop\n"
        name = "Lx1_Ly2_JRe1_JRo1_JYe1_JGr1_U1_B1_dtau0.1"

        def folder(scripts, output=None):
            def prepare(root):
                (root / name / "Temp_0").mkdir(parents=True)
                (root / name / "job.sh").write_text("DIR_R Name_R\n")
                for script in scripts: (root / name / script).write_text(f"echo {script} >> ../trace\n")
                if output == "dangling":
                    (root / name / "confout.manifest").symlink_to("missing")
                    (root / name / "confout_0").touch()
                elif output:
                    (root / name / output).touch()
            return prepare

        def no_parameters(root):
            folder([PLAIN])(root)
            (root / "Start/parameters").unlink()

        self.assertEqual(self.sims(entry, folder([PLAIN, TEMPER])), (0, [TEMPER, "submit Lx1"]))
        self.assertEqual(self.sims(entry, folder([PLAIN], "Temp_0/confout_0")), (1, []))
        for name_of_output in ("confout.manifest", "confout.manifest.import", "Temp_0/confout_0.g2.h5", "confout_0.g2"):
            self.assertEqual(self.sims(entry, folder([], name_of_output)), (0, ["submit Lx1"]))
        self.assertEqual(self.sims(entry, folder([PLAIN, TEMPER], "confout.manifest")), (0, ["submit Lx1"]))
        self.assertEqual(self.sims(entry, folder([PLAIN], "confout.manifest.import")), (0, [PLAIN, "submit Lx1"]))
        self.assertEqual(self.sims(entry, folder([PLAIN], "dangling")), (0, ["submit Lx1"]))
        self.assertEqual(self.sims(entry, no_parameters), (1, []))

    def test_commands_in_texts(self):
        """The recovery commands of the user texts, run on a set of two walkers."""
        manifest = ("ALF-restart-manifest 1\n" "owner 0 0 7 . - 4 18C0328B5F8073C8 80 1 1 0\n"
                    "owner 1 0 7 Temp_1 h5 9 18C0328B5F8073C8 80 1 1 0\n" "end\n")
        for text in ("CHANGELOG.md", "Documentation/running.tex"):
            lines = (SCRIPTS.parent / text).read_text().splitlines()
            moves = [line for line in lines if line.startswith("mv confout")]
            check = re.findall(r"^awk '[^']*' confout\.manifest\.previous$", "\n".join(lines), re.M)
            self.assertIn("mv confout.manifest.previous confout.manifest", moves)
            self.assertIn("mv confout.manifest.import confout.manifest", moves)
            self.assertEqual(len(check), 1)
            self.assertIn("mv confout.manifest.start confout.manifest", "\n".join(lines))
            with self.subTest(text=text), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                for copy in ("previous", "start", "import"): (root / f"confout.manifest.{copy}").write_text(manifest)
                listed = subprocess.run(check[0], shell=True, cwd=root, capture_output=True, text=True, timeout=10)
                self.assertEqual(listed.stdout, "./confout_0.g7 - 4 80\nTemp_1/confout_0.g7 h5 9 80\n", listed.stderr)
                for move in moves:
                    (root / "confout.manifest").write_text("newer\n")
                    subprocess.run(move, shell=True, cwd=root, check=True, timeout=10)
                    self.assertEqual((root / "confout.manifest").read_text(), manifest)


if __name__ == "__main__":
    unittest.main()
