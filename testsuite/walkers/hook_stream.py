#!/usr/bin/env python3
"""#373: a model that draws in Hamiltonian_set_nsigma gets the fresh run's numbers on a continuation.
usage: hook_stream.py <driver> <ALF.out> <workdir> [<mpiexec> [flags]]   (ALF.out writes the records to continue from;
with an MPI launcher both run on two ranks)"""
import os, shutil, subprocess as sp, sys, tempfile
from pathlib import Path

driver, alf, work = (Path(a).resolve() for a in sys.argv[1:4])
work.mkdir(parents=True, exist_ok=True)
top = Path(tempfile.mkdtemp(dir=work))
launch = sys.argv[4:] + ['-n', '2'] if sys.argv[4:] else []
ranks = 2 if launch else 1
env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
NOTE = 'drew in Hamiltonian_set_nsigma'

def params(walkers):
    return f"""&VAR_ham_name
ham_name = 'Hubbard'
/
&VAR_lattice
Lattice_type = 'N_leg_ladder', Model = 'Hubbard', L1 = 4, L2 = 1
/
&VAR_Model_Generic
Checkerboard = .false., Symm = .true., Dtau = 0.1, Beta = 1.0
/
&VAR_Hubbard
ham_T = 1.0, ham_U = 4.0, Mz = .true., Continuous = .false.
/
&VAR_QMC
N_walkers = {walkers}, Nwrap = 5, NSweep = 2, NBin = 1, Ltau = 0
/
"""

def run(cmd, d):
    p = sp.run(launch + [str(x) for x in cmd], cwd=d, env=env, capture_output=True, text=True, errors='replace', timeout=60)
    assert p.returncode == 0, (cmd, p.returncode, (p.stdout + p.stderr)[-1500:])
    (Path(d) / 'RUNNING').unlink(missing_ok=True)      # the driver stops after the setup
    out = (p.stdout + p.stderr).splitlines()
    pick = lambda tag: sorted(l for l in out if l.startswith(tag))      # ranks print in any order
    return pick('HOOK '), pick('AFTER '), sum(NOTE in l for l in out)

bad = []
for walkers in (1, 2):
    d = top / f'fresh{walkers}'; d.mkdir()
    (d / 'parameters').write_text(params(walkers))
    (d / 'seeds').write_text('8752143\n6469788\n7345512\n5521091\n')
    fresh = run([driver, 3], d)
    if len(fresh[0]) != 3 * walkers * ranks: bad.append(f'walkers={walkers}: fresh run has {len(fresh[0])} hook draws')
    run([alf], d)
    for i in range(walkers * ranks):
        (d / f'confout_{i}').rename(d / f'confin_{i}')
    drawn = run([driver, 3], d)
    quiet = run([driver, 0], d)
    if drawn[0] != fresh[0]: bad.append(f'walkers={walkers}: continuation draws {drawn[0][:3]}, fresh run {fresh[0][:3]}')
    if drawn[1] != quiet[1]: bad.append(f'walkers={walkers}: draws in the hook changed the restored stream')
    if drawn[2] or quiet[2]: bad.append(f'walkers={walkers}: note printed although seeds is there')
    for label, content in (('missing', None), ('junk', 'junk\n')):
        if content is None: (d / 'seeds').unlink()
        else: (d / 'seeds').write_text(content)
        one, two, silent = run([driver, 3], d), run([driver, 3], d), run([driver, 0], d)
        if one[0] != two[0] or set(one[0]) & set(fresh[0]): bad.append(f'walkers={walkers} {label}: fallback draws not fixed')
        if one[1] != quiet[1]: bad.append(f'walkers={walkers} {label}: restored stream differs')
        if one[2] != walkers * ranks or silent[2]: bad.append(f'walkers={walkers} {label}: note printed {one[2]} and {silent[2]} times')
# With rng = "philox" a Hamiltonian that does not describe itself is refused: its runs write restart sets.
d = top / 'philox'; d.mkdir()
(d / 'parameters').write_text(params(1).replace('Ltau = 0', "Ltau = 0, Accel_file = 'acceleration'"))
(d / 'acceleration').write_text('&ACCEL\nrng = "philox"\n/\n')
(d / 'seeds').write_text('8752143\n6469788\n7345512\n5521091\n')
# Ask the hook to draw. Rejection must come from preflight, before any call to the hook.
p = sp.run(launch + [str(driver), '3'], cwd=d, env=env, capture_output=True, text=True, errors='replace', timeout=60)
out = p.stdout + p.stderr
if p.returncode == 0 or 'Philox needs a Hamiltonian that describes itself' not in out:
    bad.append(f'undescribed Hamiltonian with Philox: rc={p.returncode}: {out[-400:]}')
if any(line.startswith(('HOOK ', 'AFTER ')) for line in out.splitlines()) or list(d.glob('confout*')):
    bad.append('undescribed Hamiltonian with Philox: drew or published before refusal')
for line in bad: print('FAIL', line)
if not bad:
    print('PASS: model hook stream')
    shutil.rmtree(top)
sys.exit(1 if bad else 0)
