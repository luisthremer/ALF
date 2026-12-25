#!/usr/bin/env python3
"""#373: after proc_run.end no process of the run is alive, also one in a process group of its own (as the
ranks of Open MPI are) and one whose launcher has already ended."""
import io, os, subprocess as sp, sys, tempfile
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import Mock, patch
sys.path.insert(0, str(Path(__file__).resolve().parent))
import proc_run

RANK = 'import time; time.sleep(120)'
# A launcher whose "rank" has its own process group; it prints the pid of the rank, then waits or leaves.
LAUNCHER = f"""import subprocess, sys, time
p = subprocess.Popen([sys.executable, '-c', {RANK!r}], preexec_fn=__import__('os').setpgrp,
                     stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print(p.pid, flush=True)
if sys.argv[1] == 'wait': time.sleep(120)
"""

def alive(pid):
    state = sp.run(['ps', '-o', 'stat=', '-p', str(pid)], capture_output=True, text=True).stdout.strip()
    return state != '' and not state.startswith('Z')

def check(mode):
    p = proc_run.start([sys.executable, '-c', LAUNCHER, mode], stdout=sp.PIPE)
    rank = int(p.stdout.readline())
    if mode == 'leave': p.wait(timeout=30)
    try:
        proc_run.end(p)
        return [f'{mode}: rank {rank} is alive'] if alive(rank) else []
    finally:
        if alive(rank): os.kill(rank, 9)
        p.stdout.close()

def dropped_output():
    """Model a launcher losing both channels on abort, then a genuinely silent stop."""
    launcher = ['sh', '-c', 'exec "$@" >/dev/null 2>&1', 'launcher']
    with tempfile.TemporaryDirectory() as root:
        d = Path(root) / 'run folder'
        d.mkdir()
        for message in ('echo "$1" >&2', ':'):
            command = ['sh', '-c', message + '; exit 5', 'rank', 'expected stop']
            rc, out = proc_run.run(command, d, 30, launcher=launcher)
            if rc != 5 or ('expected stop' in out) != (message != ':') or list(d.iterdir()):
                return [f'dropped output: {message}, rc={rc}, output={out!r}']
    return []

def exiting_rank():
    """An exiting, reparented rank may lose /proc/PID/environ before becoming a zombie."""
    launcher = Mock(pid=11, returncode=None, mark='test')
    live = '12 1 12 D'
    tables = [live, live, live, '12 1 12 Z']
    with patch.object(proc_run, 'carriers', side_effect=[{12}, {12}, set(), set()]), \
         patch.object(proc_run, 'send') as signals, \
         patch.object(sp, 'run', side_effect=[Mock(stdout=row) for row in tables]) as ps:
        proc_run.end(launcher)
        if ps.call_count != len(tables): return ['returned before an exiting rank stopped']
        if any(12 in call.args[0] for call in signals.call_args_list[2:]):
            return ['signalled a PID after losing its mark']
    return []

# A launcher without MPI: it runs the command once for each rank number in its first argument.
RANK_VARIABLES = ('OMPI_COMM_WORLD_RANK', 'PMI_RANK', 'PMIX_RANK')

def fake_launcher(ranks, variable='PMI_RANK'):
    return ['sh', '-c', f'unset {" ".join(RANK_VARIABLES)}; for r in {ranks}; do {variable}=$r "$@"; c=$?; done;'
            ' echo from-the-launcher; exit $c', 'launcher']

def rank_command(body):
    return ['sh', '-c', body, 'rank']

def per_rank_output():
    ranks = []
    with tempfile.TemporaryDirectory() as root:
        rc, out = proc_run.run(rank_command('echo out$PMI_RANK; echo err$PMI_RANK >&2; exit 5'), root, 30,
                               launcher=fake_launcher('0 1'), ranks=ranks)
    want = [('0', 'out0\nerr0\n'), ('1', 'out1\nerr1\n')]
    ok = rc == 5 and ranks == want and 'from-the-launcher' in out and 'out1' in out
    return [] if ok else [f'ranks=: rc={rc}, ranks={ranks}, output={out!r}']

def abort_contract():
    """expect_abort and the command line: (name, ranks started, rank body, exit status, expected line)."""
    stop = '[ $PMI_RANK = 0 ] && echo why it stopped; exit 5'     # rank 1 leaves an empty file
    cases = [('pass', '0 1', stop, 0, 'PASS: expected abort'),
             ('no diagnostic', '0 1', 'echo other; exit 5', 1, 'no rank printed "why .* stopped"'),
             ('exit status 0', '0 1', 'echo why it stopped', 1, 'did not stop with an error'),
             ('success marker', '0 1', 'echo why it stopped; [ $PMI_RANK = 1 ] && echo WENT ON; exit 5', 1,
              'a rank printed "WENT ON"'),
             ('rank 0 missing', '1', 'echo why it stopped; exit 5', 1, 'no file from rank 0'),
             ('rank 1 missing', '0', stop, 1, 'no file from rank 1'),
             ('rank twice', '0 1 1', stop, 1, 'rank files of ranks 0, 1, 1, expected 2'),
             ('all empty', '0 1', 'exit 5', 1, 'no rank wrote any output')]
    bad = []
    with tempfile.TemporaryDirectory() as root:
        d = Path(root) / 'run folder'
        d.mkdir()
        for name, ranks, body, status, line in cases:
            p = sp.run([sys.executable, proc_run.__file__, 'why .* stopped', 'WENT ON', '2', *fake_launcher(ranks), '--',
                        *rank_command(body)], cwd=d, capture_output=True, text=True, timeout=60)
            last = (p.stdout.strip().splitlines() or [''])[-1]
            if p.returncode != status or line not in last:
                bad.append(f'{name}: status {p.returncode}, {last!r} {p.stderr}')
    return bad

def rank_variables():
    """The rank in the file name comes from each variable the helper reads."""
    bad = []
    with tempfile.TemporaryDirectory() as root:
        for variable in RANK_VARIABLES:
            ranks = []
            proc_run.run(rank_command(f'echo ${variable}'), root, 30, launcher=fake_launcher('0 1', variable),
                         ranks=ranks)
            if ranks != [('0', '0\n'), ('1', '1\n')]: bad.append(f'{variable}: ranks={ranks}')
    return bad

def abort_timeout():
    """A program that hangs after the diagnostic is a failure. One rank, so that no file is missing."""
    before, printed = os.getcwd(), io.StringIO()
    with tempfile.TemporaryDirectory() as root:
        d = Path(root) / 'run folder'
        d.mkdir()
        os.chdir(d)
        try:
            with redirect_stdout(printed):
                status = proc_run.expect_abort('why .* stopped', 'WENT ON', 1, fake_launcher('0'),
                                               rank_command('echo why it stopped; exec sleep 60'), timeout=2)
        finally:
            os.chdir(before)
    last = printed.getvalue().strip().splitlines()[-1]
    return [] if status == 1 and 'no end after 2 s' in last else [f'timeout: status {status}, {last!r}']

bad = check('wait') + check('leave') + dropped_output() + exiting_rank() + per_rank_output() + abort_contract() + rank_variables() + abort_timeout()
if bad: sys.exit('FAIL: ' + '; '.join(bad))
print('PASS: proc_run')
