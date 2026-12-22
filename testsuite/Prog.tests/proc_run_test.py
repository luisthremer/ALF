#!/usr/bin/env python3
"""#373: after proc_run.end no process of the run is alive, also one in a process group of its own (as the
ranks of Open MPI are) and one whose launcher has already ended."""
import os, subprocess as sp, sys, tempfile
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

bad = check('wait') + check('leave') + dropped_output() + exiting_rank()
if bad: sys.exit('FAIL: ' + '; '.join(bad))
print('PASS: proc_run')
