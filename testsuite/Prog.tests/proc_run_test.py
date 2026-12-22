#!/usr/bin/env python3
"""#373: after proc_run.end no process of the run is alive, also one in a process group of its own (as the
ranks of Open MPI are) and one whose launcher has already ended."""
import os, subprocess as sp, sys
from pathlib import Path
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

bad = check('wait') + check('leave')
if bad: sys.exit('FAIL: ' + '; '.join(bad))
print('PASS: proc_run')
