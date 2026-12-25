"""#373: start a run and end all of it.
SIGKILL to mpiexec or to its process group does not end the ranks: under Open MPI they are in process
groups of their own, keep running and write into folders that later runs use. So every run carries a mark in
its environment, which finds its processes also after mpiexec is gone."""
import os, re, signal, subprocess as sp, sys, tempfile, time, uuid
from pathlib import Path

MARK = 'ALF_TEST_RUN'

def start(command, env=None, **options):
    """Popen in a new session; end(p) ends it."""
    mark = uuid.uuid4().hex
    p = sp.Popen(command, env=dict(os.environ if env is None else env, **{MARK: mark}), start_new_session=True,
                 **options)
    p.mark = f'{MARK}={mark}'
    return p

def carriers(mark):
    """The processes with mark in their environment."""
    if os.path.isdir('/proc/self'):
        found = set()
        for name in os.listdir('/proc'):
            if not name.isdigit(): continue
            try:
                with open(f'/proc/{name}/environ', 'rb') as f:
                    if mark.encode() in f.read(): found.add(int(name))
            except OSError:
                pass                                        # gone, or not ours
        return found
    # macOS: -E appends the environment to the command line.
    out = sp.run(['ps', '-A', '-ww', '-E', '-o', 'pid=,command='], capture_output=True, text=True, errors='replace',
                 check=True, timeout=30).stdout
    return {int(line.split(None, 1)[0]) for line in out.splitlines() if mark in line}

def members(p, waiting=None):
    """The living processes of the run: marked, descendants of p or in its process group."""
    out = sp.run(['ps', '-A', '-o', 'pid=,ppid=,pgid=,stat='], capture_output=True, text=True, check=True,
                 timeout=30).stdout
    table = {int(w[0]): (int(w[1]), int(w[2]), w[3]) for w in (line.split() for line in out.splitlines()) if len(w) > 3}
    found = carriers(p.mark) | {pid for pid, (_, group, _) in table.items() if group == p.pid}
    if p.returncode is None: found.add(p.pid)
    while True:
        more = {pid for pid, (parent, _, _) in table.items() if parent in found} - found
        if not more: break
        found |= more
    # A zombie neither runs nor writes.
    living = {pid for pid, (_, _, state) in table.items() if not state.startswith('Z')}
    if waiting is not None:
        # A reparented rank can lose its mark during exit while an I/O operation
        # is still pending. Wait for known PIDs, but only signal current members.
        waiting.intersection_update(living)
    return found & living

def send(pids, sig):
    for pid in pids:
        try: os.kill(pid, sig)
        except ProcessLookupError: pass

def end(p, timeout=30):
    """SIGKILL every process of the run and return when none is left. Also after p has ended by itself."""
    p.poll()
    stopped = set()
    while True:                                             # stop first, so that no new process escapes
        new = members(p) - stopped
        if not new: break
        send(new, signal.SIGSTOP)
        stopped |= new
    send(stopped, signal.SIGKILL)
    deadline = time.monotonic() + timeout
    p.wait(timeout=timeout)
    while True:
        left = members(p, stopped)
        stopped.update(left)
        if not stopped: return
        if time.monotonic() > deadline:
            raise RuntimeError(f'processes {sorted(stopped)} of a killed run are still alive after {timeout} s')
        send(left, signal.SIGKILL)
        time.sleep(0.01)                                    # between two looks at the process table

def run(command, cwd, timeout, env=None, *, launcher=None, ranks=None):
    """Keep rank output even when MPI_Abort interrupts the launcher's forwarding (T19-2).
    ranks: a list that receives (MPI rank, what it wrote) for each rank file, without anything from the launcher."""
    if not launcher:
        return capture(command, cwd, timeout, env)
    # A new sibling directory for each invocation, outside the refusal snapshot.
    with tempfile.TemporaryDirectory(dir=Path(cwd).resolve().parent) as logs:
        # The file name carries the MPI rank (Open MPI, MPICH and Intel MPI, PMIx; "u" if none is set).
        redirect = 'exec "$@" > "$0/rank.${OMPI_COMM_WORLD_RANK:-${PMI_RANK:-${PMIX_RANK:-u}}}.$$" 2>&1'
        wrapper = ['sh', '-c', redirect, logs]
        code, out = capture(launcher + wrapper + command, cwd, timeout, env)
        for log in sorted(Path(logs).glob('rank.*')):
            text = log.read_text(errors='replace')
            if ranks is not None: ranks.append((log.name.split('.')[1], text))
            out += '\n' + text
        return code, out

def capture(command, cwd, timeout, env):
    """(return code or None for a timeout, output). No process of the run is left afterwards."""
    p = start(command, env=env, cwd=cwd, stdout=sp.PIPE, stderr=sp.STDOUT)
    try:
        out, _ = p.communicate(timeout=timeout)
        code = p.returncode
    except sp.TimeoutExpired:
        end(p)
        out, _ = p.communicate()
        return None, out.decode(errors='replace')
    end(p)                                                  # a rank may outlive an mpiexec that failed
    return code, out.decode(errors='replace')

def expect_abort(required, forbidden, np, launcher, command, timeout=50):
    """#496: the run must stop, say why on some rank and say forbidden on none.
    np: ranks the launcher starts; each must leave exactly one file, which may be empty. Judged from the rank files alone."""
    ranks = []
    code, out = run(command, os.getcwd(), timeout, launcher=launcher, ranks=ranks)
    print(out)
    found = sorted(rank for rank, _ in ranks)
    missing = [str(n) for n in range(np) if str(n) not in found]
    texts = [text for _, text in ranks]
    if code is None: reason = f'no end after {timeout} s'
    elif code == 0: reason = 'the program did not stop with an error'
    elif missing: reason = f'no file from rank {", ".join(missing)}'
    elif len(found) != np: reason = f'rank files of ranks {", ".join(found)}, expected {np}'
    elif not any(texts): reason = 'no rank wrote any output'
    elif any(forbidden in text for text in texts): reason = f'a rank printed "{forbidden}"'
    elif not any(re.search(required, text) for text in texts): reason = f'no rank printed "{required}"'
    else: reason = None
    state = f'exit status {code}, {len(ranks)} rank files'
    print(f'FAIL: {reason} ({state})' if reason else f'PASS: expected abort ({state})')
    return 1 if reason else 0

if __name__ == '__main__':   # proc_run.py <regex> <forbidden text> <ranks> <launcher ...> -- <command ...>
    split = sys.argv.index('--')
    sys.exit(expect_abort(sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4:split], sys.argv[split + 1:]))
