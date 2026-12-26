#!/usr/bin/env python3
"""#373: the model identity changes with every model and update input and with nothing else.
usage: model_identity.py <driver> <Start dir> <workdir>
       model_identity.py <driver> <Start dir> <workdir> --parallel-params T|F <mpiexec and flags>
The second form, for TEMPERING (F) and PARALLEL_PARAMS (T) builds on two parameter sets, checks only that the
identity says which of the two wrote it."""
import os, re, shutil, subprocess as sp, sys, tempfile
from pathlib import Path

driver, start, work = (Path(a).resolve() for a in sys.argv[1:4])
work.mkdir(parents=True, exist_ok=True)
top = Path(tempfile.mkdtemp(dir=work))
template = (start / 'parameters').read_text()
env = dict(os.environ, OMP_NUM_THREADS='1')
count = 0

def change(text, settings):
    """settings: {(namelist, name): value}"""
    for (nl, name), value in settings.items():
        m = re.search(r'(?ims)^&%s\b.*?^/' % nl, text)
        assert m, nl
        block, n = re.subn(r'(?im)^(\s*%s\s*=\s*)(".*?"|\'.*?\'|[^\s!]+)' % name, lambda g: g[1] + value, m[0])
        if not n: block = m[0][:-1] + '%s = %s\n/' % (name, value)
        text = text[:m.start()] + block + text[m.end():]
    return text

def identity(settings):
    global count
    d = top / str(count); d.mkdir(); count += 1
    (d / 'parameters').write_text(change(template, settings))
    shutil.copy(start / 'seeds', d / 'seeds')
    p = sp.run([str(driver)], cwd=d, env=env, capture_output=True, text=True, errors='replace', timeout=60)
    if p.returncode: return 'RUN FAILED: ' + ' | '.join((p.stdout + p.stderr).split('\n')[-12:])[-600:]
    text = (d / 'model_id').read_text()
    shutil.rmtree(d)
    return text

if len(sys.argv) > 4:
    expect, launch = sys.argv[5], sys.argv[6:]
    for d in (top, top / 'Temp_0', top / 'Temp_1'):
        d.mkdir(exist_ok=True)
        (d / 'parameters').write_text(change(template, {('VAR_TEMP', 'mpi_per_parameter_set'): '1'}))
        shutil.copy(start / 'seeds', d / 'seeds')
    p = sp.run([*launch, '-n', '2', str(driver)], cwd=top, env=env, capture_output=True, text=True,
               errors='replace', timeout=120)
    if p.returncode: sys.exit('FAIL: ' + (p.stdout + p.stderr)[-1500:])
    for d in (top / 'Temp_0', top / 'Temp_1'):
        lines = [l for l in (d / 'model_id').read_text().splitlines() if l.startswith('t:parallel_params=')]
        if len(lines) != 1 or not lines[0].endswith(expect): sys.exit(f'FAIL: {d.name}: {lines}, expected {expect}')
    shutil.rmtree(top)
    print('PASS: model identity')
    sys.exit()

small = {('VAR_lattice', 'L1'): '4', ('VAR_lattice', 'L2'): '4', ('VAR_Model_Generic', 'Beta'): '1.d0',
         ('VAR_Hubbard_Plain_Vanilla', 'Beta'): '1.d0', ('VAR_Z2_Matter', 'Beta'): '1.d0'}
hams = {
    'Hubbard': {},
    'Hubbard_Plain_Vanilla': {},
    'tV': {},
    'Kondo': {('VAR_lattice', 'Lattice_type'): '"Bilayer_square"'},
    'LRC': {('VAR_lattice', 'Model'): '"LRC"'},
    'Z2_Matter': {('VAR_lattice', 'Model'): '"Z2_Matter"', ('VAR_Z2_Matter', 'Theta'): '1.d0',
                  ('VAR_QMC', 'Global_tau_moves'): '.T.'},
    'Spin_Peierls': {('VAR_Model_Generic', 'N_FL'): '1'},
}
# Another valid value of each parameter; None: the model accepts no second value.
other = {'model': '"x"', 'lattice_type': '"Honeycomb"', 'l1': '6', 'l2': '6', 'n_sun': '4', 'phi_x': '0.25d0',
         'phi_y': '0.25d0', 'bulk': '.F.', 'n_phi': '1', 'dtau': '0.05d0', 'beta': '2.d0', 'checkerboard': '.F.',
         'symm': '.F.', 'projector': '.T.', 'theta': '2.d0', 'n_fl': '2', 'mz': '.F.', 'continuous': '.T.',
         'adiabatic': '.T.', 'n_part': '6'}
# (hamiltonian, namelist.name) -> value where the general one is not valid; None: the model has no second value
# (it refuses every other one or overwrites the input, so the identity rightly stays).
special = {
    ('Hubbard', 'var_model_generic.n_fl'): None,                 # fixed by Mz
    ('tV', 'var_model_generic.n_fl'): None,                      # fixed by the model
    ('Kondo', 'var_lattice.lattice_type'): '"Bilayer_honeycomb"',
    ('Kondo', 'var_model_generic.n_fl'): None,
    ('LRC', 'var_lattice.model'): None, ('Z2_Matter', 'var_lattice.model'): None,
    ('Spin_Peierls', 'var_lattice.lattice_type'): None, ('Spin_Peierls', 'var_model_generic.n_sun'): None,
    ('Spin_Peierls', 'var_model_generic.n_fl'): None, ('Spin_Peierls', 'var_model_generic.projector'): None,
    ('Spin_Peierls', 'var_spin_peierls.ham_h'): None,
    ('Hubbard_Plain_Vanilla', 'var_lattice.lattice_type'): None,
    ('Z2_Matter', 'var_lattice.lattice_type'): None, ('LRC', 'var_model_generic.n_fl'): None,
}

# (hamiltonian, namelist.name) -> (value, settings it needs): varied against a base with those settings
needs = {('Hubbard', 'var_hubbard.pin_slice'): ('1', {('VAR_Hubbard', 'ham_h0'): '0.5d0', ('VAR_Model_Generic', 'symm'): '.F.'})}

def keys(text):
    return [l.split('=')[0][2:] for l in text.splitlines() if l.startswith('p:')]

bad = []
for ham, fixed in hams.items():
    base_set = dict(small, **{}) | fixed | {('VAR_ham_name', 'ham_name'): '"%s"' % ham}
    base = identity(base_set)
    if base.startswith('RUN'):
        bad.append(f'{ham}: {base}'); continue
    if identity(base_set) != base: bad.append(f'{ham}: a repeated run differs')
    names = keys(base)
    for key in names:
        nl, name = key.split('.', 1)
        if (ham, key) in needs:
            value, more = needs[(ham, key)]
            plain = identity(base_set | more)
            got = identity(base_set | more | {('VAR_Hubbard', name): value})
            if plain.startswith('RUN') or got.startswith('RUN'): bad.append(f'{ham}: {key}={value}: {plain[:300]} {got[:300]}')
            elif got == plain: bad.append(f'{ham}: {key}={value} does not change the identity')
            continue
        value = special.get((ham, key), other.get(name, None))
        if (ham, key) in special and value is None: continue
        if value is None:                              # real couplings
            old = re.search(r'p:%s=r:([0-9A-F]{16})' % re.escape(key), base)
            if not old: bad.append(f'{ham}: no second value for {key}'); continue
            value = '0.375d0'
        nl_name = {'var_lattice': 'VAR_lattice', 'var_model_generic': 'VAR_Model_Generic'}.get(nl, 'VAR_' + nl[4:])
        got = identity(base_set | {(nl_name, name): value})
        if got.startswith('RUN'): bad.append(f'{ham}: {key}={value}: {got[:300]}')
        elif got == base: bad.append(f'{ham}: {key}={value} does not change the identity')
    print(ham, len(names), 'parameters:', ' '.join(names), flush=True)

# Run-time settings, on the Hubbard model.
base_set = dict(small) | {('VAR_ham_name', 'ham_name'): '"Hubbard"'}
base = identity(base_set)
def q(name, value): return {('VAR_QMC', name): value}
for name, value in [('NSweep', '3'), ('NBin', '2'), ('CPU_MAX', '1.0'), ('Ltau', '0'), ('LOBS_ST', '2'),
                    ('N_walkers', '2'), ('Unstable_threshold', '5.0')]:
    if identity(base_set | q(name, value)) != base: bad.append(f'{name}={value} changes the identity')
for name, value in [('Nwrap', '5'), ('Sequential', '.F.'), ('Propose_S0', '.T.'), ('Global_tau_moves', '.T.'),
                    ('Global_moves', '.T.')]:
    if identity(base_set | q(name, value)) == base: bad.append(f'{name}={value} does not change the identity')
# Settings of update schemes that are not active (discrete fields of type 2, sequential only).
for name, value in [('N_Global', '2'), ('N_Global_tau', '3'), ('Amplitude', '0.5d0'), ('Delta_t_Langevin_HMC', '0.05'),
                    ('Max_Force', '1.5'), ('Leapfrog_Steps', '7'), ('N_HMC_sweeps', '3'), ('N_Global_MALA_sweeps', '3'),
                    ('Delta_t_MALA_global', '0.05'), ('Max_Force_MALA_global', '1.5'), ('Delta_t_MALA_sequential', '0.05'),
                    ('Max_Force_MALA_sequential', '1.5'), ('N_Global_tau_MALA', '3'), ('Delta_t_MALA_global_tau', '0.05'),
                    ('Max_Force_MALA_global_tau', '1.5')]:
    if identity(base_set | q(name, value)) != base: bad.append(f'{name}={value} is unused but changes the identity')
# The same settings once their scheme is on.
for switch, name, value in [('Global_moves', 'N_Global', '2'), ('Global_tau_moves', 'N_Global_tau', '3')]:
    on = base_set | q(switch, '.T.')
    if identity(on | q(name, value)) == identity(on): bad.append(f'{switch}: {name}={value} does not change the identity')
moves = base_set | {('VAR_Hubbard', 'Continuous'): '.T.'}
for switch, names in [('Global_MALA_moves', ('N_Global_MALA_sweeps', 'Delta_t_MALA_global', 'Max_Force_MALA_global')),
                      ('Sequential_MALA', ('Delta_t_MALA_sequential', 'Max_Force_MALA_sequential')),
                      ('Global_tau_MALA_moves', ('N_Global_tau_MALA', 'Delta_t_MALA_global_tau',
                                                 'Max_Force_MALA_global_tau'))]:
    on = moves | q(switch, '.T.')
    base_on = identity(on)
    if base_on.startswith('RUN'): bad.append(f'{switch}: {base_on}'); continue
    for name in names:
        value = '3' if name.startswith('N_') else '0.05d0' if name.startswith('Delta') else '1.25d0'
        if identity(on | q(name, value)) == base_on: bad.append(f'{switch}: {name}={value} does not change the identity')
window = base_set | q('Global_tau_moves', '.T.')
if identity(window | q('Nt_sequential_end', '2')) == identity(window): bad.append('Nt_sequential_end is ignored')
cont = base_set | {('VAR_Hubbard', 'Continuous'): '.T.', ('VAR_QMC', 'Sequential'): '.F.'}
for scheme in ('Langevin', 'HMC'):
    one = cont | q(scheme, '.T.')
    base = identity(one)
    if base.startswith('RUN'): bad.append(f'{scheme}: {base}'); continue
    used = [('Ltau', '0'), ('Delta_t_Langevin_HMC', '0.05')]
    used += [('Max_Force', '1.5')] if scheme == 'Langevin' else [('Leapfrog_Steps', '7'), ('N_HMC_sweeps', '3')]
    unused = [('Leapfrog_Steps', '7'), ('Amplitude', '0.5d0')] if scheme == 'Langevin' else [('Amplitude', '0.5d0')]
    for name, value in unused:
        if identity(one | q(name, value)) != base: bad.append(f'{scheme}: {name}={value} is unused but changes the identity')
    for name, value in used:
        if identity(one | q(name, value)) == base: bad.append(f'{scheme}: {name}={value} does not change the identity')
    if identity(one | q('NBin', '2')) != base: bad.append(f'{scheme}: NBin changes the identity')
ops = lambda s: [l for l in identity(s).splitlines() if l.startswith('ops=')]
if ops(base_set) == ops(base_set | {('VAR_Hubbard', 'ham_T'): '0.5d0'}): bad.append('the digest ignores the hopping')
if ops(base_set) == ops(base_set | {('VAR_Hubbard', 'ham_U'): '2.d0'}): bad.append('the digest ignores the couplings of Op_V')
# Same operators, another trial wave function: only Hubbard_Plain_Vanilla takes N_part.
proj = dict(small) | {('VAR_ham_name', 'ham_name'): '"Hubbard_Plain_Vanilla"', ('VAR_Hubbard_Plain_Vanilla', 'Projector'): '.T.',
                      ('VAR_Hubbard_Plain_Vanilla', 'Theta'): '1.d0'}
parts = [ops(proj | {('VAR_Hubbard_Plain_Vanilla', 'N_part'): n}) for n in ('6', '8')]
if not all(parts) or parts[0] == parts[1]: bad.append('the digest ignores the trial wave functions')
# Amplitude moves the fields of type 3 in the sequential update.
field3 = base_set | {('VAR_Hubbard', 'Continuous'): '.T.'}
if identity(field3 | q('Amplitude', '0.5d0')) == identity(field3): bad.append('Amplitude is ignored for type 3 fields')

print(count, 'runs')
if bad:
    print('\n'.join(bad)); sys.exit(1)
shutil.rmtree(top)
print('PASS: model identity')
