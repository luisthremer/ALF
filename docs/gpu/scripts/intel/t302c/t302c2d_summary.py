#!/usr/bin/env python3
"""Ticket 302c-2 round 4 (development only): markdown tables generated from tab/gates_<tag>.json (t302c2c_gates.py over rounds 2+3+4).  No number is typed.
  usage: t302c2d_summary.py TABDIR                 tables (a)-(d) of round 3 (unchanged) plus (e) control kinds (sets, margins at L_rule per gate) and
                                                   (f) the decisive gate set per beta and path under the manager rule (207-6)
         t302c2d_summary.py TABDIR check TAG GATE B [--must X ...] [--probe X ...]
             bound check of one gate at bound B on one tag (b4_def, b10_log, ...).  Every must-pass member (device, correct variants) in every
             single main run and pair passes iff value <= B; the manager rule (worst-run margin >= 0.03, z >= 2.5) is evaluated for the single runs.
             Controls are named by their fault size X ('1e-14' all-flavour, '1e-14@0:2' flavour-only, '2e-12@2:2' localized):
               --must X   kinds the gate is decisive for: each must be killed on every fresh seed set with margin >= 0.10 and on >= 2 sets;
               --probe X  declared sub-threshold probes: reported, NOT counted as must-fail;
               other controls: with --must they are reported as 'not required'; without --must every control that is not a declared probe must fail
                          (round 3 counted all controls, probes included; that was the defect fixed here).
             exit 0 iff every must-pass member passes with the manager rule's margin and every must-fail control fails with margin on >= 2 sets."""
import json, os, sys

D = sys.argv[1]
TAGS = ('b4_def', 'b4_log', 'b10_def', 'b10_log')
GATES_A = ['pTT/S_ens/pooled', 'pTT/S_ens_flmax/pooled', 'pTT/S_ens/by_stratum', 'pTT/S_ens_q95/pooled', 'pTT/S_ens_max/pooled',
           'emax/S_ens/pooled', 'emax/S_ens/by_stratum', 'emax/S_ens_q95/pooled', 'emax/S_ens_max/pooled', 'emax/S_ens_flmax/pooled',
           'eF/S_ens/pooled', 'eF/S_ens/by_stratum', 'eF/S_ens_q95/pooled']


def load(tag):
    f = os.path.join(D, 'gates_%s.json' % tag)
    return json.load(open(f)) if os.path.exists(f) else None


def cname(c):
    return '%s %s%s' % (c['ladder'][:4], c['x'].split('@')[0], (' @' + c['at']) if c['at'] else '')


def short(g):
    return g.replace('run:', '').replace('pair:', '')


def xnorm(x):
    """normalise a fault-size name: '1e-14' / '1e-14@0:2' -> (float size, position)"""
    e, _, at = x.partition('@')
    return (float(e), at)


def check(tag, gate, b, must, probe):
    o = load(tag)
    c = o['candidates'][gate]
    mc, mk = o['margin_correct'], o['margin_control']
    rl = c['rule']
    must = [xnorm(x) for x in must]
    probe = [xnorm(x) for x in probe]
    bad = 0
    seeds = {r['label']: r['seeds'] for r in o['runs']}
    print('bound check %s %s <= %g (from %s/gates_%s.json); must-pass members: worst-run margin >= %.2f and z >= %.1f (manager rule); controls: margin >= %.2f on each of >= %d fresh seed sets; must %s, probes %s' % (
        tag, gate, b, D, tag, rl['min_margin'], rl['z'], mk, rl['ctl_min_sets'], must or 'every control not a probe', probe or 'none'))
    for g, vals in c['values'].items():
        if g == 'all':
            continue
        for m in o['refs'] + ['dev']:
            v = vals[m]
            ok = v <= b
            bad += not ok
            sd, mu, mx = c['need'][m]['sd'], c['need'][m]['mean'], c['need'][m]['max_single']
            z = (b - mu) / sd if sd > 0 else float('inf')
            rule = b - mx >= rl['min_margin'] and z >= rl['z']
            if g.startswith('run:') and m == (o['refs'] + ['dev'])[0]:
                pass
            print('  must-pass %-8s %-40s %+.3f  %s  margin %+.3f  member: worst-run margin %+.3f, z = (b - mean %+.3f) / sd %.3f = %.1f%s' % (
                m, g, v, 'PASS' if ok else 'FAIL', b - v, b - mx, mu, sd, z,
                '' if not g.startswith('run:') else ('  manager rule: with margin' if rule else '  manager rule: NOT with margin')))
    for m in o['refs'] + ['dev']:
        n = c['need'][m]
        z = (b - n['mean']) / n['sd'] if n['sd'] > 0 else float('inf')
        if not (b - n['max_single'] >= rl['min_margin'] and z >= rl['z']):
            bad += 1
            print('  RULE FAIL member %s: worst-run margin %+.3f, z %.1f' % (m, b - n['max_single'], z))
    kinds = {}
    for l, k in c['controls'].items():
        kinds.setdefault((k['size'], k['at']), []).append((l, k))
    for key in sorted(kinds):
        runs = kinds[key]
        isprobe, ismust = key in probe, (key in must if must else key not in probe)
        for l, k in runs:
            ok = k['value'] > b
            tagc = 'PROBE (declared sub-threshold, not counted)' if isprobe else ('' if ismust else 'not required (other kind)')
            print('  control   %-50s %+.3f  %s  margin %+.3f%s%s' % (l, k['value'], 'FAILS (killed)' if ok else 'PASSES (NOT killed)', k['value'] - b,
                                                                   ('  margin >= %.2f' % mk) if k['value'] - b >= mk else '', ('  [' + tagc + ']') if tagc else ''))
        if ismust:
            nset = len(set(seeds[l] for l, _ in runs))
            mm = min(k['value'] - b for _, k in runs)
            okk = mm >= mk and nset >= rl['ctl_min_sets']
            bad += not okk
            print('  kind %g%s: %d fresh seed set(s), smallest margin %+.3f -> %s' % (key[0], ('@' + key[1]) if key[1] else '', nset, mm,
                                                                                 'killed with margin' if okk else 'NOT killed with margin on >= %d sets' % rl['ctl_min_sets']))
    for kx in must:
        if kx not in kinds:
            bad += 1
            print('  kind %g@%s: NO RUN' % (kx[0], kx[1]))
    print('  -> %s' % ('every must-pass member passes with margin and every must-fail control kind is killed with margin on >= %d sets' % rl['ctl_min_sets'] if bad == 0 else '%d wrong outcome(s)' % bad))
    return bad


if len(sys.argv) > 2 and sys.argv[2] == 'check':
    rest = sys.argv[6:]
    must, probe, cur = [], [], None
    for w in rest:
        if w in ('--must', '--probe'):
            cur = must if w == '--must' else probe
        elif cur is None:
            sys.exit('bad argument %r' % w)
        else:
            cur.append(w)
    sys.exit(1 if check(sys.argv[3], sys.argv[4], float(sys.argv[5]), must, probe) else 0)

best, best_r = {}, {}
for tag in TAGS:
    o = load(tag)
    if o is None:
        continue
    C = o['candidates']
    mains = [r for r in o['runs'] if r['role'] == 'main']
    flts = [r for r in o['runs'] if r['role'] == 'flt']
    print('\n## %s\n' % tag)
    print('runs: main %s; controls %s.  ALF binaries %s; binary128 program %s; refs %s; margins: correct %.2f, control %.2f\n' % (
        ', '.join('%s (%s)' % (r['label'], 't302c-2b' if 't302c-2b' in r['dir'] else 't302c-2c' if 't302c-2c' in r['dir'] else 't302c-2d') for r in mains),
        ', '.join(r['label'] for r in flts), ' '.join(b[:16] for b in o['alf_binaries']), o['prog_sha256'][:16], ','.join(o['refs']),
        o['margin_correct'], o['margin_control']))
    ctl_l = [r['label'] for r in flts]
    print('### (a) candidates: must-pass maxima (single run / pair), var8, controls (value, allowed range [L, value - %.2f])\n' % o['margin_control'])
    print('| candidate | device max run (pair) | correct max run (member, run) | correct max pair | var8 min run | L | ' +
          ' | '.join(cname(C[GATES_A[0]]['controls'][l]) for l in ctl_l) + ' |')
    print('|' + '---|' * (6 + len(ctl_l)))
    for g in GATES_A:
        c = C[g]
        cells = []
        for l in ctl_l:
            k = c['controls'][l]
            cells.append('%+.3f (%s)' % (k['value'], ('%.3f..%.3f' % tuple(k['range'])) if k['range'] else 'NO BOUND'))
        print('| %s | %+.3f (%+.3f) | %+.3f (%s, %s) | %+.3f | %+.3f | %.3f%s | %s |' % (
            g, c['device_max_single'][0], c['device_max_pair'][0], c['correct_max_single'][0], c['correct_max_single'][2],
            short(c['correct_max_single'][1]), c['correct_max_pair'][0], c['var8_min_single'][0], c['lower'],
            ' (device)' if c['lower_binding'] == 'device' else '', ' | '.join(cells)))
    print('\n### (b) per-flavour S_ens(pTT) (nfe1 / nfe2; pTT_flavour_max = the larger)\n')
    print('| run | device | var8 | correct members (nfe1/nfe2), sorted by flavour max |')
    print('|---|---|---|---|')
    for g, d in o['flavour_pTT'].items():
        if 'var8' in d:
            cm = sorted(((m, v) for m, v in d.items() if m in o['refs']), key=lambda kv: -max(kv[1]))
            print('| %s | %+.3f/%+.3f | %+.3f/%+.3f | %s |' % (short(g), d['dev'][0], d['dev'][1], d['var8'][0], d['var8'][1],
                                                          ', '.join('%s %+.3f/%+.3f' % (m, a, b) for m, (a, b) in cm)))
        else:
            print('| %s (control) | %+.3f/%+.3f (max %+.3f) | | |' % (g, d['dev'][0], d['dev'][1], max(d['dev'])))
    print('\n### (c) allowed range per gate and control class (L = must-pass single-run max + %.2f; class: smallest size killed with '
          'margin >= %.2f at b = L, every larger size too)\n' % (o['margin_correct'], o['margin_control']))
    print('| gate | L | var8 (fixed) margin at L | class: smallest killed size -> range [L, U] | all classes of the gate with a killed size: range |')
    print('|---|---|---|---|---|')
    for g in GATES_A:
        c = C[g]
        fam = {'pTT': ('pTT all-flavour', 'pTT flavour-only', 'localized'), 'emax': ('emax', 'localized'), 'eF': ('emax', 'localized')}[g.split('/')[0]]
        cells, ups_k = [], []
        for cl in fam:
            k = c['classes'].get(cl)
            if k is None:
                continue
            if k['smallest_killed'] is not None:
                ups_k.append((k['range'][1], cl))
            ups = ', '.join('%s: U %.3f' % (s, u) for s, u in k['upper_by_size'].items())
            cells.append('**%s** %s (%s)' % (cl, ('%g -> %.3f..%.3f' % (k['smallest_killed'], k['range'][0], k['range'][1])) if k['smallest_killed'] is not None
                                            else 'NO BOUND (no size of the class killed with margin)', ups))
            best.setdefault((tag, cl), []).append((k['smallest_killed'] if k['smallest_killed'] is not None else float('inf'), g))
        comb = ('%.3f..%.3f (%s)' % (c['lower'], min(ups_k)[0], ', '.join(cl for _, cl in ups_k))) if ups_k else 'NO BOUND'
        print('| %s | %.3f | %+.3f | %s | %s |' % (g, c['lower'], c['var8_margin_at_L'], '; '.join(cells), comb))
    r0 = C[GATES_A[0]]['rule']
    print('\n### (c-rule) manager rule (2026-11-02): must-pass member passes with margin iff its worst single-run margin >= %.2f and z = (b - its mean over '
          'the main runs) / its run-to-run sd >= %.1f, so L_rule = max over members of max(max_single + %.2f, mean + %.1f sd); control killed with margin iff margin >= %.2f '
          'on each of >= %d fresh seed sets ("one set" = only one set measured)\n' % (r0['min_margin'], r0['z'], r0['min_margin'], r0['z'],
                                                                                    r0['ctl_margin'], r0['ctl_min_sets']))
    print('| gate | L_rule (binding member: max single, mean, sd) | top-3 members by lowest bound | class: smallest killed size (sets) -> range | combined |')
    print('|---|---|---|---|---|')
    for g in GATES_A:
        c = C[g]
        n = c['need'][c['L_rule_member']]
        top = sorted(c['need'].items(), key=lambda kv: -kv[1]['lowest_bound'])[:3]
        fam = {'pTT': ('pTT all-flavour', 'pTT flavour-only', 'localized'), 'emax': ('emax', 'localized'), 'eF': ('emax', 'localized')}[g.split('/')[0]]
        cells, ups_k = [], []
        for cl in fam:
            k = c['classes_rule'].get(cl)
            if k is None:
                continue
            if k['smallest_killed'] is not None:
                ups_k.append((k['range'][1], cl))
                best_r.setdefault((tag, cl), []).append((k['smallest_killed'], g, k['smallest_killed_n_sets']))
            else:
                best_r.setdefault((tag, cl), []).append((float('inf'), g, 0))
            ups = ', '.join('%s: U %.3f (%d set%s)' % (s, u, k['n_sets_by_size'][s], '' if k['n_sets_by_size'][s] == 1 else 's')
                            for s, u in k['upper_by_size'].items())
            cells.append('**%s** %s (%s)' % (cl, ('%g (%s) -> %.3f..%.3f' % (
                k['smallest_killed'], 'one set' if k['smallest_killed_n_sets'] < 2 else '%d sets' % k['smallest_killed_n_sets'],
                k['range'][0], k['range'][1])) if k['smallest_killed'] is not None else 'NO BOUND', ups))
        comb = ('%.3f..%.3f (%s)' % (c['L_rule'], min(ups_k)[0], ', '.join(cl for _, cl in ups_k))) if ups_k else 'NO BOUND'
        print('| %s | %.3f (%s: max %+.3f, mean %+.3f, sd %.3f) | %s | %s | %s |' % (
            g, c['L_rule'], c['L_rule_member'], n['max_single'], n['mean'], n['sd'],
            ', '.join('%s %.3f (max %+.3f mean %+.3f sd %.3f)' % (m, d['lowest_bound'], d['max_single'], d['mean'], d['sd']) for m, d in top), '; '.join(cells), comb))
print('\n## (d) smallest size per control class killed with margin >= 0.10 by a gate (at its L), beta = 10 (beta = 4 for reference)\n')
print('| tag | class | smallest size | gate(s) |')
print('|---|---|---|---|')
for (tag, cl), lst in sorted(best.items(), key=lambda kv: (kv[0][0][:3] != 'b10', kv[0])):
    s = min(x[0] for x in lst)
    gs = [g for x, g in lst if x == s]
    print('| %s | %s | %s | %s |' % (tag, cl, ('%g' % s) if s != float('inf') else 'NONE (no gate kills any size of the class with margin)',
                                     ', '.join(gs) if s != float('inf') else ''))
print('\n## (d-rule) the same under the manager rule (L_rule; control margin >= 0.10; "one set" where only one fresh seed set was measured)\n')
print('| tag | class | smallest size | sets | gate(s) |')
print('|---|---|---|---|---|')
for (tag, cl), lst in sorted(best_r.items(), key=lambda kv: (kv[0][0][:3] != 'b10', kv[0])):
    s = min(x[0] for x in lst)
    gs = [g for x, g, _ in lst if x == s]
    ns = min(n for x, _, n in lst if x == s)
    print('| %s | %s | %s | %s | %s |' % (tag, cl, ('%g' % s) if s != float('inf') else 'NONE (no gate kills any size of the class with margin)',
                                          ('one set' if ns < 2 else '%d sets' % ns) if s != float('inf') else '', ', '.join(gs) if s != float('inf') else ''))


# ---------------------------------------------------------------------------------------------------------------------------------------
# (e), (f) round 4: control kinds with seed-set counts, and the decisive gate set per beta and path (manager rule of 207-6)
# Chosen control kinds (manager decisions 2026-11-02, rounds 3 and 4): fault size X ('1e-14' all-flavour, 'X@0:2' flavour-only, 'X@2:2' localized)
CHOSEN = {'b4_def': ['4e-15', '1e-14@0:2'], 'b4_log': ['1e-14', '1e-14@0:2'],
          'b10_def': ['1e-14', '1e-14@0:2', '1e-11', '2e-12@2:2'], 'b10_log': ['3e-14', '3e-14@0:2', '1e-11', '2e-12@2:2']}
DEC = ['pTT/S_ens/pooled', 'pTT/S_ens_flmax/pooled', 'emax/S_ens/by_stratum', 'emax/S_ens_q95/pooled', 'pTT/S_ens/by_stratum']   # candidate decisive gates
DNAME = {'pTT/S_ens/pooled': 'pTT pooled', 'pTT/S_ens_flmax/pooled': 'pTT flavour max', 'emax/S_ens/by_stratum': 'emax by_stratum',
         'emax/S_ens_q95/pooled': 'emax q95', 'pTT/S_ens/by_stratum': 'pTT by_stratum'}
MK = 0.10


def kname(k):
    return '%g%s' % (k[0], ('@' + k[1]) if k[1] else '')


def kinds_table(o, gate):
    """{kind: dict(sets, vals, labels)} for one gate; kind = (size, position); sets = distinct seeds sha256 of the kind's runs"""
    seeds = {r['label']: r['seeds'] for r in o['runs']}
    out = {}
    for l, k in o['candidates'][gate]['controls'].items():
        d = out.setdefault((k['size'], k['at']), dict(sets=set(), vals=[], labels=[]))
        d['sets'].add(seeds[l])
        d['vals'].append(k['value'])
        d['labels'].append(l)
    return out


def section_ef():
    import itertools
    print('\n# (e)/(f) round 4: control kinds and the decisive gate set (manager rule: correct variants worst single-run margin >= 0.03 and z >= 2.5, '
          'device included; control margin >= %.2f on each of >= 2 fresh seed sets)\n' % MK)
    for tag in TAGS:
        o = load(tag)
        if o is None:
            continue
        C = o['candidates']
        chosen = [xnorm(x) for x in CHOSEN[tag]]
        nmain = len([r for r in o['runs'] if r['role'] == 'main'])
        print('\n## %s: %d main runs; chosen kinds %s\n' % (tag, nmain, ', '.join(CHOSEN[tag])))
        print('### (e) every control kind: seed sets, and per candidate gate the smallest margin at b = L_rule over the kind\'s runs (>= %.2f on >= 2 sets: **bold**)\n' % MK)
        print('| kind | chosen | sets | ' + ' | '.join('%s (L_rule %.3f)' % (DNAME[g], C[g]['L_rule']) for g in DEC) + ' |')
        print('|' + '---|' * (3 + len(DEC)))
        tabs = {g: kinds_table(o, g) for g in DEC}
        allk = sorted(tabs[DEC[0]])
        for k in allk:
            ns = len(tabs[DEC[0]][k]['sets'])
            cells = []
            for g in DEC:
                m = min(tabs[g][k]['vals']) - C[g]['L_rule']
                cells.append(('**%+.3f**' if (m >= MK and ns >= 2) else '%+.3f') % m)
            print('| %s | %s | %d | %s |' % (kname(k), 'yes' if k in chosen else '', ns, ' | '.join(cells)))
        print('\n### (f) decisive gate set (smallest set of candidate gates such that every chosen kind is killed with margin by the gate it is assigned to = its '
              'largest-slack gate; ties: larger smallest slack)\n')
        lack = [kname(k) for k in chosen if k not in allk or len(tabs[DEC[0]][k]['sets']) < 2]
        if lack:
            print('NOT CONFORMING: chosen kind(s) without 2 fresh seed sets: %s\n' % ', '.join(lack))
        best = None
        for r in range(1, len(DEC) + 1):
            for S in itertools.combinations(DEC, r):
                asg, ok = {}, True
                for k in chosen:
                    if k not in allk:
                        ok = False
                        break
                    sl = {g: min(tabs[g][k]['vals']) - MK - C[g]['L_rule'] for g in S}     # slack: allowed upper end minus lower end
                    g0 = max(sl, key=sl.get)
                    if sl[g0] < 0:
                        ok = False
                        break
                    asg[k] = (g0, sl[g0])
                if not ok or set(g for g, _ in asg.values()) != set(S):
                    continue
                key = (r, -min(v for _, v in asg.values()))
                if best is None or key < best[0]:
                    best = (key, S, asg)
            if best is not None:
                break
        if best is None:
            nk = [kname(k) for k in chosen if k not in allk or all(min(tabs[g][k]['vals']) - MK - C[g]['L_rule'] < 0 for g in DEC)]
            print('**NO DECISIVE SET EXISTS**: no subset of the five candidate gates kills every chosen kind with margin; kinds killed by none of the gates: %s\n' % (', '.join(nk) or '(none individually; see (e))'))
            continue
        _, S, asg = best
        print('| decisive gate | L_rule (binding member) | kinds assigned (smallest margin over runs at L_rule; sets) | U = smallest (value - %.2f) | allowed bound range |' % MK)
        print('|---|---|---|---|---|')
        for g in S:
            ks = [k for k in chosen if asg[k][0] == g]
            U = min(min(tabs[g][k]['vals']) - MK for k in ks)
            print('| %s | %.3f (%s) | %s | %.3f | **%.3f .. %.3f** |' % (
                DNAME[g], C[g]['L_rule'], C[g]['L_rule_member'],
                ', '.join('%s (%+.3f, %d sets)' % (kname(k), min(tabs[g][k]['vals']) - C[g]['L_rule'], len(tabs[g][k]['sets'])) for k in ks), U, C[g]['L_rule'], U))
        print('\nreport-only (not in the decisive set): %s.  Where another candidate gate also kills a chosen kind with margin it is bold in (e).\n' % ', '.join(DNAME[g] for g in DEC if g not in S))
        nob = [DNAME[g] for g in DEC if all(min(tabs[g][k]['vals']) - MK - C[g]['L_rule'] < 0 for k in chosen)]
        if nob:
            print('gates that kill no chosen kind with margin (no rule-conforming bound for the chosen kinds): %s\n' % ', '.join(nob))


section_ef()
