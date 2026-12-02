#!/usr/bin/env python3
"""Reversed feedback (m above mc -> PASSIVE) on the tau_m x tau_chi grid, L128, with the response widths of the hill scans.

The positive-feedback reference for tau_chi is the hill family (n = 16, wp = .002; 20261015/cw_hill_tchiscan and
20261019/cw_hill_tchifill, L256). The hill law fixes the sign of the loop, so the reversed loop is again the legacy law with
switch-sign = +1 (chi = 1 PASSIVE), now with its two tanh widths set to match that family instead of the step limit:

  s(P)    = (1 + tanh((P - pmem)/pmem-width))/2,  pmem-width = 2 wp = .004      identical to 1/(1 + exp(-(P - pmem)/wp))
  chi*(m) = (1 + tanh((m - mc)/chi-width))/2,     chi-width = 2 mc/n = .0285875  same slope at mc as m^n/(mc^n + m^n);
                                                                                 the saturating ends differ (Hill is not
                                                                                 symmetric about mc)

tau_chi = 0.3, 1, 3, 10, 30 tau_c  x  tau_m = the 13 values of 20261125/cw_reverse_feedback, both uniform starts
(chi0 = 0 active with m0 = .3301, chi0 = 1 passive with m0 = .0559), rep1: 130 runs. mc = .2287, pmem = .016838, z0 = .3,
Dbio = .00166667 as everywhere. The step-law runs of 20261125 (tau_chi = 0.3) are the sharp-response limit of the
tau_chi = 0.3 column here.

Every card is the 20261125/cw_reverse_feedback `rev` card with only these set: tau-chi, chi-width, pmem-width, tau-m, the
preparation (chi reaction frozen for max(100, 10 tau_m) tau_c) and nsteps (+ 2000 tau_c observation), chi0 and m0.

  gen_cw_reverse_tchi.py cases/20261202/cw_reverse_tchi
"""
import argparse
import json
import math
from pathlib import Path
import subprocess

from gen_cw_reverse_feedback import L, OBS, STARTS, TC, TM, digest, parameters, replace, token

TCHI = (0.3, 1, 3, 10, 30)
MC, HN, WP = 0.2287, 16, 0.002
CHI_WIDTH, PMEM_WIDTH = f'{2*MC/HN:.7g}', f'{2*WP:g}'
BASE = 'cases/20261125/cw_reverse_feedback/L128/rev_tm1_chi0_rep1/run.dat'
CHANGED = {'tau-chi', 'chi-width', 'pmem-width', 'tau-m', 'chi-freeze-steps', 'nsteps', 'chi0', 'm0'}


def generate(out):
    repo = Path(__file__).resolve().parents[1]
    out = out.resolve()
    campaign = out.relative_to(repo/'cases').as_posix()
    base_body = 'model' + (repo/BASE).read_text().split('\nmodel', 1)[1]
    b = parameters(base_body)
    assert (b['switch-sign'], b['LX'], b['mc'], b['pmem'], b['seed'], b['chi-seed'], b['tau-chi']) == (
            '1', str(L), '0.2287', '0.016838', '190901', '200901', '202.3') and 'switch-model' not in b
    rows, pending = [], []
    for tc in TCHI:
        tau_chi = '202.3' if tc == .3 else f'{tc*TC:.13g}'          # 202.3 steps is the 0.3 tau_c of every scan
        for g in TM:
            prep = round(max(100., 10*g)*TC)
            for start, m0 in STARTS.items():
                text = base_body
                for key, value in (('tau-chi', tau_chi), ('chi-width', CHI_WIDTH), ('pmem-width', PMEM_WIDTH),
                                   ('tau-m', f'{g*TC:.13g}'), ('chi-freeze-steps', prep), ('nsteps', prep + OBS),
                                   ('chi0', start), ('m0', m0)):
                    text = replace(text, key, value)
                state = 'active' if start == '0' else 'passive'
                text = (f'# {campaign}: reversed feedback, L={L}, tau_chi/tau_c={tc!r}, tau_m/tau_c={g!r}, start chi={start} ({state}), rep1.\n'
                        '# Legacy law, chi = 1 PASSIVE; switch-sign = +1: m above mc -> PASSIVE. Widths matched to the hill scans '
                        f'(n = {HN}, wp = {WP}):\n'
                        f'# pmem-width = {PMEM_WIDTH} (= 2 wp, the same s(P)), chi-width = {CHI_WIDTH} (= 2 mc/n, the same slope at mc).\n'
                        f'# mc=.2287, pmem=.016838, z0=.3, Dbio=.00166667, tau_chi={tau_chi} steps.\n'
                        f'# Prepare {prep} steps (max(100,10 tau_m) tau_c, chi reaction frozen), observe {OBS} steps (2000 tau_c).\n'
                        + text)
                a = parameters(text)
                changed = {key for key in a if a[key] != b.get(key)}
                assert changed <= CHANGED and set(a) == set(b), changed
                assert math.isclose(float(a['tau-m'])/TC, g, rel_tol=1e-11)
                case = f'L{L}/rev_tc{token(tc)}_tm{token(g)}_chi{start}_rep1'
                rows.append({'case': case, 'switch_sign': 1, 'L': L, 'tau_chi_over_tc': tc, 'tau_chi_steps': float(tau_chi),
                             'tm_over_tc': g, 'initialization': start, 'start_state': state, 'chi0': float(start),
                             'm0': float(m0), 'replicate': 1, 'preparation_steps': prep, 'nsteps': prep + OBS,
                             'run_dat_sha256': digest(text.encode())})
                pending.append((out/case/'run.dat', text))
    assert len({r['case'] for r in rows}) == len(rows) == len(TCHI)*len(TM)*2
    commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=repo, text=True).strip()
    names = subprocess.check_output(['git', 'ls-files', 'src', 'Makefile'], cwd=repo, text=True).splitlines()
    hashes = {n: digest(subprocess.check_output(['git', 'show', f'HEAD:{n}'], cwd=repo)) for n in names}
    manifest = {
        'campaign': campaign, 'tau_c_reference': TC, 'base_card': BASE,
        'base_card_sha256': digest((repo/BASE).read_bytes()), 'source_base_commit': commit,
        'simulator_source_sha256': hashes, 'tau_chi_grid': list(TCHI), 'tm_grid': list(TM),
        'fixed': {'L': L, 'switch_sign': 1, 'mc': MC, 'pmem': 0.016838, 'zeta0_frac': 0.3, 'Dbio': 0.00166667,
                  'chi_width': float(CHI_WIDTH), 'pmem_width': float(PMEM_WIDTH), 'seed': 190901, 'chi_seed': 200901},
        'matched_to': {'law': 'switch-model=hill', 'h_n': HN, 'wp': WP,
                       'note': 's(P) identical (pmem-width = 2 wp); chi*(m) has the slope of the Hill function at mc '
                               '(chi-width = 2 mc/n), not its shape away from mc'},
        'convention': 'legacy law: chi=1 PASSIVE, active fraction = 1 - <chi>; chi0=0 active start (m0=.3301), '
                      'chi0=1 passive start (m0=.0559).',
        'protocol': 'Preparation max(100,10 tau_m) tau_c with chi reaction frozen; observe 2000 tau_c; '
                    'terminal window max(500, 20 tau_m) tau_c (reducer).',
        'cases': rows}
    pending.append((out/'manifest.json', json.dumps(manifest, indent=1) + '\n'))
    for path, body in pending:
        if path.exists() and path.read_text() != body:
            raise FileExistsError(f'Refusing to replace differing file: {path}')
    for path, body in pending:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(body)
    assert {p.resolve() for p in out.rglob('*.dat')} == {(out/r['case']/'run.dat').resolve() for r in rows}
    print(json.dumps({'campaign': campaign, 'cases': len(rows), 'tau_chi': list(TCHI), 'chi_width': CHI_WIDTH,
                      'pmem_width': PMEM_WIDTH}))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('out', type=Path)
    generate(p.parse_args().out)
