#!/usr/bin/env python3
"""Response of the pressure to a PRESCRIBED activity pattern: turbulence over a fixed chi map (chi-static = 1).

chi is held in the laboratory frame (no advection, diffusion or switching), so the activity is
zeta [z0 + (1 - z0) chi(x, y)] and nothing writes chi: whatever relation the pressure has to the pattern is the
response of P to chi, with no imprint to subtract. m only records.

Patterns (L = 256, tanh scale 1 unless said otherwise; axis 0 of a field is x):
  stripe_lam{8,16,32,64,128,256}   bands normal to x, active band of width lam/2
                                   chi = 1/2 [1 - tanh((|x mod lam - lam/2| - lam/4)/w)]
  disc_R{4..64}                    active discs in a passive sea, chi = 1/2 [1 - tanh((r - R)/w)], r from the nearest
                                   centre of a square lattice of spacing s (64 for R <= 12, 128 for R <= 32, 256 above)
  hole_R{4..64}                    the same with chi -> 1 - chi: passive discs in an active sea
  stripe_lam256_amp{0p5,0p2}       the lam = 256 pattern at reduced contrast, chi = 1/2 + amp (chi_full - 1/2)
  uniform_chi{0,0p5,1}             no pattern

Base card: cases/20261022/cw_hill_defect_dense/L256/hn16_wp0p002_tc0p3_tm8_chi1_rep1 (the working point).
Start: Q, u, P of cases/20261125/cw_halfhalf/L256/init_frame.json (developed turbulence); chi replaced by the pattern,
m = .25. Changed keys: nsteps, nstart, ninfo, chi-freeze-steps, nvideo, init-frame, init-frame-phenotype, chi-static.
Output starts after SKIP tau_c (the state adjusting to the new pattern), then one light frame per tau_c.

The cards are tracked; the init frames (4.9 MB each) are not: they are derived from the manifest where the run happens.

  gen_cw_static_response.py cards  cases/20261202/cw_static_response --frame-root <dir the frames will be read from>
  gen_cw_static_response.py frames cases/20261202/cw_static_response <dir to write the frames to>
"""
import argparse
import json
from pathlib import Path
import re

import numpy as np

REPO = Path(__file__).resolve().parents[1]
CARD = REPO/'cases/20261022/cw_hill_defect_dense/L256/hn16_wp0p002_tc0p3_tm8_chi1_rep1/run.dat'
BASE = REPO/'cases/20261125/cw_halfhalf/L256/init_frame.json'
TC = 674.3290333006435
L = 256
SKIP = 30.
FIELDS = ('QQxx', 'QQyx', 'ux_mat', 'uy_mat', 'pressure', 'chi', 'm')
RADII = (4, 6, 8, 12, 16, 24, 32, 48, 64)


def spacing(R):
    return 64 if R <= 12 else 128 if R <= 32 else 256


def tok(v):
    return f'{v:g}'.replace('.', 'p')


def specs():
    out = {}
    for lam in (8, 16, 32, 64, 128, 256):
        out[f'stripe_lam{lam}'] = dict(kind='stripe', lam=lam, w=1., amp=.5)
    for R in RADII:
        out[f'disc_R{R}'] = dict(kind='disc', R=R, spacing=spacing(R), w=1., amp=.5)
        out[f'hole_R{R}'] = dict(kind='hole', R=R, spacing=spacing(R), w=1., amp=.5)
    for amp in (.25, .1):
        out[f'stripe_lam256_amp{tok(2*amp)}'] = dict(kind='stripe', lam=256, w=1., amp=amp)
    for c in (0., .5, 1.):
        out[f'uniform_chi{tok(c)}'] = dict(kind='uniform', chi=c)
    return out


def pattern(s):
    """chi(x, y) on the L x L grid, axis 0 = x."""
    if s['kind'] == 'uniform':
        return np.full((L, L), float(s['chi']))
    x = np.arange(L)
    if s['kind'] == 'stripe':
        d = np.abs(np.mod(x, s['lam']) - s['lam']/2)
        full = np.repeat((.5*(1 - np.tanh((d - s['lam']/4)/s['w'])))[:, None], L, axis=1)
    else:
        sp = s['spacing']
        a = np.mod(x + sp/2, sp) - sp/2                       # offset from the nearest lattice centre (centres at multiples of sp)
        r = np.hypot(a[:, None], a[None, :])
        full = .5*(1 - np.tanh((r - s['R'])/s['w']))
        if s['kind'] == 'hole':
            full = 1 - full
    return .5 + 2*s['amp']*(full - .5)


def describe(s):
    if s['kind'] == 'uniform':
        return f"no pattern, chi = {s['chi']:g} everywhere"
    c = '' if s['amp'] == .5 else f", contrast reduced to chi = {.5 - s['amp']:g} .. {.5 + s['amp']:g}"
    if s['kind'] == 'stripe':
        return f"bands normal to x, period {s['lam']}, active band {s['lam']//2} wide, tanh scale {s['w']:g}{c}"
    n = (L//s['spacing'])**2
    what = 'active discs in a passive sea' if s['kind'] == 'disc' else 'passive discs in an active sea'
    return f"{what}, radius {s['R']}, {n} disc{'s' if n > 1 else ''} on a square lattice of spacing {s['spacing']}, tanh scale {s['w']:g}{c}"


def replace(text, key, value):
    body, n = re.subn(rf'(?m)^{re.escape(key)}\s*=.*$', f'{key:<21}= {value}', text)
    assert n == 1, key
    return body


def cards(a):
    root = (REPO/a.study if not a.study.is_absolute() else a.study)/'L256'
    ninfo = 675                                               # one light frame per tau_c
    nstart = int(round(SKIP*TC/ninfo))*ninfo
    nsteps = nstart + int(round(a.tau_c*TC/ninfo))*ninfo
    text = CARD.read_text()
    base = '\n'.join(ln for ln in text.splitlines() if ln.strip() and not ln.startswith('#'))
    for k, v in (('nsteps', nsteps), ('nstart', nstart), ('ninfo', ninfo), ('chi-freeze-steps', 0), ('nvideo', 0)):
        base = replace(base, k, v)
    tag = '/'.join(a.study.parts[-2:])
    manifest = dict(study=str(a.study), nsteps=nsteps, nstart=nstart, ninfo=ninfo, tau_c=TC, base_frame=str(BASE.relative_to(REPO)),
                    frame_root=a.frame_root, cases={})
    only = set(a.only.split(',')) if a.only else None
    for name, s in specs().items():
        if only and name not in only:
            continue
        chi = pattern(s)
        d = root/name
        d.mkdir(parents=True, exist_ok=True)
        extra = {'init-frame': f'{a.frame_root}/{name}.json', 'init-frame-phenotype': 1, 'chi-static': 1}
        head = [f'# {tag}/{name}: turbulence over a FIXED activity pattern (chi-static = 1): {describe(s)}.',
                f'# Start: Q, u, P of {BASE.relative_to(REPO)}; chi replaced by the pattern, m = .25 (it only records). The init frame is written by',
                f'#   scripts/gen_cw_static_response.py frames {a.study} {a.frame_root}',
                f'# Base: {CARD.relative_to(REPO)}; changed: nsteps, nstart, ninfo, chi-freeze-steps, nvideo, init-frame, init-frame-phenotype, chi-static.',
                f'# {nsteps} steps; output from step {nstart} ({nstart/TC:.1f} tau_c) on, {(nsteps - nstart)/TC:.1f} tau_c, a light frame every {ninfo} steps (1 tau_c).']
        (d/'run.dat').write_text('\n'.join(head) + '\n' + base + '\n' + '\n'.join(f'{k:<21}= {v}' for k, v in extra.items()) + '\n')
        manifest['cases'][name] = dict(s, chi_min=float(chi.min()), chi_max=float(chi.max()), chi_mean=float(chi.mean()), active_share=float((chi > .5).mean()))
        print(f'{name:22s} chi {chi.min():.3f} .. {chi.max():.3f}, mean {chi.mean():.3f}')
    (root/'manifest.json').write_text(json.dumps(manifest, indent=1) + '\n')
    print(f"{len(manifest['cases'])} cases under {root}; {nsteps} steps each, output from {nstart}")


def frames(a):
    root = (REPO/a.study if not a.study.is_absolute() else a.study)/'L256'
    man = json.loads((root/'manifest.json').read_text())
    src = json.loads((REPO/man['base_frame']).read_text())['data']
    f = {k: np.asarray(src[k]['value'], float) for k in ('QQxx', 'QQyx', 'ux_mat', 'uy_mat', 'pressure')}
    assert all(v.size == L*L for v in f.values())
    a.dest.mkdir(parents=True, exist_ok=True)
    for name, s in man['cases'].items():
        chi = pattern(s)
        assert abs(chi.mean() - s['chi_mean']) < 1e-12, name
        g = dict(f, chi=chi.ravel(), m=np.full(L*L, .25))
        frame = {'id': 'frame', 'version': 1, 'data': {k: {'type': 'array(double)', 'value': g[k].tolist()} for k in FIELDS}}
        (a.dest/f'{name}.json').write_text(json.dumps(frame))
        print(f'{name}.json', flush=True)
    print(f"{len(man['cases'])} frames in {a.dest}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('cards')
    c.add_argument('study', type=Path)
    c.add_argument('--frame-root', required=True, help='absolute directory, as seen by the run, that holds <case>.json')
    c.add_argument('--tau-c', type=float, default=400., help='length of the recorded part')
    c.add_argument('--only', help='comma-separated case names (a smoke test)')
    c.set_defaults(fn=cards)
    f = sub.add_parser('frames')
    f.add_argument('study', type=Path)
    f.add_argument('dest', type=Path)
    f.set_defaults(fn=frames)
    a = ap.parse_args()
    a.fn(a)


if __name__ == '__main__':
    main()
