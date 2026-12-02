#!/usr/bin/env python3
"""Pressure over a FIXED activity pattern (cases/20261202/cw_static_response; scripts/gen_cw_static_response.py),
as a function of the signed distance d to the nearest active-passive boundary.

chi is static, so it is read from the first frame. "Active" is chi > 1/2; d > 0 inside the active region, d < 0
outside, |d| = Euclidean distance to the nearest cell of the other kind minus 1/2 (periodic). Bins of width 1.
P is the raw pressure of a frame minus its mean over the box.

Per case (cw_static_response.py <case_in> <case_out>)
  static_response.npz
    chi, d                      the pattern and the signed distance (LX x LY; d = nan with no boundary)
    edges, count                bin edges in d and cells per bin
    sum_P, sum_P2, sum_s, sum_up, sum_qnn   (frames, bins) sums over the cells of a bin of dP, dP^2, s(P) =
                                1/(1 + exp(-(P - pmem)/wp)) of the raw P, [P > pmem], and Q_nn = the director
                                component along the boundary normal (+ = normal to the boundary, - = along it)
    box_sd, box_up, box_s       per frame: sd of P over the box, share of P > pmem, mean s(P)
    map_P, map_sd, map_s        time averages at every cell: mean dP, sd of dP, mean s(P)
    t                           frame times in tau_c
  static_response.png         quick look: the pattern, the two maps and the two profiles

Collection (cw_static_response.py --collect <results_study_dir> --manifest <cases .../L256/manifest.json>)
  step_response, size_dependence, radial_profiles, maps (.png/.pdf), static_response.json
"""
import argparse
import json
from pathlib import Path

import numpy as np

TC = 674.3290333006435
NBLOCK = 4


def read_params(root):
    d = json.loads((root/'parameters.json').read_text())
    d = d.get('data', d)
    return {k: (v['value'] if isinstance(v, dict) and 'value' in v else v) for k, v in d.items()}


def frames(root):
    return sorted(root.glob('frame*.json'), key=lambda f: int(f.stem[5:]))


def load(f, LX, LY, keys=('pressure', 'QQxx', 'QQyx')):
    d = json.loads(f.read_text())['data']
    return {k: np.asarray(d[k]['value'], float).reshape(LX, LY) for k in keys}          # axis 0 is x


def signed_distance(chi):
    """d > 0 in chi > 1/2; periodic; nan if the box holds one kind only."""
    from scipy.ndimage import distance_transform_edt
    act = chi > .5
    if act.all() or (~act).all():
        return np.full(chi.shape, np.nan)
    LX, LY = chi.shape
    big = np.tile(act, (3, 3))
    din = distance_transform_edt(big)[LX:2*LX, LY:2*LY]          # active cell -> nearest passive cell
    dout = distance_transform_edt(~big)[LX:2*LX, LY:2*LY]
    return np.where(act, din - .5, -(dout - .5))


def normal_angle(chi):
    """cos 2phi, sin 2phi of the boundary normal, from the gradient of a smoothed pattern."""
    from scipy.ndimage import gaussian_filter
    c = gaussian_filter(chi, 2., mode='wrap')
    gx = .5*(np.roll(c, -1, 0) - np.roll(c, 1, 0)); gy = .5*(np.roll(c, -1, 1) - np.roll(c, 1, 1))
    g2 = gx*gx + gy*gy
    ok = g2 > 1e-24
    c2 = np.where(ok, (gx*gx - gy*gy)/np.where(ok, g2, 1), 0.); s2 = np.where(ok, 2*gx*gy/np.where(ok, g2, 1), 0.)
    return c2, s2


def reduce_case(src, out):
    p = read_params(src)
    LX, LY = int(p['LX']), int(p['LY'])
    pmem, wp = float(p['pmem']), float(p['wp'])
    fr = frames(src)
    assert fr, f'no frames in {src}'
    out.mkdir(parents=True, exist_ok=True)
    chi = load(fr[0], LX, LY, ('chi',))['chi']
    drift = float(np.abs(load(fr[-1], LX, LY, ('chi',))['chi'] - chi).max())
    d = signed_distance(chi)
    has = bool(np.isfinite(d).all())
    if has:
        D = int(np.ceil(np.abs(d).max()))
        edges = np.arange(-D, D + 1, dtype=float)
        idx = np.clip(np.floor(d).astype(int) + D, 0, 2*D - 1).ravel()
    else:
        edges = np.array([-1., 0.]); idx = np.zeros(LX*LY, int)
    nb = len(edges) - 1
    count = np.bincount(idx, minlength=nb)
    c2, s2 = normal_angle(chi)
    acc = {k: np.zeros((len(fr), nb), np.float64) for k in ('sum_P', 'sum_P2', 'sum_s', 'sum_up', 'sum_qnn')}
    box = {k: np.zeros(len(fr)) for k in ('box_sd', 'box_up', 'box_s')}
    m1 = np.zeros((LX, LY)); m2 = np.zeros((LX, LY)); ms = np.zeros((LX, LY))
    for i, f in enumerate(fr):
        q = load(f, LX, LY)
        P = q['pressure']; dP = P - P.mean()
        s = 1/(1 + np.exp(-np.clip((P - pmem)/wp, -60, 60)))
        up = (P > pmem).astype(float)
        qnn = q['QQxx']*c2 + q['QQyx']*s2
        for k, v in (('sum_P', dP), ('sum_P2', dP*dP), ('sum_s', s), ('sum_up', up), ('sum_qnn', qnn)):
            acc[k][i] = np.bincount(idx, weights=v.ravel(), minlength=nb)
        box['box_sd'][i], box['box_up'][i], box['box_s'][i] = dP.std(), up.mean(), s.mean()
        m1 += dP; m2 += dP*dP; ms += s
    n = len(fr)
    m1 /= n; ms /= n; sd = np.sqrt(np.maximum(m2/n - m1*m1, 0))
    t = np.array([int(f.stem[5:]) for f in fr])/TC
    np.savez_compressed(out/'static_response.npz', chi=chi.astype(np.float32), d=d.astype(np.float32), edges=edges, count=count, t=t,
                        map_P=m1.astype(np.float32), map_sd=sd.astype(np.float32), map_s=ms.astype(np.float32), chi_drift=drift,
                        pmem=pmem, wp=wp, zeta=float(p['zeta']), z0=float(p['zeta0_frac']), **acc, **box)
    quick_look(out, chi, m1, sd, edges, count, acc)
    print(f'{src.name}: {n} frames, {t[0]:.1f} .. {t[-1]:.1f} tau_c; chi {chi.min():.3f} .. {chi.max():.3f} (drift {drift:.1e}); '
          f'sd P {1e3*box["box_sd"].mean():.2f}e-3, share P > pmem {box["box_up"].mean():.3f}')


def profile(z, key='sum_P'):
    """Mean over cells and frames per bin, and its error from NBLOCK consecutive blocks of frames."""
    c = np.maximum(z['count'], 1)
    per = z[key]/c
    blocks = np.array([b.mean(0) for b in np.array_split(per, NBLOCK)])
    return per.mean(0), blocks.std(0, ddof=1)/np.sqrt(NBLOCK)


def sigma_profile(z):
    c = np.maximum(z['count'], 1)
    def sd(sl):
        return np.sqrt(np.maximum((z['sum_P2'][sl]/c).mean(0) - (z['sum_P'][sl]/c).mean(0)**2, 0))
    n = len(z['sum_P'])
    blocks = np.array([sd(b) for b in np.array_split(np.arange(n), NBLOCK)])
    return sd(slice(None)), blocks.std(0, ddof=1)/np.sqrt(NBLOCK)


def centres(z):
    return .5*(z['edges'][1:] + z['edges'][:-1])


def setup_plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12, 'xtick.direction': 'in', 'ytick.direction': 'in',
                         'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                         'figure.facecolor': 'white', 'savefig.facecolor': 'white', 'pdf.fonttype': 42})
    return plt


def quick_look(out, chi, mP, sd, edges, count, acc):
    plt = setup_plt()
    fig, ax = plt.subplots(1, 5, figsize=(21, 4.1))
    v = float(np.abs(mP).max())*1e3 or 1.
    for a, (M, kw, lab) in zip(ax[:3], ((chi, dict(cmap='coolwarm', vmin=0, vmax=1), 'χ (fixed)'),
                                        (1e3*mP, dict(cmap='RdBu_r', vmin=-v, vmax=v), 'time-averaged P − ⟨P⟩  (10⁻³)'),
                                        (1e3*sd, dict(cmap='magma'), 'σ_P  (10⁻³)'))):
        im = a.imshow(M.T, origin='lower', interpolation='nearest', **kw)
        a.set_xticks([]); a.set_yticks([]); a.set_title(lab, fontsize=12)
        fig.colorbar(im, ax=a, shrink=.8)
    if len(edges) > 2:
        z = dict(edges=edges, count=count, **acc)
        x = centres(z); ok = count > 0
        m, e = profile(z); s, es = sigma_profile(z)
        for a, y, err, lab in ((ax[3], m, e, 'mean P − ⟨P⟩  (10⁻³)'), (ax[4], s, es, 'σ_P  (10⁻³)')):
            a.fill_between(x[ok], 1e3*(y - err)[ok], 1e3*(y + err)[ok], color='k', alpha=.2, lw=0)
            a.plot(x[ok], 1e3*y[ok], 'k', lw=1.6)
            a.axvline(0, color='.6', lw=.8, ls=':')
            a.set(xlabel='signed distance to the boundary  (active > 0)', ylabel=lab)
        ax[3].axhline(0, color='.6', lw=.8, ls=':')
    else:
        ax[3].axis('off'); ax[4].axis('off')
    fig.tight_layout()
    fig.savefig(out/'static_response.png', dpi=130)
    plt.close(fig)


# ------------------------------------------------------------------ collection

def region_mean(z, lo, hi, key='sum_P'):
    """Cell-weighted mean of a profile over lo <= d < hi, and its block error; nan if the range is empty."""
    x = centres(z); sel = (x >= lo) & (x < hi) & (z['count'] > 0)
    if not sel.any():
        return np.nan, np.nan
    per = z[key][:, sel].sum(1)/z['count'][sel].sum()
    b = np.array([q.mean() for q in np.array_split(per, NBLOCK)])
    return float(per.mean()), float(b.std(ddof=1)/np.sqrt(NBLOCK))


def region_sigma(z, lo, hi):
    x = centres(z); sel = (x >= lo) & (x < hi) & (z['count'] > 0)
    if not sel.any():
        return np.nan
    c = z['count'][sel].sum()
    return float(np.sqrt(max(z['sum_P2'][:, sel].sum()/c/len(z['sum_P']) - (z['sum_P'][:, sel].sum()/c/len(z['sum_P']))**2, 0)))


def collect(res, manifest):
    plt = setup_plt()
    man = json.loads(manifest.read_text())['cases']
    Z, missing = {}, []
    for name in man:
        f = res/name/'static_response.npz'
        if f.exists():
            Z[name] = dict(np.load(f))
        else:
            missing.append(name)
    print(f'{len(Z)} cases read; missing: {missing or "none"}')
    S = dict(missing=missing, cases={})
    FAR = 12.                                                  # "far from the boundary": more than FAR cells away
    for name, z in Z.items():
        s = man[name]
        e = dict(spec=s, frames=int(len(z['t'])), box_sd=float(z['box_sd'].mean()), box_up=float(z['box_up'].mean()), box_s=float(z['box_s'].mean()),
                 chi_drift=float(z['chi_drift']))
        if s['kind'] != 'uniform':
            x = centres(z); ok = z['count'] > 0
            m, err = profile(z); sg, _ = sigma_profile(z); up, _ = profile(z, 'sum_up'); qn, _ = profile(z, 'sum_qnn')
            e.update(d=x[ok].tolist(), mean_P=m[ok].tolist(), err_P=err[ok].tolist(), sigma_P=sg[ok].tolist(), share_up=up[ok].tolist(), q_nn=qn[ok].tolist())
            ins, ins_e = region_mean(z, 0, np.inf); outs, outs_e = region_mean(z, -np.inf, 0)
            far_in, _ = region_mean(z, FAR, np.inf); far_out, far_out_e = region_mean(z, -np.inf, -FAR)
            e.update(P_active=ins, P_active_err=ins_e, P_passive=outs, P_passive_err=outs_e, P_active_far=far_in, P_passive_far=far_out,
                     contrast=ins - outs, contrast_err=float(np.hypot(ins_e, outs_e)),
                     sigma_active=region_sigma(z, 0, np.inf), sigma_passive=region_sigma(z, -np.inf, 0),
                     sigma_active_far=region_sigma(z, FAR, np.inf), sigma_passive_far=region_sigma(z, -np.inf, -FAR),
                     up_active=region_mean(z, 0, np.inf, 'sum_up')[0], up_passive=region_mean(z, -np.inf, 0, 'sum_up')[0],
                     s_active=region_mean(z, 0, np.inf, 'sum_s')[0], s_passive=region_mean(z, -np.inf, 0, 'sum_s')[0])
            dmax = x[ok].max(); dmin = x[ok].min()
            core = (-np.inf, dmin + 2) if s['kind'] == 'hole' else (dmax - 2, np.inf)      # the innermost 2 cells of the disc / band
            e.update(P_core=region_mean(z, *core)[0], sigma_core=region_sigma(z, *core),
                     P_sea=far_in if s['kind'] == 'hole' else far_out)                    # the surrounding phase, more than FAR cells away
        S['cases'][name] = e
    (res/'static_response.json').write_text(json.dumps(S, indent=1) + '\n')
    bulk = {c: S['cases'].get(f'uniform_chi{t}', {}).get('box_sd') for c, t in ((0., '0'), (.5, '0p5'), (1., '1'))}
    C_A, C_P, C_K = '#c0392b', '#2c6fbb', 'k'

    def save(fig, stem):
        for ext in ('png', 'pdf'):
            fig.savefig(res/f'{stem}.{ext}', dpi=200)
        plt.close(fig)

    def band(a, x, y, err, color, **kw):
        x, y, err = map(np.asarray, (x, y, err))
        a.fill_between(x, 1e3*(y - err), 1e3*(y + err), color=color, alpha=.2, lw=0)
        a.plot(x, 1e3*y, color=color, **kw)

    # 1. the step response: one straight boundary
    if 'stripe_lam256' in Z:
        e = S['cases']['stripe_lam256']
        x = np.array(e['d']); sel = np.abs(x) <= 40
        fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.6))
        for a in ax:
            a.axvspan(0, 40, color=C_A, alpha=.06, lw=0); a.axvspan(-40, 0, color=C_P, alpha=.06, lw=0)
        ref = .5*(e['P_active_far'] + e['P_passive_far'])
        band(ax[0], x[sel], np.array(e['mean_P'])[sel] - ref, np.array(e['err_P'])[sel], C_K, lw=1.8, label='measured')
        ax[0].axhline(0, color='.5', lw=.8, ls=':')
        ax[0].set(xlabel='distance to the boundary  (passive < 0 < active)', ylabel='mean P  (10⁻³)', xlim=(-40, 40))
        z = Z['stripe_lam256']; sg, sge = sigma_profile(z); xo = centres(z); so = np.abs(xo) <= 40
        band(ax[1], xo[so], sg[so], sge[so], C_K, lw=1.8, label='measured')
        if bulk[0.] and bulk[1.]:
            ax[1].plot([-40, 0, 0, 40], [1e3*bulk[0.], 1e3*bulk[0.], 1e3*bulk[1.], 1e3*bulk[1.]], color='.45', lw=1.3, ls='--', label='local: bulk value of each side')
        ax[1].set(xlabel='distance to the boundary', ylabel='σ_P  (10⁻³)', xlim=(-40, 40)); ax[1].legend(loc='upper left')
        for nm, col, lab in (('stripe_lam256', C_K, 'Δχ = 1'), ('stripe_lam256_amp0p5', '#7d3c98', 'Δχ = 0.5'), ('stripe_lam256_amp0p2', '#d68910', 'Δχ = 0.2')):
            if nm in S['cases']:
                q = S['cases'][nm]; xx = np.array(q['d']); ss = np.abs(xx) <= 40
                dchi = 2*q['spec']['amp']; r0 = .5*(q['P_active_far'] + q['P_passive_far'])
                band(ax[2], xx[ss], (np.array(q['mean_P'])[ss] - r0)/dchi, np.array(q['err_P'])[ss]/dchi, col, lw=1.5, label=lab)
        ax[2].axhline(0, color='.5', lw=.8, ls=':')
        ax[2].set(xlabel='distance to the boundary', ylabel='mean P / Δχ  (10⁻³)', xlim=(-40, 40)); ax[2].legend()
        fig.tight_layout(); save(fig, 'step_response')

    # 2. size dependence
    radii = sorted({s['R'] for s in man.values() if s['kind'] in ('disc', 'hole')})
    lams = sorted({s['lam'] for n_, s in man.items() if s['kind'] == 'stripe' and s['amp'] == .5})
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.6))
    for kind, col, lab in (('disc', C_A, 'active disc in a passive sea'), ('hole', C_P, 'passive disc in an active sea')):
        R = [r for r in radii if f'{kind}_R{r}' in S['cases']]
        if not R:
            continue
        E = [S['cases'][f'{kind}_R{r}'] for r in R]
        inner = 'P_active' if kind == 'disc' else 'P_passive'; sea = 'P_sea'
        err = [q['P_active_err' if kind == 'disc' else 'P_passive_err'] for q in E]
        ax[0].errorbar(R, [1e3*(q[inner] - q[sea]) for q in E], yerr=[1e3*v for v in err], color=col, marker='o', lw=1.6, capsize=2, label=lab + ': whole disc')
        ax[0].plot(R, [1e3*(q['P_core'] - q[sea]) for q in E], color=col, marker='s', mfc='w', lw=1.1, ls='--', label='centre (innermost 2 cells)')
        ax[1].plot(R, [1e3*q['sigma_core'] for q in E], color=col, marker='o', lw=1.6, label=lab + ': centre')
        ax[2].plot(R, [q['up_active' if kind == 'disc' else 'up_passive'] for q in E], color=col, marker='o', lw=1.6, label=lab)
    ax[0].axhline(0, color='.5', lw=.8, ls=':')
    ax[0].set(xscale='log', xlabel='disc radius R  (cells)', ylabel='mean P inside − far outside  (10⁻³)'); ax[0].legend(fontsize=9.5)
    for c, col in ((1., C_A), (0., C_P)):
        if bulk[c]:
            ax[1].axhline(1e3*bulk[c], color=col, lw=1.1, ls=':')
    ax[1].set(xscale='log', xlabel='disc radius R  (cells)', ylabel='σ_P at the centre of the disc  (10⁻³)'); ax[1].legend(fontsize=9.5)
    for c, t, col in ((1., '1', C_A), (0., '0', C_P)):
        q = S['cases'].get(f'uniform_chi{t}')
        if q:
            ax[2].axhline(q['box_up'], color=col, lw=1.1, ls=':')
    ax[2].set(xscale='log', xlabel='disc radius R  (cells)', ylabel='share of P > p_c inside the disc'); ax[2].legend(fontsize=9.5)
    fig.tight_layout(); save(fig, 'size_dependence')

    # 2b. bands: the same against the band width
    Ls = [l for l in lams if f'stripe_lam{l}' in S['cases']]
    if Ls:
        E = [S['cases'][f'stripe_lam{l}'] for l in Ls]; w = [l/2 for l in Ls]
        fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.6))
        ax[0].errorbar(w, [1e3*q['contrast'] for q in E], yerr=[1e3*q['contrast_err'] for q in E], color=C_K, marker='o', lw=1.6, capsize=2)
        ax[0].axhline(0, color='.5', lw=.8, ls=':')
        ax[0].set(xscale='log', xlabel='band width  (cells)', ylabel='mean P: active band − passive band  (10⁻³)')
        ax[1].plot(w, [1e3*q['sigma_active'] for q in E], color=C_A, marker='o', lw=1.6, label='active band')
        ax[1].plot(w, [1e3*q['sigma_passive'] for q in E], color=C_P, marker='o', lw=1.6, label='passive band')
        for c, col in ((1., C_A), (0., C_P)):
            if bulk[c]:
                ax[1].axhline(1e3*bulk[c], color=col, lw=1.1, ls=':')
        ax[1].set(xscale='log', xlabel='band width  (cells)', ylabel='σ_P in the band  (10⁻³)'); ax[1].legend()
        ax[2].plot(w, [q['up_active'] for q in E], color=C_A, marker='o', lw=1.6, label='active band')
        ax[2].plot(w, [q['up_passive'] for q in E], color=C_P, marker='o', lw=1.6, label='passive band')
        ax[2].set(xscale='log', xlabel='band width  (cells)', ylabel='share of P > p_c'); ax[2].legend()
        fig.tight_layout(); save(fig, 'band_width')

    # 3. profiles across the boundary for every radius
    fig, ax = plt.subplots(2, 2, figsize=(13, 9), sharex=True)
    cm = plt.get_cmap('viridis')
    for j, kind in enumerate(('disc', 'hole')):
        R = [r for r in radii if f'{kind}_R{r}' in S['cases']]
        for i, r in enumerate(R):
            q = S['cases'][f'{kind}_R{r}']; x = np.array(q['d']); sel = np.abs(x) <= 40
            col = cm(i/max(len(R) - 1, 1))
            sea = q['P_sea']
            ax[0, j].plot(x[sel], 1e3*(np.array(q['mean_P'])[sel] - sea), color=col, lw=1.5, label=f'R = {r}')
            ax[1, j].plot(x[sel], 1e3*np.array(q['sigma_P'])[sel], color=col, lw=1.5)
        ax[0, j].axhline(0, color='.5', lw=.8, ls=':')
        for a in ax[:, j]:
            a.axvline(0, color='.5', lw=.8, ls=':')
        ax[0, j].set_title('active discs in a passive sea' if kind == 'disc' else 'passive discs in an active sea', fontsize=12)
        ax[1, j].set_xlabel('distance to the boundary  (passive < 0 < active)')
        ax[0, j].legend(fontsize=9, ncol=2)
    ax[0, 0].set_ylabel('mean P − far sea  (10⁻³)'); ax[1, 0].set_ylabel('σ_P  (10⁻³)')
    fig.tight_layout(); save(fig, 'radial_profiles')

    # 4. time-averaged maps
    pick = [n_ for n_ in ('disc_R8', 'disc_R16', 'disc_R32', 'disc_R64', 'hole_R8', 'hole_R16', 'hole_R32', 'hole_R64') if n_ in Z]
    if pick:
        v = max(float(np.abs(Z[n_]['map_P'] - S['cases'][n_]['P_sea']).max()) for n_ in pick)*1e3*.6
        fig, ax = plt.subplots(2, 4, figsize=(17, 8.6))
        for a in ax.ravel():
            a.axis('off')
        for a, n_ in zip(ax.ravel(), pick):
            im = a.imshow(1e3*(Z[n_]['map_P'] - S['cases'][n_]['P_sea']).T, origin='lower', cmap='RdBu_r', vmin=-v, vmax=v, interpolation='nearest')
            a.contour(Z[n_]['chi'].T, levels=[.5], colors='k', linewidths=.6)
            a.set_title(('active disc' if n_.startswith('disc') else 'passive disc') + f", R = {man[n_]['R']}", fontsize=12)
        fig.colorbar(im, ax=ax, shrink=.6, label='time-averaged P − far sea  (10⁻³)')
        save(fig, 'maps')

    for name, e in S['cases'].items():
        if 'contrast' in e:
            print(f"{name:22s} P in active − passive {1e3*e['contrast']:+6.2f} ± {1e3*e['contrast_err']:.2f}  far {1e3*(e['P_active_far'] - e['P_passive_far']):+6.2f}  "
                  f"sd act/pas {1e3*e['sigma_active']:.1f}/{1e3*e['sigma_passive']:.1f}  up act/pas {e['up_active']:.3f}/{e['up_passive']:.3f}  ({e['frames']} frames)")
        else:
            print(f"{name:22s} sd {1e3*e['box_sd']:.1f}  up {e['box_up']:.3f}  ({e['frames']} frames)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case_in', type=Path, nargs='?')
    ap.add_argument('case_out', type=Path, nargs='?')
    ap.add_argument('--collect', type=Path, help='results dir holding <case>/static_response.npz')
    ap.add_argument('--manifest', type=Path)
    a = ap.parse_args()
    if a.collect:
        collect(a.collect, a.manifest)
    else:
        reduce_case(a.case_in, a.case_out)


if __name__ == '__main__':
    main()
