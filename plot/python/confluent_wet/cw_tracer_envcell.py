#!/usr/bin/env python3
"""The local single cell whose pressure is chosen by the phenotype AROUND it, and by how long it stays there.

The last check on a purely local stochastic cell. The cell carries m and chi,

    m' = (s(P) - m)/tau_m,   chi' = (h(m) - chi)/tau_chi,   P = Q_c(Phi(z)),

with z a standard-normal OU variable and Q_c the quantile function of the pressure measured in the nematic in class
c, so the one-point distribution of P in each class is exactly the measured one. What differs between the models is
what the class is, and what makes it change:

  own           c = the class of the cell's own chi; distributions measured by the tracer's own chi (the two-state
                model shown so far, here with the distributions of this very run)
  around        c = the class of the cell's own chi, but the distributions are those measured by the chi AROUND the
                tracer: "just use the neighbours' pressures". The cell takes its surroundings to be like itself.
  around_dwell  c = a surroundings state that is not the cell's: a semi-Markov process over the classes, each stay
                drawn from the stays measured along the tracers (and the next class from the measured transitions).
                "Impose the lasting times extracted from the nematic."
  around_real   c = the class sequences recorded along the tracers themselves (each cell follows one tracer's
                sequence from a random time, periodically continued): the same as around_dwell without the
                assumption that successive stays are independent.
In the last two the cell's own chi feeds back on nothing, so the two starts must agree; they are both run as a check
of convergence.

DIFFUSION CORRECTION (models with the suffix _c). None of the models above has the diffusion of m: the cell's memory
is as wide as its own pressure history makes it, wider than in the nematic. The corrected models let chi read a
narrowed memory, the same form as the mean-field single cell's closure,
    chi' = (h(m_eff) - chi)/tau_chi,   m_eff = mbar + (m - mbar)/sqrt(c),   mbar = the mean of m over the cells now,
with c = c_meas of this run: the variance (about the instantaneous mean over the tracers, last 500 tau_c) of the
memory integrated from the real pressure with no diffusion, over that of the model's own memory at the same tracers
-- the factor at which cw_tracer_drive.py evaluates its level T2. m itself evolves as before.

Measured along the tracers over the last 500 tau_c of the run:
  own       h(m_tracer) relaxed with tau_chi (the model's chi at the tracer, Dchi dropped)
  around    the 8 x 8 block mean of chi (video stream) interpolated at the tracer
  classes   two: split at .5; three: < .3, .3 .. .7, > .7 (the classes of the own-chi model)
  Q_c       quantiles of the raw P of the samples in class c; a class with fewer than 2000 samples takes the table
            of the nearest populated class
  tau_p     1/e time of the normal score of P within its class, over pairs of samples that are in the same class
            (classes with too few pairs take the pooled value)
  stays     runs of constant class of `around` at the video frames (every .5 tau_c); runs cut by the window's ends
            are kept at their observed length

Protocol as the nematic scans: active start (chi = 1) and passive start (chi = 0), preparation max(100, 10 tau_m)
tau_c with the chi reaction frozen, then 2000 tau_c; averages over the last max(500, 20 tau_m).

  cw_tracer_envcell.py <case_in> <case_out>           the four models at the run's own tau_m, with the run's own
                                                      statistics -> envcell.json, envcell_classes.npz
  cw_tracer_envcell.py <case_in> <out_dir> --grid     the run as the REFERENCE: its statistics at every tau_m of
                                                      the scan (and beyond) -> envcell_grid.json
  cw_tracer_envcell.py <results_root> <out.json> --collect <out_subdir>
"""
import os
for _v in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import argparse
import json
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.special import ndtr, ndtri
from scipy.stats import rankdata

from cw_mc_tm_scan import TC
from cw_tracer_drive import chi_path, h_of, load, memory_path, s_of

WINDOW = 500.                                   # tau_c
SCHEMES = {'two': (.5,), 'three': (.3, .7)}
ZG = np.linspace(-4.5, 4.5, 721)
MIN_CLASS = 2000
LAG_TC, LAG_STEP = 6., 2                        # correlation of the normal score: out to 6 tau_c, every 2 samples
CELLS, DT, OBS = 2048, .03, 2000.
M_START = {'active': .3301, 'passive': .0559}
GRID = (.3, 1., 2., 3.5, 5., 6., 7., 7.5, 8., 8.5, 9., 9.5, 10., 10.5, 11., 11.5, 12., 13., 14.5, 16., 18.,
        22., 26., 30., 40., 60., 100.)
MODELS = (('own', 'self', 'own'), ('around', 'self', 'around'), ('around_dwell', 'dwell', 'around'),
          ('around_real', 'real', 'around'))
CORRECTED = ('own', 'around_dwell', 'around_real')          # also run with the diffusion correction, as <name>_c


def e_time(a, dlag):
    k = np.flatnonzero(a < np.exp(-1))
    if len(k) == 0:
        return float(-dlag*(len(a) - 1)/np.log(min(max(a[-1], 1e-6), .999)))
    j = k[0]
    return float(dlag*(j - 1 + (a[j - 1] - np.exp(-1))/(a[j - 1] - a[j]))) if j else float(dlag)


def class_tables(P, lab, K, pmem, wp, dt, extra):
    """Quantile table, one-point numbers and correlation time of P in each class of the labelling lab."""
    Q = np.full((K, len(ZG)), np.nan)
    z = np.zeros(P.shape, np.float32)
    flat, Pf, zf = lab.reshape(-1), P.reshape(-1), z.reshape(-1)
    info = []
    for c in range(K):
        idx = np.flatnonzero(flat == c)
        e = dict(count=int(len(idx)), share=float(len(idx)/flat.size))
        if len(idx) >= MIN_CLASS:
            q = Pf[idx]
            Q[c] = np.quantile(q, ndtr(ZG))
            zf[idx] = ndtri((rankdata(q) - .5)/len(idx))
            e.update(mean=float(q.mean()), sigma=float(q.std()), up=float((q > pmem).mean()), s=float(s_of(q, pmem, wp).mean()),
                     **{k: float(v.reshape(-1)[idx].mean()) for k, v in extra.items()})
        info.append(e)
    lags = np.arange(0, int(LAG_TC/dt) + 1, LAG_STEP)
    num, cnt = np.zeros((len(lags), K)), np.zeros((len(lags), K))
    for i, k in enumerate(lags):
        la = lab[:len(lab) - k]
        same = la == lab[k:]
        num[i] = np.bincount(la[same], weights=(z[:len(z) - k]*z[k:])[same], minlength=K)
        cnt[i] = np.bincount(la[same], minlength=K)
    ok = np.array([e['count'] >= MIN_CLASS for e in info])
    pooled = num[:, ok].sum(1)/cnt[:, ok].sum(1)
    tau_pool = e_time(pooled/pooled[0], LAG_STEP*dt)
    tau = np.full(K, tau_pool)
    for c in range(K):
        if ok[c] and cnt[-1, c] >= MIN_CLASS:
            a = num[:, c]/cnt[:, c]
            tau[c] = e_time(a/a[0], LAG_STEP*dt)
            info[c]['tau_p'] = float(tau[c])
    src = [int(min(np.flatnonzero(ok), key=lambda j: abs(j - c))) for c in range(K)]      # nearest populated class
    return dict(Q=Q[src], tau=tau[src], filled_from=src, tau_pooled=float(tau_pool), classes=info)


def stays(seq, K, fdt):
    """Runs of constant class along each tracer (seq: frames x tracers); durations in tau_c."""
    pools = [[] for _ in range(K)]
    trans, cut = np.zeros((K, K)), np.zeros(K)
    n = len(seq)
    for col in seq.T:
        b = np.flatnonzero(np.diff(col)) + 1
        st, en = np.concatenate(([0], b)), np.concatenate((b, [n]))
        c, L = col[st], en - st
        for k in range(K):
            pools[k].append(L[c == k])
        np.add.at(trans, (c[:-1], c[1:]), 1)
        cut[c[0]] += 1
        if len(c) > 1:
            cut[c[-1]] += 1
    pools = [np.concatenate(q)*fdt for q in pools]
    occ = np.bincount(seq.reshape(-1), minlength=K)/seq.size
    row = trans.sum(1, keepdims=True)
    T = np.where(row > 0, trans/np.maximum(row, 1), np.eye(K))            # a class that is never left stays
    info = [dict(n=int(len(q)), occupancy=float(o), cut_share=float(cu/len(q)) if len(q) else None,
                 **(dict(mean=float(q.mean()), median=float(np.median(q)), p90=float(np.quantile(q, .9)), max=float(q.max())) if len(q) else {}))
            for q, o, cu in zip(pools, occ, cut)]
    return dict(pools=pools, trans=T, occ=occ, info=info)


def measure(root):
    p, t, P, mtr, field = load(root)
    tm, tchi, mc, pmem, wp, hn = (float(p[k]) for k in ('tau_m', 'tau_chi', 'mc', 'pmem', 'wp', 'h_n'))
    freeze, nsteps, stride, LX = int(p['chi_freeze_steps']), int(p['nsteps']), int(p['video_stride']), int(p['LX'])
    dts = float(t[1] - t[0]); dt = dts/TC; N = P.shape[1]
    own = chi_path(h_of(mtr, mc, hn), float(p['chi0']), dts/tchi, int(np.ceil(freeze/dts)))
    tt = (t - freeze)/TC; obs = (nsteps - freeze)/TC
    sel = np.flatnonzero((tt >= obs - WINDOW) & (tt <= obs))
    nb = LX//stride
    video = np.fromfile(root/'video_chi.u8', np.uint8)
    nf = min(len(video)//(nb*nb), len(field)); video = video[:nf*nb*nb].reshape(nf, nb, nb)
    tv = field['t'][:nf]; dv = float(tv[1] - tv[0])
    xy = np.memmap(root/'tracer.f32', np.float32, 'r').reshape(-1, N, 4)
    fr = np.flatnonzero((tv >= t[sel[0]] - 2*dv) & (tv <= t[sel[-1]] + 2*dv) & (tv <= t[-1]))
    env_f = np.empty((len(fr), N))
    for k, f in enumerate(fr):
        pos = np.asarray(xy[int(round(tv[f]/dts)), :, 2:4], float)
        env_f[k] = map_coordinates(video[f]/255., [pos[:, 0]/stride - .5, pos[:, 1]/stride - .5], order=1, mode='grid-wrap')
    u = (t[sel] - tv[fr[0]])/dv; i0 = np.clip(np.floor(u).astype(int), 0, len(fr) - 2); w = (u - i0)[:, None]
    env = (1 - w)*env_f[i0] + w*env_f[i0 + 1]
    inside = (tv[fr] >= t[sel[0]]) & (tv[fr] <= t[sel[-1]])
    mpath = memory_path(P, mtr[0], dts/tm, pmem, wp)        # memory from the real pressure alone, no diffusion
    dev = lambda a: a - a.mean(1, keepdims=True)
    v_path, v_tr = float(np.mean(dev(mpath[sel])**2)), float(np.mean(dev(mtr[sel])**2))
    Pw, own = P[sel], own[sel]
    ftt = (field['t'] - freeze)/TC; ftail = (ftt >= obs - WINDOW) & (ftt <= obs)
    D = dict(case=root.name, tm=tm/TC, tchi=tchi/TC, mc=mc, pmem=pmem, wp=wp, hn=hn, chi0=float(p['chi0']), sample_tc=dt, frame_tc=dv/TC,
             n_tracer=int(N), window_tc=WINDOW, field_chi=float(field['chi_mean'][ftail].mean()), field_chi_std=float(field['chi_std'][ftail].mean()),
             own_mean=float(own.mean()), around_mean=float(env.mean()), corr_own_around=float(np.corrcoef(own.ravel(), env.ravel())[0, 1]) if own.std() > 0 and env.std() > 0 else None,
             P_mean=float(Pw.mean()), sigma_P=float(Pw.std()), var_m_path=v_path, var_m_tracer=v_tr, c_meas=v_path/v_tr, schemes={})
    extra = dict(own=own, around=env)
    for name, edges in SCHEMES.items():
        K = len(edges) + 1
        seq = np.digitize(env_f[inside], edges)
        D['schemes'][name] = dict(edges=list(edges), own=class_tables(Pw, np.digitize(own, edges), K, pmem, wp, dt, extra),
                                  around=class_tables(Pw, np.digitize(env, edges), K, pmem, wp, dt, extra),
                                  stays=stays(seq, K, dv/TC), seq=seq.astype(np.uint8))
    return D


def simulate(job):
    tm, tchi, mc, pmem, wp, hn = (job[k] for k in ('tm', 'tchi', 'mc', 'pmem', 'wp', 'hn'))
    edges, Q, tau, kind, N, obs, start = (job[k] for k in ('edges', 'Q', 'tau', 'kind', 'cells', 'obs', 'start'))
    shrink = job.get('shrink')                              # c of the diffusion correction, or None
    rng = np.random.default_rng(job['seed'])
    K = len(edges) + 1
    chi = np.full(N, 1. if start == 'active' else 0.); m = np.full(N, M_START[start])
    z = rng.standard_normal(N)
    prep = max(100., 10*tm); total = prep + obs; tail = min(obs, max(500., 20*tm)); tail0 = total - tail
    em, ec = np.exp(-DT/tm), np.exp(-DT/tchi)
    dec = np.exp(-DT/tau); amp = np.sqrt(1 - dec*dec)
    if kind == 'dwell':
        pools, occ = job['pools'], job['occ']
        cum = np.cumsum(job['trans'], 1)[:, :-1]
        cls = rng.choice(K, N, p=occ/occ.sum())
        left = np.empty(N)
        for c in range(K):
            s_ = np.flatnonzero(cls == c)
            left[s_] = rng.random(len(s_))*rng.choice(pools[c], len(s_)) if len(s_) else 0.
    elif kind == 'real':
        seq, fdt = job['seq'], job['frame_tc']
        tr = rng.permutation(N) % seq.shape[1]; off = rng.integers(0, len(seq), N); f_prev = -1
    acc = np.zeros(4); half = np.zeros(2); nhalf = np.zeros(2); nacc = 0; switches = 0
    own_share, cls_share = np.zeros(K), np.zeros(K)
    act_prev = chi > .5
    series = []
    nstep = int(round(total/DT)); every = int(round(10./DT))
    P = np.empty(N)
    for i in range(nstep):
        t = i*DT
        own_cls = np.digitize(chi, edges)
        if kind == 'self':
            cls = own_cls
        elif kind == 'dwell':
            left -= DT
            j = np.flatnonzero(left <= 0)
            if len(j):
                new = (rng.random(len(j))[:, None] >= cum[cls[j]]).sum(1)
                cls[j] = new
                for c in np.unique(new):
                    s_ = j[new == c]
                    left[s_] = rng.choice(pools[c], len(s_))
        else:
            f = int(t/fdt)
            if f != f_prev:
                cls = seq[(off + f) % len(seq), tr].astype(np.intp); f_prev = f
        z = z*dec[cls] + amp[cls]*rng.standard_normal(N)
        for c in range(K):
            s_ = cls == c
            P[s_] = np.interp(z[s_], ZG, Q[c])
        s = s_of(P, pmem, wp)
        m = s + (m - s)*em
        if t >= prep:
            if shrink:
                mb = m.mean()
                h = h_of(mb + (m - mb)/np.sqrt(shrink), mc, hn)
            else:
                h = h_of(m, mc, hn)
            chi = h + (chi - h)*ec
        act = chi > .5
        if t >= tail0:
            x = chi.mean()
            acc += (x, np.mean(chi*chi), m.mean(), s.mean()); nacc += 1
            k = int(t - tail0 >= .5*tail); half[k] += x; nhalf[k] += 1
            switches += int((act != act_prev).sum())
            own_share += np.bincount(own_cls, minlength=K)/N; cls_share += np.bincount(cls, minlength=K)/N
        act_prev = act
        if i % every == 0:
            series.append(float(chi.mean()))
    x, x2 = acc[0]/nacc, acc[1]/nacc
    return dict(model=job['model'], scheme=job['scheme'], tau_m=tm, start=start, chi=float(x), m=float(acc[2]/nacc), s=float(acc[3]/nacc),
                B=float((x2 - x*x)/(x*(1 - x))) if 0 < x < 1 else None, own_class_share=(own_share/nacc).tolist(),
                pressure_class_share=(cls_share/nacc).tolist(), switch_rate=float(switches/N/tail),
                half_drift=float(half[1]/nhalf[1] - half[0]/nhalf[0]), series=np.round(series, 4).tolist())


def jobs(D, tms, cells, obs):
    out = []
    for sch, edges in SCHEMES.items():
        S = D['schemes'][sch]
        for model, kind, src in MODELS:
            base = dict(model=model, scheme=sch, kind=kind, edges=np.array(edges), Q=S[src]['Q'], tau=S[src]['tau'], cells=cells, obs=obs,
                        **{k: D[k] for k in ('tchi', 'mc', 'pmem', 'wp', 'hn')})
            if kind == 'dwell':
                base.update(pools=S['stays']['pools'], trans=S['stays']['trans'], occ=S['stays']['occ'])
            elif kind == 'real':
                base.update(seq=S['seq'], frame_tc=D['frame_tc'])
            for name, c in ((model, None),) + (((model + '_c', D['c_meas']),) if model in CORRECTED else ()):
                for tm in tms:
                    for start in ('active', 'passive'):
                        out.append(dict(base, model=name, shrink=c, tm=float(tm), start=start, seed=[20261208, len(out)]))
    return out


def run_case(root, out, grid, cells, obs):
    D = measure(root)
    tms = GRID if grid else (D['tm'],)
    ncpu = int(os.environ.get('SLURM_CPUS_PER_TASK', 0)) or os.cpu_count()
    todo = jobs(D, tms, cells, obs)
    with Pool(min(ncpu, len(todo))) as pool:
        runs = pool.map(simulate, todo, chunksize=1)
    out.mkdir(parents=True, exist_ok=True)
    tabs = dict(zg=ZG)
    row = {k: v for k, v in D.items() if k != 'schemes'}
    row.update(reference=bool(grid), cells=cells, dt=DT, obs_tc=obs, schemes={}, runs=runs)
    for sch, S in D['schemes'].items():
        row['schemes'][sch] = dict(edges=S['edges'], stays=S['stays']['info'], transitions=S['stays']['trans'].tolist(),
                                   **{src: {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in S[src].items() if k != 'Q'} for src in ('own', 'around')})
        tabs.update({f'{sch}_Q_own': S['own']['Q'], f'{sch}_Q_around': S['around']['Q'],
                     **{f'{sch}_stays_{c}': q.astype(np.float32) for c, q in enumerate(S['stays']['pools'])}})
    np.savez_compressed(out/('envcell_grid_classes.npz' if grid else 'envcell_classes.npz'), **tabs)
    (out/('envcell_grid.json' if grid else 'envcell.json')).write_text(json.dumps(row, indent=1, allow_nan=False) + '\n')
    print(f"{D['case']}: field <chi> {D['field_chi']:.3f}, tracers' own {D['own_mean']:.3f}, around {D['around_mean']:.3f}, c_meas {D['c_meas']:.2f}")
    for sch in SCHEMES:
        S = row['schemes'][sch]
        print(f"  {sch}: stays (tau_c) " + ', '.join(f"class {c}: occupancy {e['occupancy']:.3f}, mean {e.get('mean', float('nan')):.2f}, n {e['n']}" for c, e in enumerate(S['stays']))
              + '; tau_p around ' + '/'.join(f'{x:.2f}' for x in S['around']['tau']))
        for tm in tms:
            line = f'    tau_m {tm:6.2f} '
            for model in dict.fromkeys(r['model'] for r in runs):
                a, b = (next(r for r in runs if r['scheme'] == sch and r['model'] == model and r['tau_m'] == float(tm) and r['start'] == st) for st in ('active', 'passive'))
                line += f"  {model} {a['chi']:.3f}/{b['chi']:.3f}"
            print(line)


def collect(results_root, out, sub):
    rows = []
    for f in sorted(results_root.glob(f'**/{sub}/envcell.json')):
        r = json.loads(f.read_text())
        for x in r['runs']:
            x.pop('series', None)
        rows.append(r)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rows, indent=1) + '\n')
    print(f'{len(rows)} cases -> {out}')


if __name__ == '__main__':
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument('src', type=Path)
    q.add_argument('out', type=Path)
    q.add_argument('--grid', action='store_true')
    q.add_argument('--collect', metavar='OUT_SUBDIR')
    q.add_argument('--cells', type=int, default=CELLS)
    q.add_argument('--obs', type=float, default=OBS)
    a = q.parse_args()
    if a.collect:
        collect(a.src, a.out, a.collect)
    else:
        run_case(a.src, a.out, a.grid, a.cells, a.obs)
