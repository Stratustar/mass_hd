#!/usr/bin/env python3
"""Hill-law tau_m scans in two families, 3 seeds, at mc = 0.2287 (L256).

  nscan     Hill exponent n = 4, 8, 16, 32, 64 (wp = 0.002, tau_chi = 0.3 tau_c), plus the step
            limit h-n = 0, wp = 0 as the same-grid reference: does the bifurcation curve approach
            the step-law result as n grows?
  tchiscan  tau_chi = 1, 3, 10, 30 tau_c at n = 16 (tau_chi = 0.3 tau_c is the nscan n = 16
            member and is not duplicated): does it approach the single-cell curve as tau_chi grows?
  nwscan    n and wp together, wp = 0.032/n: (4, .008), (8, .004), (32, .001), (64, .0005).
            With wp held at .002 the nscan converged in n (32 ~ 64) but its passive branch stayed
            at tau_m ~ 10 against 8.5 for the step limit: a fixed wp is a fixed absolute width,
            ~0.17 sigma_P in the passive phase, and it lifts the passive threshold statistic f by
            ~12 %. (16, .002) and the step limit are the nscan members and are not duplicated.
  dscan     diffusion: Dm = Dchi = .00166667/den, den = 3, 10, 30, 100, at n = 16, wp = .002,
            tau_chi = 0.3 tau_c; tau_m = 2, 8, 12, 18, 30 tau_c, 2 seeds, a full frame every
            ~250 tau_c for spatial spectra. den = 1 is run only at tau_m = 30: at 2-18 it is the
            nscan n = 16 member (same seeds; output cadence does not change the dynamics).
            Small D cannot blow up (explicit diffusion has only an upper bound); the question is
            resolution -- the Taylor scale of chi and m is ~2 cells at den = 1 and scales as
            sqrt(D) -- and how the bifurcation moves, since Dm sets the memory width.
  tchifill  (a) tau_chi = 1.5, 2, 2.5 tau_c at n = 16, full tau_m grid, both uniform starts, 3 seeds:
            the bifurcation topology flips between tau_chi = 1 (passive branch emerges) and 3
            (active branch emerges), and the onset is latest at the flip. (b) a third start,
            'patch' (chi-config = binary-noise, correlation length 7.02, exactly half chi = 1 with
            m = .3301 and half chi = 0 with m = .0559), for tau_chi = .3, 1, 1.5, 2, 2.5, 3, 10, 30
            at tau_m = 9 ... 13, 3 seeds: is there a third attractor (a heterogeneous mixed state)
            next to the two uniform branches? The patch pattern is stirred during the preparation
            (only the chi reaction is frozen), so at release it is an intermediate, mixed start.
  dense     defect dynamics: four rep1 cases of the scans re-run with the same seeds and cards,
            only the output changed -- a full frame every 135 steps (0.2 tau_c) in the last 60 tau_c
            (nstart), nothing before (nstart also gates response.csv and the video, so these runs
            have no reducer). tau_chi = .3, 3, 30 at tau_m = 8 (active start) and tau_chi = .3 at
            tau_m = 10.5 (passive start, the textured passive branch).
  dense12   the same dense re-run (same seeds and cards, a full frame every 135 steps in the last 60 tau_c) for a
            representative 4 x 3 set: tau_chi = 1, 3, 30; tau_m = 1 (far from the transition), the critical
            tau_m (9, 9, 8: the last tau_m where both starts still share one state) and tau_m = 11 on the
            active branch (active start) and on the passive branch (passive start). tau_chi = 30, tau_m = 8
            is already in `dense`, so this family has 11 cases.
  dense10   one more dense re-run card of the same kind: tau_chi = 10, tau_m = 8, active start (between the
            tau_chi = 3 and 30 members of `dense`).
  bifvideo  bifurcation videos for the step model (h-n = 0, wp = 0, tau_chi = 0.3 tau_c): the rep1
            cases tau_m = 7, 7.5 (one state) and 9 (two states), both uniform starts, re-run with
            the same seeds and cards, only the output changed -- a full frame every 674 steps
            (1 tau_c) from the START of the observation (nstart = preparation) for 400 tau_c, and
            nsteps cut to preparation + 400 tau_c. The trajectory up to that step is the scan's.
  bifvideo_tc10  the same for tau_chi = 10 tau_c (n = 16, wp = .002, the tchiscan member): tau_m = 7, 7.5
            (one state; the active start decays over ~300-400 tau_c because tau_chi is slow) and
            9.5, 10 (two states), both starts, rep1, 400 tau_c of frames every tau_c.
  openloop  causality control for the defect / interface coupling: the dense cases tau_chi = .3 and 3
            at tau_m = 8 (active start) with OPEN LOOP -- m and chi evolve as usual but the activity
            is held at zeta-open = zeta (z0 + (1 - z0) chi_bar) and chi is not fed back, so defects
            cannot be steered by the chi pattern and any defect-chi correlation is painted by the
            defects. chi_bar = the closed-loop tail mean (3 seeds): .550 (tau_chi .3), .391 (tau_chi 3).
            500 tau_c observation, a full frame every 0.2 tau_c in the last 60 tau_c; tau_chi = .3 at
            rep 1, 2 and tau_chi = 3 at rep 1.
  mc022     the mirror of the working point: mc = 0.22, .007 BELOW the single-cell switch line
            mc* = .227 (the working point .2287 sits .002 above it), so the mean field's near-critical
            monostable state rises into ACTIVE (.80 at tau_m = 8, .92 at 10) and the passive branch
            emerges (bistable from tau_m = 11). tau_chi = .3, 1, 2, 3, 10, 30 tau_c, tau_m = 4 ... 16,
            both uniform starts, 2 seeds. Does texture still push active (texture = active bias) or
            now towards passive (texture = pull towards coexistence, away from the mean-field branch)?
  tracerscan  the tau_m scans again WITH the in-code Lagrangian tracers on (ntracer = 45 steps = 1/15 tau_c,
            tracer-count = 1024 = a 32 x 32 start grid; tracer.f32 holds P, m, x, y along each path for the whole
            run): mc = .2287 at tau_chi = .3, 1, 3, 10, 30 tau_c on the full tau_m grid, and mc = .22 at
            tau_chi = .3, 3, 30 on the mc022 grid, both uniform starts, rep1 only. Cards and seeds are those of
            nscan (n = 16) / tchiscan / mc022 rep1; only ntracer and tracer-count differ, and the tracers are
            passive, so the fields follow the same trajectory. The pressure histories drive the single cell
            (memory and phenotype integrated along the real P(t) instead of the OU pressure).
  tracer_open  the uniform-activity control of tracerscan: for tau_chi = .3, 3, 30 (mc = .2287, full tau_m grid, both
            starts, rep1) the same card with OPEN LOOP -- the activity held at zeta-open = zeta (z0 + (1 - z0) chi_bar),
            chi_bar = the closed-loop tail mean of the SAME tracerscan case (closed_loop_chi.json in the campaign
            dir), m and chi evolving but not fed back -- and the same tracers. 1000 tau_c of observation (no
            bistability or slow escape in open loop). Its P(t) is the real pressure of the turbulence at the same
            mean activity WITHOUT the chi pattern acting on the flow: the middle rung between the OU pressure and
            the adaptive run's pressure.

  tracer_dscan  the diffusion of m and of chi changed SEPARATELY, with the tracers of tracerscan on: is the gap
            between the single cell driven by the real pressure histories and the nematic made by diffusion?
            tau_chi = .3, mc = .2287, tau_m = 2, 5, 8, 12, 18, both uniform starts, rep 1. Members: Dm = D0/3, 3 D0,
            10 D0 (Dchi = D0); Dchi = D0/3, 3 D0, 10 D0 (Dm = D0); Dm = Dchi = 3 D0. D0 = .00166667; the D0
            reference is the tracerscan member hn16_wp0p002_tc0p3 (same seeds, same card but for Dm / Dchi).
            The October dscan (both divided, no tracers) found D0/3 already under-resolved, so the scan goes up.

  tracer_dsync  Dm and Dchi changed TOGETHER, with the tracers on: how the nematic moves relative to a single cell
            without diffusion as D goes from large to small. tau_chi = .3, mc = .2287, both uniform starts, rep 1.
            Dm = Dchi = D0/3, 10 D0, 30 D0 at tau_m = .3, 1, 2, 3.5, 5, 6, 7, 8, 9, 10, 12, 14.5, 18; and 3 D0 at
            the eight of these that tracer_dscan (member Dm3_Dc3: tau_m = 2, 5, 8, 12, 18) does not have. The D0
            member is tracerscan's hn16_wp0p002_tc0p3. D0/3 is at the edge of resolution (October dscan).

  tracer_dfine  Dm and Dchi changed separately in FINE steps around D0, tracers on, tau_chi = .3, mc = .2287, rep 1.
            Dm alone (Dchi = D0), for where the transition sits: Dm/D0 = 1/2, 2/3, 3/2, 2 on a window of tau_m around
            the expected transition, both starts, and the tau_m that tracer_dscan lacks at 1/3 (13, 14.5, 16) and 3
            (6, 7). Dchi alone (Dm = D0), for <chi> BEFORE the transition: Dchi/D0 = 1/2, 2, 5 at tau_m = 1, 2, 3.5,
            5, 6 (active start only: one state there) and 7, 8, 9 (both starts), and the tau_m that tracer_dscan
            lacks at 1/3, 3, 10. D0 is tracerscan's hn16_wp0p002_tc0p3.

  tracer_long  tracerscan's member hn16_wp0p002_tc0p3 (mc = .2287, tau_chi = .3, D0, tracers on, rep 1, both starts)
            continued past its last tau_m = 18: tau_m = 20, 22, 24, 26, 28, 30. For figures that follow the single
            cells to tau_m = 30, where the mean field without diffusion correction has its own transition (23-24).

  tracer_dfine_chi  the Dchi-alone members of tracer_dfine continued THROUGH the transition, both starts: Dchi/D0 =
            1/2, 2, 5 at tau_m = 10, 11, 12, 13, 14.5, 16, 18, and 1/3, 3, 10 at 10, 11, 13, 14.5, 16 (12 and 18 are
            in tracer_dscan). With tracer_dfine this gives each Dchi the range tau_m = 1 .. 18.

Every card is the 20261013/cw_hill_tm_scan card (hill law, beta = 0, Dm = Dchi = .00166667,
z0 = .3, pmem = .016838) with only these set: tau-m, the preparation (chi reaction frozen for
max(100, 10 tau_m) tau_c) and nsteps (+ 2000 tau_c observation), the start, the seeds, h-n, wp,
tau-chi, and the OUTPUT (video-stride 8, a full frame every ~500 tau_c) -- output settings do not
touch the dynamics. Exact full-field means are still written every 337 steps (0.5 tau_c).

  gen_cw_hill_family_scan.py nscan    cases/20261015/cw_hill_nscan
  gen_cw_hill_family_scan.py tchiscan cases/20261015/cw_hill_tchiscan
  gen_cw_hill_family_scan.py nwscan   cases/20261016/cw_hill_nwscan
  gen_cw_hill_family_scan.py dscan    cases/20261016/cw_hill_dscan
  gen_cw_hill_family_scan.py tchifill cases/20261019/cw_hill_tchifill
  gen_cw_hill_family_scan.py dense    cases/20261022/cw_hill_defect_dense
  gen_cw_hill_family_scan.py dense12  cases/20261118/cw_hill_defect_dense12
  gen_cw_hill_family_scan.py dense10  cases/20261202/cw_hill_defect_dense10
  gen_cw_hill_family_scan.py bifvideo cases/20261022/cw_hill_bifurcation_video
  gen_cw_hill_family_scan.py openloop cases/20261029/cw_hill_defect_openloop
  gen_cw_hill_family_scan.py mc022    cases/20261029/cw_hill_mc022
  gen_cw_hill_family_scan.py bifvideo_tc10 cases/20261022/cw_hill_bifurcation_video_tc10
  gen_cw_hill_family_scan.py tracerscan cases/20261118/cw_hill_tracerscan
  gen_cw_hill_family_scan.py tracer_open cases/20261124/cw_hill_tracer_open
  gen_cw_hill_family_scan.py tracer_dscan cases/20261209/cw_hill_tracer_dscan
  gen_cw_hill_family_scan.py tracer_dsync cases/20261211/cw_hill_tracer_dsync
  gen_cw_hill_family_scan.py tracer_dfine cases/20261216/cw_hill_tracer_dfine
  gen_cw_hill_family_scan.py tracer_long cases/20261216/cw_hill_tracer_long
  gen_cw_hill_family_scan.py tracer_dfine_chi cases/20261216/cw_hill_tracer_dfine_chi
"""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

TC = 674.3290333006435
TM = (0.3, 1, 2, 3.5, 5, 6, 7, 7.5, 8, 8.5, 9, 9.5, 10, 10.5, 11, 11.5, 12, 13, 14.5, 16, 18)
OBS = 1348658                          # round(2000 tau_c), as every previous L256 scan
NINFO = 337165                         # full frame every ~500 tau_c (was 67400)
REPS = (1, 2, 3)                       # seed 190900+k, chi-seed 200900+k (rep1 = earlier scans)
STARTS = {'1': '0.3301', '0': '0.0559'}   # chi0 -> m0 (active / passive uniform start)
TM_PATCH = (9, 9.5, 10, 10.5, 11, 11.5, 12, 13)
TM_MC022 = (4, 6, 7, 8, 9, 10, 10.5, 11, 11.5, 12, 13, 14, 16)
TM_DSYNC = (0.3, 1, 2, 3.5, 5, 6, 7, 8, 9, 10, 12, 14.5, 18)
# 'patch': the binary-noise start of 20260913/cw_pmem_pulse in the hill convention (chi = 1 active).
PATCH = (('chi-config', 'binary-noise'), ('chi0', '0.5'), ('m0', '0.193'), ('chi-length', '7.02'))
PATCH_PHASES = (('chi-lo', '0'), ('chi-hi', '1'), ('m-lo', '0.0559'), ('m-hi', '0.3301'))
BASE = 'cases/20261013/cw_hill_tm_scan/L256/mc0p2287_hn16_wp0p002_b0_tm8p684210526_chi1_rep1/run.dat'
FAMILIES = {
    'nscan': [dict(hn=n, wp=.002, tc=.3) for n in (4, 8, 16, 32, 64)] + [dict(hn=0, wp=0, tc=.3)],
    'tchiscan': [dict(hn=16, wp=.002, tc=tc) for tc in (1, 3, 10, 30)],
    'nwscan': [dict(hn=n, wp=.032/n, tc=.3) for n in (4, 8, 32, 64)],
    'dscan': [dict(hn=16, wp=.002, tc=.3, den=1, tm=(30,), reps=(1, 2), ninfo=168582)] +
             [dict(hn=16, wp=.002, tc=.3, den=d, tm=(2, 8, 12, 18, 30), reps=(1, 2), ninfo=168582)
              for d in (3, 10, 30, 100)],
    'dense': [dict(hn=16, wp=.002, tc=tc, tm=(tm,), starts=(st,), reps=(1,), ninfo=135, window_tc=60)
              for tc, tm, st in ((.3, 8, '1'), (3, 8, '1'), (30, 8, '1'), (.3, 10.5, '0'))],
    'dense12': [dict(hn=16, wp=.002, tc=tc, tm=(tm,), starts=(st,), reps=(1,), ninfo=135, window_tc=60)
                for tc, tm, st in ((1, 1, '1'), (1, 9, '1'), (1, 11, '1'), (1, 11, '0'), (3, 1, '1'), (3, 9, '1'), (3, 11, '1'),
                                   (3, 11, '0'), (30, 1, '1'), (30, 11, '1'), (30, 11, '0'))],
    'dense10': [dict(hn=16, wp=.002, tc=10, tm=(8,), starts=('1',), reps=(1,), ninfo=135, window_tc=60)],
    'bifvideo': [dict(hn=0, wp=0, tc=.3, tm=(7, 7.5, 9), starts=('1', '0'), reps=(1,), ninfo=674,
                      obs_tc=400, start_window=True)],
    'bifvideo_tc10': [dict(hn=16, wp=.002, tc=10, tm=(7, 7.5, 9.5, 10), starts=('1', '0'), reps=(1,), ninfo=674,
                           obs_tc=400, start_window=True)],
    'openloop': [dict(hn=16, wp=.002, tc=tc, tm=(8,), starts=('1',), reps=reps, ninfo=135, window_tc=60, obs_tc=500,
                      zopen=z) for tc, reps, z in ((.3, (1, 2), '0.0456667'), (3, (1,), '0.0382467'))],
    'mc022': [dict(hn=16, wp=.002, tc=tc, mc=.22, tm=TM_MC022, reps=(1, 2)) for tc in (.3, 1, 2, 3, 10, 30)],
    'tracerscan': [dict(hn=16, wp=.002, tc=tc, reps=(1,), tracer=(45, 1024)) for tc in (.3, 1, 3, 10, 30)] +
                  [dict(hn=16, wp=.002, tc=tc, mc=.22, tm=TM_MC022, reps=(1,), tracer=(45, 1024)) for tc in (.3, 3, 30)],
    'tracer_open': [dict(hn=16, wp=.002, tc=tc, reps=(1,), tracer=(45, 1024), obs_tc=1000, zopen_table='closed_loop_chi.json')
                    for tc in (.3, 3, 30)],
    'tracer_dscan': [dict(hn=16, wp=.002, tc=.3, tm=(2, 5, 8, 12, 18), reps=(1,), tracer=(45, 1024), dm=dm, dc=dc)
                     for dm, dc in ((1/3, None), (3, None), (10, None), (None, 1/3), (None, 3), (None, 10), (3, 3))],
    'tracer_dsync': [dict(hn=16, wp=.002, tc=.3, tm=TM_DSYNC, reps=(1,), tracer=(45, 1024), dm=d, dc=d) for d in (1/3, 10, 30)] +
                    [dict(hn=16, wp=.002, tc=.3, tm=tuple(t for t in TM_DSYNC if t not in (2, 5, 8, 12, 18)), reps=(1,),
                          tracer=(45, 1024), dm=3, dc=3)],
    'tracer_dfine': [dict(hn=16, wp=.002, tc=.3, tm=tm, reps=(1,), tracer=(45, 1024), dm=dm) for dm, tm in (
                         (1/3, (13, 14.5, 16)), (1/2, (9, 10, 11, 12, 13, 14.5, 16, 18)), (2/3, (8, 9, 10, 11, 12, 13, 14.5, 16)),
                         (3/2, (6, 7, 8, 9, 10, 11, 12)), (2, (5, 6, 7, 8, 9, 10, 11)), (3, (6, 7)))] +
                    [dict(hn=16, wp=.002, tc=.3, tm=tm, reps=(1,), tracer=(45, 1024), dc=dc, **st)
                     for dc, lo, hi in ((1/2, (1, 2, 3.5, 5, 6), (7, 8, 9)), (2, (1, 2, 3.5, 5, 6), (7, 8, 9)), (5, (1, 2, 3.5, 5, 6), (7, 8, 9)),
                                        (1/3, (1, 3.5, 6), (7, 9)), (3, (1, 3.5, 6), (7, 9)), (10, (1, 3.5, 6), (7, 9)))
                     for tm, st in ((lo, dict(starts=('1',))), (hi, {}))],
    'tracer_dfine_chi': [dict(hn=16, wp=.002, tc=.3, tm=tm, reps=(1,), tracer=(45, 1024), dc=dc) for dc, tm in (
                             (1/2, (10, 11, 12, 13, 14.5, 16, 18)), (2, (10, 11, 12, 13, 14.5, 16, 18)), (5, (10, 11, 12, 13, 14.5, 16, 18)),
                             (1/3, (10, 11, 13, 14.5, 16)), (3, (10, 11, 13, 14.5, 16)), (10, (10, 11, 13, 14.5, 16)))],
    'tracer_long': [dict(hn=16, wp=.002, tc=.3, tm=(20, 22, 24, 26, 28, 30), reps=(1,), tracer=(45, 1024))],
    'tchifill': [dict(hn=16, wp=.002, tc=tc) for tc in (1.5, 2, 2.5)] +
                [dict(hn=16, wp=.002, tc=tc, tm=TM_PATCH, starts=('patch',))
                 for tc in (.3, 1, 1.5, 2, 2.5, 3, 10, 30)],
}
DBIO = 0.00166667
ZETA, Z0 = 0.06666667, 0.3             # the base card's zeta and zeta0-frac


def digest(data):
    return hashlib.sha256(data).hexdigest()


def parameters(text):
    return dict(tuple(x.strip() for x in line.split('=', 1))
                for line in text.splitlines() if line.strip() and not line.lstrip().startswith('#'))


def token(x):
    return f'{x:g}'.replace('.', 'p')


def replace(text, key, value):
    body, n = re.subn(rf'(?m)^{re.escape(key)}\s*=.*$', f'{key:<21}= {value}', text)
    assert n == 1, key
    return body


def generate(family, out):
    repo = Path(__file__).resolve().parents[1]
    out = out.resolve()
    campaign = out.relative_to(repo/'cases').as_posix()
    base = (repo/BASE).read_text()
    base_body = 'model' + base.split('\nmodel', 1)[1]
    b = parameters(base_body)
    assert b['switch-model'] == 'hill' and b['beta'] == '0' and b['Dm'] == b['Dchi'] == '0.00166667'
    rows, pending = [], []
    for mem in FAMILIES[family]:
        member = f'hn{token(mem["hn"])}_wp{token(mem["wp"])}_tc{token(mem["tc"])}'
        mc = mem.get('mc', .2287)
        if 'mc' in mem:
            member = f'mc{token(mc)}_' + member
        den, ninfo = mem.get('den'), mem.get('ninfo', NINFO)
        if den is not None:
            member += f'_D1o{den}'
            dval = f'{DBIO/den:.6g}'
        split = 'dm' in mem or 'dc' in mem                  # Dm and Dchi as separate multiples of D0
        if split:
            def ftok(x):                                   # 3 -> '3', 1/3 -> '1o3', 2/3 -> '2o3', 1.5 -> '3o2'
                fr = Fraction(x).limit_denominator(12)
                return f'{fr.numerator}' if fr.denominator == 1 else f'{fr.numerator}o{fr.denominator}'
            member += ''.join(f'_{name}{ftok(x)}' for name, x in (('Dm', mem.get('dm')), ('Dc', mem.get('dc'))) if x is not None)
            dmv, dcv = (f'{DBIO*(x or 1):.6g}' for x in (mem.get('dm'), mem.get('dc')))
        table = json.loads((out/mem['zopen_table']).read_text())['chi'] if 'zopen_table' in mem else None
        closed = member                                  # the closed-loop case this open-loop member mirrors
        if 'zopen' in mem:
            member += f'_open{token(float(mem["zopen"]))}'
        if table is not None:
            member += '_open'
        tau_chi = '202.3' if mem['tc'] == .3 else f'{mem["tc"]*TC:.13g}'
        obs = round(mem['obs_tc']*TC) if 'obs_tc' in mem else OBS
        for g in mem.get('tm', TM):
            prep = round(max(100., 10*g)*TC)
            for start in mem.get('starts', tuple(STARTS)):
                init = PATCH if start == 'patch' else (('chi0', start), ('m0', STARTS[start]))
                for k in mem.get('reps', REPS):
                    text = base_body
                    zopen = mem.get('zopen')
                    if table is not None:
                        chibar = table[f'{closed}_tm{token(g)}_chi{start}_rep{k}']
                        zopen = f'{ZETA*(Z0 + (1 - Z0)*chibar):.7g}'
                    if start == 'patch':
                        text, n = re.subn(r'(?m)^(chi-length\s*=.*\n)', lambda m: m.group(1) + ''.join(
                            f'{key:<21}= {value}\n' for key, value in PATCH_PHASES), text)
                        assert n == 1
                    if zopen is not None:
                        text, n = re.subn(r'(?m)^(zeta0-frac\s*=.*\n)', lambda m: m.group(1) + ''.join(
                            f'{key:<21}= {value}\n' for key, value in (('open-loop', 1), ('zeta-open', zopen))), text)
                        assert n == 1
                    for key, value in (('tau-m', f'{g*TC:.13g}'), ('chi-freeze-steps', prep),
                                       ('nsteps', prep + obs)) + init + (
                                       ('seed', 190900 + k), ('chi-seed', 200900 + k),
                                       ('h-n', mem['hn']), ('wp', mem['wp']), ('tau-chi', tau_chi),
                                       ('video-stride', 8), ('ninfo', ninfo)) + (
                                       (('mc', mc),) if 'mc' in mem else ()) + (
                                       (('ntracer', mem['tracer'][0]), ('tracer-count', mem['tracer'][1]))
                                       if 'tracer' in mem else ()) + (
                                       (('Dm', dval), ('Dchi', dval)) if den is not None else ()) + (
                                       (('Dm', dmv), ('Dchi', dcv)) if split else ()) + (
                                       (('nstart', prep + obs - round(mem['window_tc']*TC)),)
                                       if 'window_tc' in mem else
                                       (('nstart', prep),) if mem.get('start_window') else ()):
                        text = replace(text, key, value)
                    label = ('patch (binary-noise, chi-length 7.02, half chi=1/m=.3301, half chi=0/m=.0559)'
                             if start == 'patch' else f'chi={start}')
                    header = (f'# {campaign}: hill law, {member}, tau_m/tau_c={g!r}, start {label}, rep{k}.\n'
                              f'# h-n={mem["hn"]} (0 = step), wp={mem["wp"]} (0 = step), tau_chi={tau_chi} steps; '
                              + (f'beta=0, Dm=Dchi={dval} (= .00166667/{den}), mc=.2287, pmem=.016838, z0=.3.\n'
                                 if den is not None else
                                 f'beta=0, Dm={dmv}, Dchi={dcv} (D0 = .00166667), mc=.2287, pmem=.016838, z0=.3.\n' if split else
                                 f'beta=0, Dm=Dchi=.00166667, mc={mc:g}, pmem=.016838, z0=.3.\n'.replace('mc=0.', 'mc=.'))
                              + f'# Prepare {prep} steps (max(100,10 tau_m) tau_c, chi reaction frozen), observe {obs} '
                              + (f'steps ({mem["obs_tc"]} tau_c, cut short). Output from nstart = {prep} (observation start): '
                                 f'full frame every {ninfo} steps; no video/response before.\n'
                                 if mem.get('start_window') else
                                 f'steps ({round(obs/TC)} tau_c). Video stride 8, full frame every ~{round(ninfo/TC)} tau_c.\n'
                                 if 'window_tc' not in mem else
                                 f'steps ({round(obs/TC)} tau_c). Output only from nstart = nsteps - {round(mem["window_tc"]*TC)} '
                                 f'({mem["window_tc"]} tau_c): full frame every {ninfo} steps; no video/response before.\n'))
                    if 'tracer' in mem:
                        header += (f'# TRACERS: {mem["tracer"][1]} Lagrangian tracers sampled every {mem["tracer"][0]} steps '
                                   f'({mem["tracer"][0]/TC:.4f} tau_c) -> tracer.f32 [P, m, x, y]; passive, the fields are unchanged.\n')
                    if zopen is not None:
                        header += (f'# OPEN LOOP: activity held at zeta-open = {zopen} = zeta (z0 + (1 - z0) chi_bar), '
                                   + (f'chi_bar = {chibar} (closed-loop tail mean of the same tracerscan case), ' if table is not None else '')
                                   + 'chi not fed back into the stress.\n')
                    text = header + text
                    a = parameters(text)
                    changed = {key for key in a if a[key] != b.get(key)}
                    assert changed <= {'tau-m', 'chi-freeze-steps', 'nsteps', 'chi0', 'm0', 'seed',
                                       'chi-seed', 'h-n', 'wp', 'tau-chi', 'video-stride', 'ninfo',
                                       'Dm', 'Dchi', 'nstart', 'open-loop', 'zeta-open', 'mc', 'ntracer', 'tracer-count'} | ({'chi-config', 'chi-length', 'chi-lo', 'chi-hi',
                                                         'm-lo', 'm-hi'} if start == 'patch' else set()), changed
                    assert math.isclose(float(a['tau-m'])/TC, g, rel_tol=1e-11)
                    case = f'L256/{member}_tm{token(g)}_chi{start}_rep{k}'
                    rows.append({'case': case, 'member': member, 'h_n': mem['hn'], 'wp': mem['wp'],
                                 'tau_chi_over_tc': mem['tc'], 'tau_chi_steps': float(tau_chi),
                                 **({'D_divisor': den, 'Dm': float(dval), 'Dchi': float(dval)} if den is not None else {}),
                                 **({'Dm': float(dmv), 'Dchi': float(dcv), 'Dm_over_D0': mem.get('dm') or 1, 'Dchi_over_D0': mem.get('dc') or 1} if split else {}),
                                 'L': 256, 'mc': mc, 'tm_over_tc': g, 'initialization': start,
                                 'chi0': .5 if start == 'patch' else float(start), 'replicate': k, 'seed': 190900 + k,
                                 'chi_seed': 200900 + k, 'preparation_steps': prep, 'nsteps': prep + obs,
                                 **({'open_loop': 1, 'zeta_open': float(zopen)} if zopen is not None else {}),
                                 **({'closed_loop_chi': chibar} if table is not None else {}),
                                 'run_dat_sha256': digest(text.encode())})
                    pending.append((out/case/'run.dat', text))
    commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=repo, text=True).strip()
    names = subprocess.check_output(['git', 'ls-files', 'src', 'Makefile'], cwd=repo, text=True).splitlines()
    hashes = {n: digest(subprocess.check_output(['git', 'show', f':{n}'], cwd=repo)) for n in names}
    manifest = {
        'campaign': campaign, 'family': family, 'tau_c_reference': TC, 'base_card': BASE,
        'base_card_sha256': digest((repo/BASE).read_bytes()), 'source_base_commit': commit,
        'simulator_source_sha256': hashes, 'tm_grid': list(TM), 'replicates': list(REPS),
        'members': FAMILIES[family],
        'initializations': list(dict.fromkeys(s for mem in FAMILIES[family] for s in mem.get('starts', tuple(STARTS)))),
        'fixed': {'L': 256, 'mc': FAMILIES[family][0].get('mc', 0.2287), 'pmem': 0.016838, 'zeta0_frac': 0.3, 'beta': 0,
                  'Dm': 0.00166667, 'Dchi': 0.00166667},
        'convention': 'switch-model=hill: chi=1 ACTIVE; chi0=1 active start (m0=.3301), chi0=0 passive (m0=.0559)'
                      + ('; patch = chi-config binary-noise, chi-length 7.02, chi-lo/hi 0/1, m-lo/hi .0559/.3301.'
                         if family == 'tchifill' else '.'),
        'protocol': 'Preparation max(100,10 tau_m) tau_c with chi reaction frozen; observe 2000 tau_c; '
                    'terminal window max(500, 20 tau_m) tau_c (reducer).',
        'shared_member_note': {'tchiscan': 'tau_chi = 0.3 tau_c at n = 16 is the nscan member hn16_wp0p002_tc0p3',
                               'nwscan': '(n, wp) = (16, .002) and the step limit are the nscan members '
                                         'hn16_wp0p002_tc0p3 and hn0_wp0_tc0p3',
                               'dscan': 'den = 1 at tau_m = 2, 8, 12, 18 is the nscan member hn16_wp0p002_tc0p3 '
                                        '(rep 1-2)',
                               'tracer_dfine': 'Dm = Dchi = D0 is the tracerscan member hn16_wp0p002_tc0p3 (rep 1) of '
                                               'cases/20261118/cw_hill_tracerscan; Dm or Dchi = D0/3, 3 D0, 10 D0 at tau_m = 2, 5, 8, 12, '
                                               '18 are members of cases/20261209/cw_hill_tracer_dscan',
                               'tracer_dsync': 'Dm = Dchi = D0 is the tracerscan member hn16_wp0p002_tc0p3 (rep 1) of '
                                               'cases/20261118/cw_hill_tracerscan; Dm = Dchi = 3 D0 at tau_m = 2, 5, 8, 12, 18 '
                                               'is the member Dm3_Dc3 of cases/20261209/cw_hill_tracer_dscan',
                               'tracer_dscan': 'Dm = Dchi = D0 is the tracerscan member hn16_wp0p002_tc0p3 (rep 1) of '
                                               'cases/20261118/cw_hill_tracerscan'}.get(family, ''),
        'output': {'video_stride': 8, 'nvideo': 337, 'ninfo': NINFO, 'frame_light': 1},
        'cases': rows}
    pending.append((out/'manifest.json', json.dumps(manifest, indent=1) + '\n'))
    for path, body in pending:
        if path.exists() and path.read_text() != body:
            raise FileExistsError(f'Refusing to replace differing file: {path}')
    for path, body in pending:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(body)
    assert {p.resolve() for p in out.rglob('*.dat')} == {(out/r['case']/'run.dat').resolve() for r in rows}
    print(json.dumps({'campaign': campaign, 'cases': len(rows),
                      'members': [r for r in sorted({r['member'] for r in rows})]}))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('family', choices=tuple(FAMILIES))
    p.add_argument('out', type=Path)
    a = p.parse_args()
    generate(a.family, a.out)
