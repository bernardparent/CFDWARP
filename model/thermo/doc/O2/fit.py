#!/usr/bin/env python3
"""O2 splines from bolsigminus_runs.txt.

  python3 fit.py [-j N]                        fits the five splines -> splines.c
  python3 fit.py EoverN|Te|mueN|zetav|Le [-j N]    fits one spline, prints its error, writes nothing

-j N: number of worker processes (default 10, or the number of cores if fewer).  The starts of
every fit run in parallel in these workers, and the five fits share them.  The knots do not
depend on N.  The settings and errors of each fit are written to splines.c, in the comment
above its routine.

The knot counts, windows, pins and seeds below are the ones chosen when the splines were made
(knot-count scans on the forum, topic 2055); here they are fixed, so make refits the same splines
from the runs without repeating the scans.

The spline error is computed in one place, error() below, which plots.py also calls: the error
fit.py prints, the one in the comment above each routine of splines.c, the lower panels of the
figures and the maximum errors in report.pdf are therefore the same numbers.  It is the relative
error 100 (spline / run - 1), in per cent, of the spline with its printed 7-digit knots, at every
bolsigminus run in the window of the fit."""
import os, sys, textwrap
import numpy as np
from scipy.interpolate import PchipInterpolator
import eimpact_fit as ef
import eimpact_bolsig as eb

TEMAX = 1.0e7            # top of every table, K
NK_LE, SEED_LE = 14, 7    # Le: knots and seed (environment NK_Le, SEED_Le override them, for scans)
NAMES = ('EoverN', 'Te', 'mueN', 'zetav', 'Le')


def runs():
    M = np.loadtxt('bolsigminus_runs.txt')
    r = dict(zip(['EN', 'Te', 'eps', 'muN', 'DN', 'zetav', 'Le', 'A30'], M.T))
    r['i0'] = int(np.flatnonzero(np.diff(r['Te']) > 0)[0])   # last row of the zero-field plateau
    return r


def top(x, f, xm):
    """x increasing: cut at x = xm, with a last point (xm, pchip of the runs) when the runs pass xm
    (the deck runs past Te = 1e7 K; the tables end there)"""
    k = int(np.searchsorted(x, xm))
    if k < len(x):
        fm = float(PchipInterpolator(x[:k + 1], f[:k + 1])(xm))
        x, f = np.r_[x[:k], xm], np.r_[f[:k], fm]
    return x, f


def increasing(x, f):
    o = np.argsort(x, kind='stable'); x, f = x[o], f[o]
    m = np.r_[True, np.diff(x) > 0]
    return x[m], f[m]


def error(name, lx, lf):
    """Error of a spline against the runs in the window of its fit.
    lx, lf: knots (ln x, ln f, CFDWARP units: K, V m2, 1/m/V/s, W m3), as printed in splines.c.
    Returns (x, y, e): abscissa and value of each run in the window (CFDWARP units) and the
    spline error there, 100 (spline / run - 1) in per cent.  Only runs count: neither the
    interpolated end points some fits add nor the dense reference."""
    r = runs(); s = slice(r['i0'], None)
    c = r['Te'] <= TEMAX                    # the runs up to Te = 1e7 K, the top of every table
    for q in ('Te', 'EN', 'muN', 'zetav', 'Le'):
        r[q] = np.where(c, r[q], np.nan)
    Te, EN = r['Te'][s], r['EN'][s] * eb.TD
    if name == 'EoverN':          # runs from Te = 310 K
        k = Te >= 310.0; x, y = Te[k], EN[k]
    elif name == 'Te':            # all runs above the plateau, from its last row
        k = np.isfinite(Te); x, y = EN[k], Te[k]
    elif name == 'mueN':
        k = np.isfinite(Te); x, y = Te[k], r['muN'][s][k]
    elif name == 'zetav':         # runs above 300 K
        k = np.isfinite(r['zetav']) & (r['Te'] > 300.0); x, y = r['Te'][k], r['zetav'][k]
    elif name == 'Le':            # runs from Te = 310 K, as E/N(Te)
        k = Te >= 310.0; x, y = Te[k], r['Le'][s][k]
    else:
        raise SystemExit('unknown spline ' + name)
    lx, lf = np.asarray(lx, float), np.asarray(lf, float)
    return x, y, 100.0 * (np.exp(ef.monospline(lx, lf, np.log(x))) / y - 1.0)


def maxerror(name, lx, lf):
    """largest |error()|, in per cent"""
    return np.abs(error(name, lx, lf)[2]).max()


def fit_one(name, pool=None):
    r = runs(); s = slice(r['i0'], None)
    lTe, lEN = np.log(r['Te'][s]), np.log(r['EN'][s] * eb.TD)
    if name == 'EoverN':          # ln Te -> ln E/N (V m2), from Te = 310 K, last value at the top run
        x, f = increasing(lTe, lEN)
        k = np.exp(x) >= 310.0; x, f = top(x[k], f[k], np.log(TEMAX))
        xd, fd = ef.refgrid(x, f, 4001)
        xk, fk, _ = ef.fit_pinned(xd, fd, 11, None, ef.sig(f[-1])[0], ntrial=8, seed=7, pool=pool)
        info = {'knots': 11, 'window': 'Te >= 310 K', 'pins': 'last value = top run', 'seed': 7}
    elif name == 'Te':            # ln E/N -> ln Te, first value = zero-field Te, last = top run
        x, f = increasing(lEN, lTe)
        xt, ft = increasing(lTe, lEN)           # E/N where Te = 1e7 K
        x, f = top(x, f, float(PchipInterpolator(xt, ft)(np.log(TEMAX))))
        xd, fd = ef.refgrid(x, f, 4001)
        xk, fk, _ = ef.fit_pinned(xd, fd, 10, ef.sig(np.log(r['Te'][0]))[0], ef.sig(f[-1])[0],
                                  ntrial=8, seed=7, pool=pool)
        info = {'knots': 10, 'window': 'all runs above the plateau',
                'pins': 'first value = zero-field Te, last value = top run', 'seed': 7}
    elif name == 'mueN':          # ln Te -> ln mue*N, first value = zero-field mobility
        x, f = increasing(lTe, np.log(r['muN'][s]))
        x, f = top(x, f, np.log(TEMAX))
        xd, fd = ef.refgrid(x, f, 4001)
        xk, fk, _ = ef.fit_pinned(xd, fd, 9, ef.sig(np.log(r['muN'][0]))[0], None, ntrial=8, seed=7, pool=pool)
        info = {'knots': 9, 'window': 'all runs above the plateau',
                'pins': 'first value = zero-field mobility', 'seed': 7}
    elif name == 'zetav':         # ln Te -> ln zetav, 300 K .. 1e7 K, 3 % relative or 0.01 absolute
        ok = np.isfinite(r['zetav'])
        Te, Z = r['Te'][ok], r['zetav'][ok]
        u = np.r_[True, np.diff(Te) > 0]; Te, Z = Te[u], Z[u]
        z300 = np.exp(np.interp(np.log(300.0), np.log(Te), np.log(Z)))
        m = Te > 300.0
        T, Z = np.r_[300.0, Te[m]], np.r_[z300, Z[m]]
        ref = PchipInterpolator(np.log(T), np.log(Z))
        xd = np.unique(np.r_[np.linspace(np.log(300.0), np.log(TEMAX), 4001), np.log(T[T <= TEMAX])])
        fd = ref(xd); z = np.exp(fd)
        RTOL, ATOL = 0.03, 0.01
        xk, fk, obj = ef.fit(xd, fd, 13, ntrial=12, seed=7, dxmin=0.02,
                             W=np.maximum(1 / RTOL, z / ATOL), fcap=0.0, pool=pool)
        S = np.exp(ef.monospline(xk, fk, xd))
        info = {'knots': 13, 'window': '300 K to 1e7 K', 'seed': 7,
                'objective': 'max(|dln|/%g, |dzetav|/%g)' % (RTOL, ATOL),
                'max abs error': '%.5f' % np.abs(S - z).max(), 'max zetav': '%.5f' % S.max()}
    elif name == 'Le':            # ln Te -> ln Le (W m3), from Te = 310 K, top of the table at Te = 1e7 K
        k = r['Te'][s] >= 310.0
        x, f = increasing(lTe[k], np.log(r['Le'][s][k]))
        x, f = top(x, f, np.log(TEMAX))
        nk, seed = int(os.environ.get('NK_Le', NK_LE)), int(os.environ.get('SEED_Le', SEED_LE))
        xd, fd = ef.refgrid(x, f, 6001)
        xk, fk, _ = ef.fit(xd, fd, nk, ntrial=12, seed=seed, dxmin=0.005, pool=pool)
        info = {'knots': nk, 'window': 'Te >= 310 K to 1e7 K', 'seed': seed}
    else:
        raise SystemExit('unknown spline ' + name)
    # error of the printed values against the runs (error(), as in report.pdf), and between the
    # runs against the dense reference the fit was scored on (pchip through the runs)
    xs = np.array([float(ef.fmt7(a)) for a in xk]); fs = np.array([float(ef.fmt7(a)) for a in fk])
    xe, _, e = error(name, xs, fs)
    info['max error (%)'] = '%.2f' % np.abs(e).max()
    info['runs'] = len(xe)
    info['max error between runs, vs pchip (%)'] = '%.2f' % (
        100.0 * np.abs(np.exp(ef.monospline(xs, fs, xd) - fd) - 1.0).max())
    print('fit.py %-6s %2d knots, max error %s %% (%d runs)' % (name, len(xk), info['max error (%)'], len(xe)))
    return [ef.fmt7(a) for a in xk], [ef.fmt7(a) for a in fk], info


# --------------------------------------------- C routines
DATA = ['/* Data in log-log coordinates */']
SPEC = {
    'EoverN': dict(func='_EoverN_from_Te_O2', arg='Te', xname='Te_data', fname='EoverN_data',
                   xunit='log K', funit='log Vm^2', comment=DATA),
    'Te': dict(func='_Te_from_EoverN_O2', arg='EoverN', xname='EoverN_data', fname='Te_data',
               xunit='log Vm^2', funit='log K', comment=DATA),
    'zetav': dict(func='_zetav_from_Te_O2', arg='Te', xname='Te_control', fname='zetav_control',
                  xunit='log K', funit='log zetav', comment=DATA),
    'Le': dict(func='_Le_from_Te_O2', arg='Te', xname='Te_control', fname='Le_control',
               xunit='log K', funit='log W m^3', comment=[
                   '/* O2 electron inelastic energy loss rate coefficient, net of superelastic collisions:',
                   '   Le = sum over every inelastic process (rotation, vibration, electronic excitation,',
                   '   ionization; not attachment) of its net energy loss coefficient, in W m^3, versus',
                   '   Te = (2/3) eps_mean e/kB, from bolsigminus at Tgas = Texc = 300 K.  Energy loss rate',
                   '   per unit volume = Ne N_O2 Le, of which the fraction zetav (_zetav_from_Te_O2, same',
                   '   runs, same denominator) goes to vibration.  Below Te = 310 K, Le is held at its',
                   '   310 K value, as is E/N in _EoverN_from_Te_O2 (Le tends to 0 as Te -> Tgas).  */',
                   '/* Data in natural log-log coordinates */']),
    'mueN': dict(func='_mueN_O2', arg='Te', xname='Te_control',
                 fname='mueN_control', xunit='log K', funit='log m^-1 V^-1 s^-1', comment=[
                     '/* Data in log-log coordinates.  Obtained with bolsigminus (BOLSIG+ 07/2024),',
                     '   two-term, temporal growth, Tgas = Texc = 300 K, Morgan LXCat O2 set with its',
                     '   vibrational excitations replaced by v=0->w (w = 1..41): Laporta from 2 eV up,',
                     '   the Morgan v=1..4 cross sections below 2 eV (Laporta is 4 to 7 times larger',
                     '   there and fails the drift-tube data), plus a CAR-equivalent rotational block',
                     '   built from the CAR parameters of the set (B = 1.78e-4 eV, Q = 1.8 e a0^2): one',
                     '   two-way excitation of energy loss sqrt(4 B k Tgas) = 4.2903e-3 eV and flat',
                     '   cross section 3.0473e-20 m2, so that its net loss equals the CAR drag',
                     '   4 B sigma0; nothing fitted.  Runs from 10628 Td up (Te >= 1.46e6 K) are',
                     '   failed runs (error code 1, runaway) kept to reach Te = 1e7 K; 200-point',
                     '   automatic energy grid.  The cross sections end at 100 eV (ionization',
                     '   1000 eV), so above Te = 3e5 K the result depends on how the solver',
                     '   extrapolates them.',
                     '   Te = (2/3)*<eps>[eV]*e/kB.  First control value pinned to the thermal',
                     '   (zero-field) mobility. */']),
}
WHERE = {'EoverN': 'model/thermo/_generic/electronimpact.c', 'Te': 'model/thermo/_generic/electronimpact.c',
         'zetav': 'model/thermo/_generic/electronimpact.c', 'Le': 'model/thermo/_generic/electronimpact.c',
         'mueN': 'model/share/transport_share.c'}


def emit(S):
    """S: {name: (x strings, f strings, info)} -> splines.c"""
    out = ['/* O2 splines for CFDWARP, generated by make in model/thermo/doc/O2 (fit.py)',
           '   from bolsigminus.dat, the output of the deck bolsigminus.txt.  Do not edit: edit the',
           '   deck, the cross sections or the fit settings in fit.py and run make.  Each routine below',
           '   is meant to replace the routine of the same name in the file named above it. */', '']
    for n in ('EoverN', 'Te', 'zetav', 'Le', 'mueN'):
        xk, fk, info = S[n]
        head = '---- %s: %s ----' % (WHERE[n], '; '.join('%s %s' % (k, v) for k, v in info.items()))
        out.append('/* ' + '\n   '.join(textwrap.wrap(head, ef.CMAX - 6, break_on_hyphens=False)) + ' */')
        out.append(ef.emit_c(SPEC[n], xk, fk))
    open('splines.c', 'w').write('\n'.join(out))
    print('fit.py: splines.c')


def main(argv):
    nproc = min(10, os.cpu_count() or 1)
    if '-j' in argv:
        nproc = int(argv[argv.index('-j') + 1])
        argv = argv[:argv.index('-j')] + argv[argv.index('-j') + 2:]
    names = tuple(argv) if argv else NAMES
    if any(n not in NAMES for n in names):
        raise SystemExit('fit.py: unknown spline %s (one of %s, or none for all)' % (argv, ' '.join(NAMES)))
    # spawn, not fork: the workers start from a clean interpreter while the fits run in threads
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
    with ProcessPoolExecutor(nproc, mp_context=mp.get_context('spawn')) as pool, \
         ThreadPoolExecutor(len(names)) as th:
        q = {n: th.submit(fit_one, n, pool) for n in names}
        S = {n: q[n].result() for n in names}
    if names == NAMES:
        emit(S)


if __name__ == '__main__':
    main(sys.argv[1:])
