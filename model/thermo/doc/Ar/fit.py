#!/usr/bin/env python3
"""Ar splines from bolsigminus_runs.txt.

  python3 fit.py [-j N]                        fits the four splines -> splines.c
  python3 fit.py EoverN|Te|mueN|Le [-j N]          fits one spline, prints its error, writes nothing

-j N: number of worker processes (default 10, or the number of cores if fewer).  The starts of
every fit run in parallel in these workers, and the four fits share them.  The knots do not
depend on N.  The settings and errors of each fit are written to splines.c, in the comment
above its routine.

Ar is an atom: there is no zetav spline (no vibration; _zetavk_from_Te() returns 0 for Ar).

The knot counts, windows, pins and seeds below are the ones chosen when the splines were made
(knot-count scans on the forum, topic 2081); here they are fixed, so make refits the same splines
from the runs without repeating the scans.  For a scan, the environment variables NK_<name> and
SEED_<name> (NK_EoverN, SEED_Le, ...) override them.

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
NK = {'EoverN': 14, 'Te': 10, 'mueN': 12, 'Le': 12}     # knots of each fit
SEED = {'EoverN': 7, 'Te': 7, 'mueN': 7, 'Le': 7}       # seed of the starting knot placements
NAMES = ('EoverN', 'Te', 'mueN', 'Le')


def setting(name):
    """knots and seed of fit <name> (environment NK_<name>, SEED_<name> override them, for scans)"""
    return int(os.environ.get('NK_' + name, NK[name])), int(os.environ.get('SEED_' + name, SEED[name]))


def runs():
    M = np.loadtxt('bolsigminus_runs.txt')
    r = dict(zip(['EN', 'Te', 'eps', 'muN', 'DN', 'Le', 'A30'], M.T))
    r['i0'] = int(np.flatnonzero(np.diff(r['Te']) > 0)[0])   # last row of the zero-field plateau
    return r


def le_window(r):
    """rows of the Le fit: the runs up to Te = 1e7 K from the first one above the numerical floor
    (where Le becomes positive and keeps rising; below it, about 1.4 Td, the distribution above
    the lowest threshold, 11.55 eV, is under the solver's numerical floor, and so is Le)"""
    L, c = r['Le'], r['Te'] <= TEMAX
    bad = np.flatnonzero(c[:-1] & ((L[:-1] <= 0) | (np.diff(L) <= 0)))
    k = np.zeros(len(L), bool)
    k[bad[-1] + 1:] = True
    return k & c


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
    for q in ('Te', 'EN', 'muN', 'Le'):
        r[q] = np.where(c, r[q], np.nan)
    Te, EN = r['Te'][s], r['EN'][s] * eb.TD
    if name == 'EoverN':          # runs from Te = 310 K
        k = Te >= 310.0; x, y = Te[k], EN[k]
    elif name == 'Te':            # all runs above the plateau, from its last row
        k = np.isfinite(Te); x, y = EN[k], Te[k]
    elif name == 'mueN':
        k = np.isfinite(Te); x, y = Te[k], r['muN'][s][k]
    elif name == 'Le':            # runs above the numerical floor (le_window)
        k = le_window(r)[s]; x, y = Te[k], r['Le'][s][k]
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
        nk, seed = setting(name)
        xd, fd = ef.refgrid(x, f, 4001)
        xk, fk, _ = ef.fit_pinned(xd, fd, nk, None, ef.sig(f[-1])[0], ntrial=8, seed=seed, pool=pool)
        info = {'knots': nk, 'window': 'Te >= 310 K', 'pins': 'last value = top run', 'seed': seed}
    elif name == 'Te':            # ln E/N -> ln Te, first value = zero-field Te, last = top run
        x, f = increasing(lEN, lTe)
        xt, ft = increasing(lTe, lEN)           # E/N where Te = 1e7 K
        x, f = top(x, f, float(PchipInterpolator(xt, ft)(np.log(TEMAX))))
        nk, seed = setting(name)
        xd, fd = ef.refgrid(x, f, 4001)
        xk, fk, _ = ef.fit_pinned(xd, fd, nk, ef.sig(np.log(r['Te'][0]))[0], ef.sig(f[-1])[0],
                                  ntrial=8, seed=seed, pool=pool)
        info = {'knots': nk, 'window': 'all runs above the plateau',
                'pins': 'first value = zero-field Te, last value = top run', 'seed': seed}
    elif name == 'mueN':          # ln Te -> ln mue*N, first value = zero-field mobility
        x, f = increasing(lTe, np.log(r['muN'][s]))
        x, f = top(x, f, np.log(TEMAX))
        nk, seed = setting(name)
        xd, fd = ef.refgrid(x, f, 4001)
        xk, fk, _ = ef.fit_pinned(xd, fd, nk, ef.sig(np.log(r['muN'][0]))[0], None, ntrial=8, seed=seed,
                                  pool=pool)
        info = {'knots': nk, 'window': 'all runs above the plateau',
                'pins': 'first value = zero-field mobility', 'seed': seed}
    elif name == 'Le':            # ln Te -> ln Le (W m3), above the floor (le_window), top at Te = 1e7 K
        k = le_window(r)
        x, f = increasing(np.log(r['Te'][k]), np.log(r['Le'][k]))
        x, f = top(x, f, np.log(TEMAX))
        nk, seed = setting(name)
        xd, fd = ef.refgrid(x, f, 6001)
        xk, fk, _ = ef.fit(xd, fd, nk, ntrial=12, seed=seed, dxmin=0.005, pool=pool)
        info = {'knots': nk, 'window': 'Te = %.4g K (first run above the floor) to 1e7 K' % np.exp(x[0]),
                'seed': seed}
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
    'EoverN': dict(func='_EoverN_from_Te_Ar', arg='Te', xname='Te_data', fname='EoverN_data',
                   xunit='log K', funit='log Vm^2', comment=DATA),
    'Te': dict(func='_Te_from_EoverN_Ar', arg='EoverN', xname='EoverN_data', fname='Te_data',
               xunit='log Vm^2', funit='log K', comment=DATA),
    'Le': dict(func='_Le_from_Te_Ar', arg='Te', xname='Te_control', fname='Le_control',
               xunit='log K', funit='log W m^3', comment=[
                   '/* Ar electron inelastic energy loss rate coefficient, net of superelastic collisions:',
                   '   Le = sum over every inelastic process (the 25 electronic excitations and the',
                   '   ionization) of its net energy loss coefficient, in W m^3, versus Te = (2/3) eps_mean',
                   '   e/kB, from bolsigminus at Tgas = Texc = 300 K.  Energy loss rate per unit volume =',
                   '   Ne N_Ar Le, none of it to vibration (Ar is an atom: zetav = 0).  Below the first knot',
                   '   (Te = 2.2e4 K, where Le is about 1e-50 W m^3), Le is held at its first-knot value.  */',
                   '/* Data in natural log-log coordinates */']),
    'mueN': dict(func='_mueN_Ar', arg='Te', xname='Te_control',
                 fname='mueN_control', xunit='log K', funit='log m^-1 V^-1 s^-1', comment=[
                     '/* Data in log-log coordinates.  Obtained with bolsigminus (BOLSIG+ 07/2024),',
                     '   two-term, temporal growth, Tgas = Texc = 300 K, Hayashi LXCat Ar set (elastic,',
                     '   25 electronic excitations, ionization; cross sections up to 10 keV), E/N from',
                     '   1e-5 Td (Te = Tgas) to 1e5 Td; nothing fitted.  Runs from 9224 Td up',
                     '   (Te >= 1.4e6 K) are failed runs (error code 1, runaway) kept to reach',
                     '   Te = 1e7 K; 200-point automatic energy grid.',
                     '   Te = (2/3)*<eps>[eV]*e/kB.  First control value pinned to the thermal',
                     '   (zero-field) mobility. */']),
}
WHERE = {'EoverN': 'model/thermo/_generic/electronimpact.c', 'Te': 'model/thermo/_generic/electronimpact.c',
         'Le': 'model/thermo/_generic/electronimpact.c',
         'mueN': 'model/share/transport_share.c'}


def emit(S):
    """S: {name: (x strings, f strings, info)} -> splines.c"""
    out = ['/* Ar splines for CFDWARP, generated by make in model/thermo/doc/Ar (fit.py)',
           '   from bolsigminus.dat, the output of the deck bolsigminus.txt.  Do not edit: edit the',
           '   deck, the cross sections or the fit settings in fit.py and run make.  Each routine below',
           '   is meant to replace the routine of the same name in the file named above it. */', '']
    for n in ('EoverN', 'Te', 'Le', 'mueN'):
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
