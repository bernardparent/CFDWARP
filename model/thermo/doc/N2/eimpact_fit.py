"""Spline fitting and code generation, used by fit.py and plots.py in this folder (each species
folder of model/thermo/doc has its own copy).

  monospline()   vectorised port of EXM_f_from_monotonespline() (lib/exm/exm.c)
  fit()          minimax placement of NK knots (positions and values), in ln-ln coordinates,
                 rounded to 7 significant digits as printed in the C
  fit_pinned()   fit(), then the first and/or last control value held at a given value
  refgrid()      the reference a fit is scored on: pchip through the runs, sampled densely
  emit_c()       the CFDWARP C routine of one spline, in the layout of electronimpact.c
  parse_c()      knot arrays back from a generated .c file (used by the plot scripts)

The fit is deterministic: same runs, same settings and same seed give the same knots, whatever
the number of worker processes.
"""
import re
import numpy as np
from scipy.optimize import least_squares
from scipy.interpolate import PchipInterpolator

NSIG = 7


# --------------------------------------------- python port of the C evaluator
def monospline(x, f, xq):
    x = np.asarray(x, float)
    f = np.asarray(f, float)
    xq = np.clip(np.atleast_1d(np.asarray(xq, float)), x[0], x[-1])
    N = len(x)
    with np.errstate(divide='ignore', invalid='ignore'):
        delta = np.diff(f) / np.diff(x)
        d = np.empty(N)
        d[0] = delta[0]
        d[-1] = delta[-1]
        if N > 2:
            d[1:-1] = 0.5 * (delta[:-1] + delta[1:])
            d[1:-1][delta[:-1] * delta[1:] < 0.0] = 0.0
        i = np.clip(np.searchsorted(x, xq) - 1, 0, N - 2)
        dx = np.diff(x)[i]
        t = (xq - x[i]) / dx
        dlt = delta[i]
        mp0, mp1 = d[i].copy(), d[i + 1].copy()
        safe = np.abs(dlt) > 1.0e-300
        a = np.where(safe, mp0 / np.where(safe, dlt, 1.0), 0.0)
        b = np.where(safe, mp1 / np.where(safe, dlt, 1.0), 0.0)
        big = a * a + b * b > 9.0
        tau = np.where(big, 3.0 / np.sqrt(np.maximum(a * a + b * b, 1e-300)), 1.0)
        mp0 = np.where(safe, tau * a * dlt, 0.0)
        mp1 = np.where(safe, tau * b * dlt, 0.0)
        return (f[i] * (2 * t ** 3 - 3 * t ** 2 + 1) + dx * mp0 * (t ** 3 - 2 * t ** 2 + t)
                + f[i + 1] * (-2 * t ** 3 + 3 * t ** 2) + dx * mp1 * (t ** 3 - t ** 2))


def sig(v, n=NSIG):
    v = np.atleast_1d(np.asarray(v, float)).copy()
    for i, a in enumerate(v):
        if a != 0.0:
            v[i] = round(a, int(n - 1 - np.floor(np.log10(abs(a)))))
    return v


def sig_out(v, n=NSIG, up=False):
    dd = int(n - 1 - np.floor(np.log10(abs(v))))
    q = 10.0 ** dd
    return (np.ceil(v * q) if up else np.floor(v * q)) / q


def nudge(fr, n=NSIG):
    """No two consecutive control values may be equal (the C routine divides by their
    difference): separate such a pair by one unit of the last printed digit."""
    fr = np.array(fr, float)
    for i in range(len(fr) - 1):
        if fr[i + 1] == fr[i]:
            step = 10.0 ** (int(np.floor(np.log10(abs(fr[i])))) - (n - 1)) if fr[i] else 1e-30
            fr[i + 1] = fr[i] + (step if (i + 2 < len(fr) and fr[i + 2] > fr[i]) else -step)
    return fr


def pct(e):
    """ln-error -> per cent"""
    return 100.0 * (np.exp(e) - 1.0)


def refgrid(x, f, ndense):
    """pchip through the runs, sampled at ndense points, plus the runs themselves."""
    r = PchipInterpolator(x, f)
    xd = np.unique(np.concatenate([np.linspace(x[0], x[-1], ndense), x]))
    return xd, r(xd)


def call(pool, fn, *args):
    """fn(*args), in a worker of pool if one is given."""
    return fn(*args) if pool is None else pool.submit(fn, *args).result()


def _maxerr(x, f, W, xk, fk):
    return (W * np.abs(monospline(xk, fk, x) - f)).max()


def _greedy(x, f, NK, W):
    """initial placement: greedy on the interpolation error, ends pinned"""
    idx = [0, len(x) - 1]
    while len(idx) < NK:
        i = sorted(idx)
        e = W * np.abs(monospline(x[i], f[i], x) - f)
        j = int(e.argmax())
        if j in idx:
            e[j] = -1
            j = int(e.argmax())
        idx.append(j)
    idx = np.array(sorted(idx))
    return x[idx].copy(), f[idx].copy()


def _trial(x, f, NK, xs, fs, dxmin, W, fcap):
    """one start: iteratively reweighted least squares from knots (xs, fs).
    Returns the best (max weighted error, xk, fk) met that keeps the knot gaps >= dxmin."""
    def unpack(p):
        u = np.exp(np.clip(p[:NK - 1], -40.0, 40.0))
        q = np.concatenate([[x[0]], x[0] + (x[-1] - x[0]) * np.cumsum(u) / u.sum()])
        q[-1] = x[-1]
        return q, np.minimum(p[NK - 1:], fcap)

    best = (np.inf, None, None)
    p = np.concatenate([np.log(np.diff(xs) / np.diff(xs).sum()), fs])
    w = np.ones_like(f)
    for it in range(10):
        def res(p):
            q, v = unpack(p)
            viol = np.maximum(dxmin - np.diff(q), 0.0)
            r = np.concatenate([w * W * (monospline(q, v, x) - f), 50.0 * viol])
            return np.nan_to_num(r, nan=1e3, posinf=1e3, neginf=-1e3)
        try:
            sol = least_squares(res, p, method='trf',
                                xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=600)
        except ValueError:
            break
        p = sol.x
        q, v = unpack(p)
        e = _maxerr(x, f, W, q, v)
        if e < best[0] and np.diff(q).min() >= dxmin * 0.999:
            best = (e, q.copy(), v.copy())
        r = W * np.abs(monospline(q, v, x) - f)
        w = w * (0.05 + r / max(r.max(), 1e-30)) ** 0.5
        w /= w.max()
    return best


def _round(x, f, xb, fb, nsig, W, fcap):
    """round the positions (ends outwards so the range is kept), re-minimax the values
    on the rounded grid, round the values"""
    maxerr = lambda xk, fk: _maxerr(x, f, W, xk, fk)
    xk = sig(xb, nsig)
    xk[0] = sig_out(xb[0], nsig, up=False)
    xk[-1] = sig_out(xb[-1], nsig, up=True)
    xk = np.maximum.accumulate(xk)
    fk = fb.copy()
    w = np.ones_like(f)
    bv = (maxerr(xk, fk), fk.copy())
    for it in range(12):
        sol = least_squares(lambda v: w * W * (monospline(xk, np.minimum(v, fcap), x) - f), fk,
                            xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=600)
        fk = np.minimum(sol.x, fcap)
        if maxerr(xk, fk) < bv[0]:
            bv = (maxerr(xk, fk), fk.copy())
        r = W * np.abs(monospline(xk, fk, x) - f)
        w = w * (0.05 + r / max(r.max(), 1e-30)) ** 0.5
        w /= w.max()
    fk = nudge(sig(bv[1], nsig), nsig)
    return xk, fk, maxerr(xk, fk)


def fit(x, f, NK, ntrial=6, seed=7, dxmin=0.02, nsig=NSIG, W=None, fcap=np.inf, pool=None):
    """Minimax of W*|S-f| over the points (x, f) with NK knots, ends at x[0] and x[-1].
    fcap caps the control values (fcap = 0 keeps ln zetav <= 0).
    Start 0 is the greedy placement; starts 1..ntrial-1 perturb the knot gaps of the result of
    start 0, each with its own random stream (seed, start), so they are independent and run
    in parallel in pool (a concurrent.futures executor; None = one after the other).  The best
    start wins, ties to the lower start: the knots do not depend on the number of workers.
    Returns (xk, fk, max weighted error) after rounding to nsig digits."""
    W = np.ones_like(f) if W is None else W
    xk, fk = _greedy(x, f, NK, W)
    best = (_maxerr(x, f, W, xk, fk), xk, fk)
    r = call(pool, _trial, x, f, NK, xk, fk, dxmin, W, fcap)
    if r[0] < best[0]:
        best = r
    base = best[1]
    starts = []
    for trial in range(1, ntrial):
        rng = np.random.default_rng([seed, trial])
        g = np.diff(base) * np.exp(0.35 * rng.standard_normal(NK - 1))
        xs = np.concatenate([[x[0]], x[0] + (x[-1] - x[0]) * np.cumsum(g) / g.sum()])
        xs[-1] = x[-1]
        starts.append((xs, np.minimum(np.interp(xs, x, f), fcap)))
    if pool is None:
        res = [_trial(x, f, NK, xs, fs, dxmin, W, fcap) for xs, fs in starts]
    else:
        res = [q.result() for q in [pool.submit(_trial, x, f, NK, xs, fs, dxmin, W, fcap)
                                    for xs, fs in starts]]
    for r in res:
        if r[0] < best[0]:
            best = r
    return call(pool, _round, x, f, best[1], best[2], nsig, W, fcap)


def _pin(xd, fd, xk, fk, f0, f1):
    fk = np.asarray(fk, float).copy()
    a = 0 if f0 is None else 1
    nt = a + (0 if f1 is None else 1)
    full = lambda u: np.r_[[] if f0 is None else [f0], u, [] if f1 is None else [f1]]
    w = np.ones_like(fd)
    mx = lambda v: np.abs(monospline(xk, full(v), xd) - fd).max()
    v = fk[a:len(fk) - (nt - a)].copy()
    best = (mx(v), v.copy())
    for _ in range(12):
        sol = least_squares(lambda u: w * (monospline(xk, full(u), xd) - fd),
                            v, xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=600)
        v = sol.x
        if mx(v) < best[0]:
            best = (mx(v), v.copy())
        r = np.abs(monospline(xk, full(v), xd) - fd)
        w = w * (0.05 + r / max(r.max(), 1e-30)) ** 0.5
        w /= w.max()
    fk = nudge(sig(full(best[1])))
    if f0 is not None:
        fk[0] = f0
    if f1 is not None:
        fk[-1] = f1
    return xk, fk, np.abs(monospline(xk, fk, xd) - fd).max()


def fit_pinned(xd, fd, NK, f0=None, f1=None, ntrial=6, seed=7, dxmin=0.02, pool=None):
    """fit(), then re-minimax the values with fk[0] held at f0 and/or fk[-1] held at f1."""
    xk, fk, e = fit(xd, fd, NK, ntrial=ntrial, seed=seed, dxmin=dxmin, pool=pool)
    return call(pool, _pin, xd, fd, xk, fk, f0, f1)


# --------------------------------------------- fitted spline <-> text file
def fmt7(a):
    """7 significant digits, no trailing zeroes, as printed in the C."""
    t = '%.7g' % a
    assert 'e' not in t and float(t) == sig(a)[0], (a, t)
    return t


# --------------------------------------------- C code
# CFDWARP lines are at most 110 characters (tools/indentwithwarpstyle.sh: indent -l110).  The two
# arrays of a routine are listed across, each knot right-aligned in a field as wide as the widest knot
# of the routine, with as many knots per line as fit in 110 characters (at most KPL), so that knot i
# of the two arrays falls in the same column.
CMAX, KPL = 110, 9


def layout(xk, fk):
    """(field width, knots per line) of the arrays of one routine (strings as printed)"""
    kw = max(len(a) for a in list(xk) + list(fk))
    return kw, min(KPL, (CMAX - 4 + 2) // (kw + 2))


def rows(v, n):
    """v cut into rows of n (the last one shorter): the line breaks of the C and of knots.tex"""
    return [v[i:i + n] for i in range(0, len(v), n)]


def _carr(name, unit, v, kw, n):
    L = ['    ' + ', '.join('%*s' % (kw, a) for a in r) for r in rows(v, n)]
    s = ('  /* %s */\n  double %s[] =\n  {\n' % (unit, name) + ',\n'.join(L) + '\n  };\n')
    assert max(len(l) for l in s.split('\n')) <= CMAX, name
    return s


def emit_c(spec, xk, fk):
    """C routine for one spline (xk, fk: knot strings, as from fmt7()).  spec: dict with keys
      func, arg (argument name), xname, fname (array names), xunit, funit (array comments),
      comment (lines after the opening brace).  The argument is clamped to the knot range in place
      (EXM_f_from_monotonespline stops with a fatal error outside it) and the spline value, in log,
      is returned through exp() with no local variable."""
    a, X, F = spec['arg'], spec['xname'], spec['fname']
    s = 'static double %s(double %s){\n' % (spec['func'], a)
    s += ''.join('  %s\n' % l for l in spec['comment'])
    kw, n = layout(xk, fk)
    s += _carr(X, spec['xunit'], xk, kw, n) + _carr(F, spec['funit'], fk, kw, n)
    s += '  int N = sizeof(%s)/sizeof(%s[0]);\n' % (X, X)
    s += '  %s = min(%s[N-1], max(log(%s), %s[0]));\n' % (a, X, a, X)
    s += '  return(exp(EXM_f_from_monotonespline(N, %s, %s, %s)));\n}\n' % (X, F, a)
    assert max(len(l) for l in s.split('\n')) <= CMAX, spec['func']
    return s


def parse_c(fn):
    """{function name: (x strings, f strings)} from a .c file written by emit_c()."""
    src = open(fn).read()
    out = {}
    for m in re.finditer(r'static double (\w+)\(double \w+\)\{(.*?)\n\}', src, re.S):
        arrs = re.findall(r'double \w+\[\] =\s*\{(.*?)\};', m.group(2), re.S)
        assert len(arrs) == 2, m.group(1)
        out[m.group(1)] = tuple([t.strip() for t in a.split(',')] for a in arrs)
    return out


def knots(strs):
    """(x strings, f strings) -> (ln x array, ln f array) for eimpact_plot.spline()."""
    return np.array([float(t) for t in strs[0]]), np.array([float(t) for t in strs[1]])
