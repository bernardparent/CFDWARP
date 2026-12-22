"""Plotting code for the electron-impact spline figures, used by plots.py in this folder.  Each
species folder of model/thermo/doc has its own copy, so that all species share one style:
  - the BOLSIG+ (bolsigminus) runs, the spline as coded in CFDWARP, its knots and,
    where they exist, the drift-tube data, in an upper panel;
  - the spline error relative to the runs, in per cent, in a lower panel (computed by the
    species fit script, so that it is the error the fit reports);
  - one figure per quantity, 2.7 x 2.7 in, 9 pt sans-serif, so that two figures
    side by side fill the text width at their natural size;
  - for report.pdf, one legend file per species, placed once in the LaTeX figure.
The stand-alone figures (journal()) are for papers: the upper panel alone, no error panel,
one journal column (8.5 cm) wide, 8 pt Arial, legend inside the axes.

spline() is a line-by-line port of EXM_f_from_monotonespline() (lib/exm/exm.c), applied in
natural log-log coordinates with the same clamping as the CFDWARP routines.
"""
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

mpl.rcParams.update({
    'figure.facecolor': 'white', 'savefig.facecolor': 'white', 'axes.facecolor': 'white',
    'font.family': 'sans-serif', 'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9,
    'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 9,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4, 'pdf.fonttype': 42,
})

WIDTH, HEIGHT = 2.7, 2.7          # inches, one figure of report.pdf
TOP_IN, BOTTOM_IN = 0.0675, 0.3915  # inches above and below the panels (top=0.975, bottom=0.145 of 2.7)
C_RUN, C_FAIL, C_SPL, C_KNOT, C_EXP = '#8a8a86', '#eb6834', '#2a78d6', 'black', '#1baf7a'
EOKB = 11604.525                   # e/kB, K/eV
TD = 1.0e-21                       # V m2

STYLE = {
    'run':  dict(ls='none', marker='o', ms=2.2, mfc='none', mec=C_RUN, mew=0.5),
    'fail': dict(ls='none', marker='o', ms=2.2, mfc='none', mec=C_FAIL, mew=0.5),
    'spl':  dict(color=C_SPL, lw=1.2),
    'knot': dict(ls='none', marker='D', ms=3.6, mfc=C_KNOT, mec='white', mew=0.5),
    'exp':  dict(ls='none', marker='^', ms=2.6, mfc='none', mec=C_EXP, mew=0.5),
}
LABEL = {'run': 'BOLSIG+ run', 'fail': 'failed run (runaway), kept',
         'spl': 'CFDWARP spline', 'knot': 'spline knot', 'exp': 'drift-tube data'}


def _monotone(x, f, thisx):
    """EXM_f_from_monotonespline(N, x, f, thisx) of lib/exm/exm.c, scalar."""
    N = len(x)
    i = -1
    while True:
        i += 1
        if not (i < N - 1 and not (x[i] <= thisx <= x[i + 1])):
            break
    if i >= N - 1:
        raise ValueError('no interval for x=%g' % thisx)
    dx = x[i + 1] - x[i]
    t = (thisx - x[i]) / dx
    deltap0 = (f[i + 1] - f[i]) / dx
    if 1 <= i <= N - 3:
        deltam1 = (f[i] - f[i - 1]) / (x[i] - x[i - 1])
        mp0 = 0.5 * (deltam1 + deltap0)
        if deltam1 * deltap0 < 0.0: mp0 = 0.0
        deltap1 = (f[i + 2] - f[i + 1]) / (x[i + 2] - x[i + 1])
        mp1 = 0.5 * (deltap0 + deltap1)
        if deltap0 * deltap1 < 0.0: mp1 = 0.0
    elif i == 0:
        deltap1 = (f[i + 2] - f[i + 1]) / (x[i + 2] - x[i + 1])
        mp0 = deltap0
        mp1 = 0.5 * (deltap0 + deltap1)
        if deltap0 * deltap1 < 0.0: mp1 = 0.0
    else:
        deltam1 = (f[i] - f[i - 1]) / (x[i] - x[i - 1])
        mp0 = 0.5 * (deltam1 + deltap0)
        if deltam1 * deltap0 < 0.0: mp0 = 0.0
        mp1 = deltap0
    alpha = mp0 / deltap0
    beta = mp1 / deltap0
    if alpha * alpha + beta * beta > 9.0:
        tau = 3.0 / np.sqrt(alpha * alpha + beta * beta)
        mp0 = tau * alpha * deltap0
        mp1 = tau * beta * deltap0
    return (f[i] * (2.0 * t**3 - 3.0 * t**2 + 1) + dx * mp0 * (t**3 - 2.0 * t**2 + t)
            + f[i + 1] * (-2.0 * t**3 + 3.0 * t**2) + dx * mp1 * (t**3 - t**2))


def spline(knots, x):
    """CFDWARP log-log routine: clamp ln x to the knot range, monotone spline, exp."""
    lx, lf = knots
    u = np.minimum(lx[-1], np.maximum(np.log(np.atleast_1d(np.asarray(x, float))), lx[0]))
    return np.exp(np.array([_monotone(lx, lf, v) for v in u]))


def load_runs(fn, keys=('EN', 'Te', 'eps', 'muN', 'DN', 'zetav', 'Lev', 'A30')):
    """bolsigminus_runs.txt of a species -> dict of columns (see the file header); keys: the
    column names, in order (N2 has Le where NH3 has Lev)"""
    M = np.loadtxt(fn)
    return {k: M[:, j] for j, k in enumerate(keys)}


def load_exp(fn):
    """experimental_data.txt of a species -> {'DTmu': (E/N, value), 'muN': (E/N, value)}"""
    out = {}
    for l in open(fn):
        if l.startswith('#') or not l.strip():
            continue
        k, en, v = l.split()[:3]
        out.setdefault(k, []).append((float(en), float(v)))
    return {k: np.array(v).T for k, v in out.items()}


def first_rise(Te):
    """index of the last row of the zero-field plateau (Te tied at Tgas)"""
    return int(np.flatnonzero(np.diff(Te) > 0)[0])


def te_from_DTmu(runs, DTmu):
    """Te at which the runs' D_T/mu equals the measured e D_T/mu (converged runs, monotone branch)."""
    ok = runs['A30'] != 1
    ek, Te = (runs['DN'] / runs['muN'])[ok], runs['Te'][ok]
    bad = np.flatnonzero(np.diff(ek) <= 0)
    i0 = bad[-1] + 1 if len(bad) else 0
    return np.exp(np.interp(np.log(DTmu), np.log(ek[i0:]), np.log(Te[i0:]), left=np.nan, right=np.nan))


def te_from_EN(runs, EN):
    """Te of the runs at the measured E/N (Td)."""
    return np.exp(np.interp(np.log(EN), np.log(runs['EN']), np.log(runs['Te'])))


def thin(x, y, xlim, ylim, d=0.025):
    """Mask of the runs drawn: a run is skipped when it lies closer than d (fraction of the
    axes, log-log) to the last run drawn. Display only; the error panel uses every run."""
    u = np.log(x / xlim[0]) / np.log(xlim[1] / xlim[0])
    v = np.log(y / ylim[0]) / np.log(ylim[1] / ylim[0])
    k = np.zeros(len(x), bool); last = None
    for i in range(len(x)):
        if last is None or np.hypot(u[i] - u[last], v[i] - v[last]) > d:
            k[i] = True; last = i
    return k


def figure(fn, xr, yr, failed, knots, xlabel, ylabel, xlim, ylim, err, exp=None, xscale_knots=1.0,
           yscale_knots=1.0, errlim=None):
    """One spline figure of report.pdf (two panels, no legend: the report shares legend()).
    xr, yr   : run abscissa and ordinate in plot units; failed: boolean mask of failed runs
    knots    : (ln x, ln f) in CFDWARP units; xscale_knots, yscale_knots convert them to plot units
    err      : (x, e): the runs of the fit window (x in plot units) and the spline error there, in
               per cent, as computed by the species fit script; drawn in the lower panel
    exp      : (x, y) of measured data in plot units, or None
    Returns the max |error| in per cent."""
    k = thin(xr, yr, xlim, ylim)
    fig = plt.figure(figsize=(WIDTH, HEIGHT))
    gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.15], hspace=0.08, left=0.245, right=0.965,
                          top=1.0 - TOP_IN / HEIGHT, bottom=BOTTOM_IN / HEIGHT)
    ax, ae = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    ax.sharex(ae)
    ax.plot(xr[k & ~failed], yr[k & ~failed], zorder=1, **STYLE['run'])
    ax.plot(xr[k & failed], yr[k & failed], zorder=1, **STYLE['fail'])
    if exp is not None:
        ax.plot(exp[0], exp[1], zorder=0, **STYLE['exp'])
    xs = np.exp(np.linspace(np.log(xlim[0]), np.log(xlim[1]), 1500))
    ys = spline(knots, xs / xscale_knots) * yscale_knots
    ax.plot(xs, ys, zorder=3, **STYLE['spl'])
    ax.plot(np.exp(knots[0]) * xscale_knots, np.exp(knots[1]) * yscale_knots, zorder=4, **STYLE['knot'])
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_ylabel(ylabel)
    ax.tick_params(labelbottom=False, which='both', direction='in', top=True, right=True)
    ae.axhline(0.0, color='0.6', lw=0.5)
    ae.plot(err[0], err[1], color=C_SPL, lw=0.8)
    emax = np.abs(err[1]).max()
    lim = errlim or max(1.0, np.ceil(emax))
    ae.set_ylim(-lim, lim); ae.set_yticks([-lim, 0, lim])
    ae.set_xscale('log'); ae.set_xlabel(xlabel)
    dec = list(range(int(np.ceil(np.log10(xlim[0]))), int(np.floor(np.log10(xlim[1]))) + 1))
    ae.set_xticks([10.0**n for n in (dec if len(dec) <= 6 else dec[::2])])
    ae.set_xlim(*xlim); ae.set_ylabel('error (%)')
    ae.tick_params(which='both', direction='in', top=True, right=True)
    fig.align_ylabels([ax, ae])
    fig.savefig(fn)
    plt.close(fig)
    return emax


# stand-alone (journal) figure: one journal column, 8.5 cm (fits AIP 8.5 cm, APS 8.6 cm and
# Elsevier 9 cm single columns at 100 per cent), all text 8 pt Arial (Liberation Sans, which has
# the same metrics, if Arial is not installed), math in Arial too
J_WIDTH, J_HEIGHT = 8.5 / 2.54, 2.6   # inches
J_FONT = 8
J_RC = {'font.family': ['Arial', 'Liberation Sans'], 'font.size': J_FONT,
        'axes.titlesize': J_FONT, 'axes.labelsize': J_FONT, 'xtick.labelsize': J_FONT,
        'ytick.labelsize': J_FONT, 'legend.fontsize': J_FONT,
        'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.sf': 'Arial',
        'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold'}
J_STYLE = {
    'run':  dict(ls='none', marker='o', ms=2.6, mfc='none', mec=C_RUN, mew=0.5),
    'fail': dict(ls='none', marker='o', ms=2.6, mfc='none', mec=C_FAIL, mew=0.5),
    'spl':  dict(color=C_SPL, lw=1.2),
    'knot': dict(ls='none', marker='D', ms=3.4, mfc=C_KNOT, mec='white', mew=0.5),
    'exp':  dict(ls='none', marker='^', ms=3.2, mfc='none', mec=C_EXP, mew=0.6),
}
J_LABEL = {'run': 'BOLSIG+', 'fail': 'BOLSIG+, runaway', 'spl': 'spline',
           'knot': 'spline knots', 'exp': 'drift-tube data'}


def journal(fn, xr, yr, failed, knots, xlabel, ylabel, xlim, ylim, exp=None, xscale_knots=1.0,
            yscale_knots=1.0, loc='best', ncol=1):
    """One stand-alone spline figure for a paper: the upper panel of figure() alone (no error
    panel), one journal column wide at 8 pt Arial, legend inside the axes.  Arguments as in
    figure(); loc is the legend location (matplotlib's 'best' unless the species script fixes it)."""
    with mpl.rc_context(J_RC):
        _journal(fn, xr, yr, failed, knots, xlabel, ylabel, xlim, ylim, exp, xscale_knots,
                 yscale_knots, loc, ncol)


def _journal(fn, xr, yr, failed, knots, xlabel, ylabel, xlim, ylim, exp, xscale_knots,
             yscale_knots, loc, ncol):
    k = thin(xr, yr, xlim, ylim, d=0.022)
    fig, ax = plt.subplots(figsize=(J_WIDTH, J_HEIGHT), layout='constrained')
    keys = ['run']
    ax.plot(xr[k & ~failed], yr[k & ~failed], zorder=1, **J_STYLE['run'])
    if (k & failed).any():
        ax.plot(xr[k & failed], yr[k & failed], zorder=1, **J_STYLE['fail'])
        keys.append('fail')
    xs = np.exp(np.linspace(np.log(xlim[0]), np.log(xlim[1]), 1500))
    ys = spline(knots, xs / xscale_knots) * yscale_knots
    ax.plot(xs, ys, zorder=3, **J_STYLE['spl'])
    ax.plot(np.exp(knots[0]) * xscale_knots, np.exp(knots[1]) * yscale_knots, zorder=4, **J_STYLE['knot'])
    keys += ['spl', 'knot']
    if exp is not None:
        ax.plot(exp[0], exp[1], zorder=2, **J_STYLE['exp'])
        if np.any((exp[0] >= xlim[0]) & (exp[0] <= xlim[1]) & (exp[1] >= ylim[0]) & (exp[1] <= ylim[1])):
            keys.append('exp')
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
    for a, lim in ((ax.xaxis, xlim), (ax.yaxis, ylim)):
        dec = list(range(int(np.ceil(np.log10(lim[0]))), int(np.floor(np.log10(lim[1]))) + 1))
        if len(dec) > 8:
            a.set_ticks([10.0**n for n in dec[::2]])
            a.set_minor_locator(mpl.ticker.LogLocator(base=10.0, subs=(1.0,), numticks=100))
            a.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.tick_params(which='both', direction='in', top=True, right=True)
    ax.legend([mpl.lines.Line2D([], [], **J_STYLE[q]) for q in keys], [J_LABEL[q] for q in keys],
              loc=loc, ncol=ncol, frameon=False, handlelength=1.4, handletextpad=0.5,
              labelspacing=0.3, columnspacing=1.0, borderaxespad=0.4, numpoints=1)
    fig.savefig(fn)
    plt.close(fig)


def _handles(keys):
    """legend handles of the entries keys, run markers drawn larger than in the panels"""
    h = [mpl.lines.Line2D([], [], **STYLE[q]) for q in keys]
    for q in ('run', 'fail', 'exp'):
        if q in keys:
            h[keys.index(q)].set_markersize(4)
    return h


def legend(fn, with_exp=True):
    """Legend strip shared by the figures of one species."""
    keys = ['run', 'fail', 'spl', 'knot'] + (['exp'] if with_exp else [])
    fig = plt.figure(figsize=(WIDTH, 0.2 * len(keys) + 0.1))   # one column, beside the last panel
    fig.legend(_handles(keys), [LABEL[k] for k in keys], loc='center', ncol=1, frameon=False,
               handlelength=1.4, columnspacing=1.5, numpoints=1)
    fig.savefig(fn)
    plt.close(fig)
