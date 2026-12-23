#!/usr/bin/env python3
"""Ar electron-impact spline figures, shown in report.pdf (report.tex).

  python3 plots.py FILE [FILE ...]   FILE: EoverN.pdf Te.pdf mueN.pdf Le.pdf
                                       (stand-alone figures for papers: one panel, no error
                                       panel, legend inside; kept by make)
                                     or report_EoverN.pdf ... report_Le.pdf, report_legend.pdf
                                       (the figures of report.pdf, with the error panel and
                                       without legend, and their shared legend; deleted by make)
                                     or errors.tex (the maximum errors, as LaTeX macros)
                                     or knots.tex (the table of the spline knots)

Reads bolsigminus_runs.txt (made by runs.py from the bolsigminus output), experimental_data.txt
(drift-tube data) and the splines of splines.c (made by fit.py), so the curves drawn are those
of the generated C, and knots.tex lists the knots exactly as printed in splines.c.  Ar has no
zetav (no vibration), so there are four splines and four figures.  The lower panels and
errors.tex take the error from fit.error(), the routine that gives the errors fit.py prints, so
the two always agree.  make calls it once per file."""
import sys
import numpy as np
import eimpact_plot as ep
import eimpact_fit as ef
import fit

# ---- splines: (ln x knots, ln f knots), CFDWARP units (K, V m2, 1/m/V/s, W m3) ----
C = ef.parse_c('splines.c')
EoverN_from_Te_Ar = ef.knots(C['_EoverN_from_Te_Ar'])
Te_from_EoverN_Ar = ef.knots(C['_Te_from_EoverN_Ar'])
mueN_Ar = ef.knots(C['_mueN_Ar'])
Le_from_Te_Ar = ef.knots(C['_Le_from_Te_Ar'])

TD = ep.TD
r = ep.load_runs('bolsigminus_runs.txt', ('EN', 'Te', 'eps', 'muN', 'DN', 'Le', 'A30'))
x = ep.load_exp('experimental_data.txt')
i0 = ep.first_rise(r['Te'])               # rows above the zero-field plateau
s = slice(i0, None)
Te, EN, fail = r['Te'][s], r['EN'][s], (r['A30'] == 1)[s]
TLIM, ENLIM = (250.0, 2.0e7), (1.0e-5, 1.0e5)
le = fit.le_window(r)[s]                  # Le above its numerical floor (from about 1.4 Td)


def te_from_DTmu(runs, EN, DTmu):
    """Te at which the runs' D_T/mu equals the measured e D_T/mu.  In Ar, D_T/mu of the runs is
    not monotone in Te (it dips from 8.0 to 7.9 eV between 7 and 18 Td), so ep.te_from_DTmu(),
    which keeps only the branch above the dip, would leave out every point below 7.9 eV.  Here
    each point takes, among all the Te where the converged runs cross its D_T/mu, the one
    closest (in ln Te) to the Te of the runs at its own E/N; nan if the runs never cross it."""
    ok = runs['A30'] != 1
    lek, lTe = np.log((runs['DN'] / runs['muN'])[ok]), np.log(runs['Te'][ok])
    lTn = np.log(ep.te_from_EN(runs, EN))
    out = np.full(len(DTmu), np.nan)
    for i, v in enumerate(np.log(DTmu)):
        d = lek - v
        j = np.flatnonzero(d[:-1] * d[1:] <= 0)                 # crossings between runs j and j+1
        j = j[d[j] != d[j + 1]]
        if len(j):
            t = lTe[j] + (lTe[j + 1] - lTe[j]) * d[j] / (d[j] - d[j + 1])
            out[i] = np.exp(t[np.argmin(np.abs(t - lTn[i]))])
    return out


def err(name, xscale=1.0):
    """fit.error() of spline <name>: (x of the runs in plot units, error in per cent)"""
    xe, _, e = fit.error(name, *KN[name])
    return xe / xscale, e


TEX = te_from_DTmu(r, *x['DTmu'])          # Te of the measured D_T/mu (te_from_DTmu() above)
KN = {'EoverN': EoverN_from_Te_Ar, 'Te': Te_from_EoverN_Ar, 'mueN': mueN_Ar, 'Le': Le_from_Te_Ar}
# name: arguments of ep.figure() after the file name, and its keyword arguments
FIG = {
    'EoverN': ((Te, EN, fail, EoverN_from_Te_Ar, r'$T_{\rm e}$ (K)', r'$E^\star$ (Td)', TLIM, ENLIM,
                err('EoverN')),
               dict(exp=(TEX, x['DTmu'][0]), yscale_knots=1 / TD)),
    'Te': ((EN, Te, fail, Te_from_EoverN_Ar, r'$E^\star$ (Td)', r'$T_{\rm e}$ (K)', ENLIM, TLIM,
            err('Te', TD)),
           dict(exp=(x['DTmu'][0], TEX), xscale_knots=1 / TD)),
    'mueN': ((Te, r['muN'][s], fail, mueN_Ar, r'$T_{\rm e}$ (K)', r'$\mu_{\rm e}^\star N$ (m V s)$^{-1}$',
              TLIM, (1e23, 3e26), err('mueN')),
             dict(exp=(ep.te_from_EN(r, x['muN'][0]), x['muN'][1]))),
    'Le': ((Te[le], r['Le'][s][le], fail[le], Le_from_Te_Ar, r'$T_{\rm e}$ (K)', r'$L_{\rm e}$ (W m$^3$)', TLIM,
            (1e-51, 1e-29), err('Le')), {}),
}

# legend location of the stand-alone figures (default: matplotlib's 'best')
JLOC = {'mueN': dict(loc='upper right')}   # 'best' can sit near the drift-tube points at 1e5 K


def maxerr(name):
    """the maximum error drawn in the lower panel of figure <name>.pdf, in per cent (fit.maxerror)"""
    return fit.maxerror(name, *KN[name])


# knots.tex: (routine of splines.c, column head) for the four splines, in the order of the figure
KTAB = (('_EoverN_from_Te_Ar', r'(a) $E^\star(T_{\rm e})$', r'$\ln T_{\rm e}$', r'$\ln E^\star$'),
        ('_Te_from_EoverN_Ar', r'(b) $T_{\rm e}(E^\star)$', r'$\ln E^\star$', r'$\ln T_{\rm e}$'),
        ('_mueN_Ar', r'(c) $\mu_{\rm e}^\star N(T_{\rm e})$', r'$\ln T_{\rm e}$', r'$\ln \mu_{\rm e}^\star N$'),
        ('_Le_from_Te_Ar', r'(d) $L_{\rm e}(T_{\rm e})$', r'$\ln T_{\rm e}$', r'$\ln L_{\rm e}$'))


def knots_tex(fn):
    """the knot table of report.pdf: the two arrays of each routine of splines.c, as printed there"""
    cols = []
    for routine, _, _, _ in KTAB:
        xs, fs = C[routine]
        cols += [xs, fs]
    nrow = max(len(c) for c in cols)
    L = ['% generated by make (plots.py): the knots of the four routines of splines.c, as printed there',
         r'\begin{table}[p]', r'\centering', r'\begin{threeparttable}',
         r'\caption{Knots of the four Ar splines: the two arrays of each routine of splines.c, in the'
         r' same order\tnote{a}.}',
         r'\setlength{\tabcolsep}{0pt}',
         r'\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}rrrrrrrr@{}}', r'\toprule',
         ' & '.join(r'\multicolumn{2}{c}{%s}' % k[1] for k in KTAB) + r' \\',
         r'\cmidrule(r){1-2}\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(l){7-8}',
         ' & '.join('%s & %s' % (k[2], k[3]) for k in KTAB) + r' \\', r'\midrule']
    for i in range(nrow):
        L.append(' & '.join(('$%s$' % c[i]) if i < len(c) else '' for c in cols) + r' \\')
    L += [r'\bottomrule', r'\end{tabular*}', r'\begin{tablenotes}',
          r'\item[a] $T_{\rm e}$ in K, $E^\star$ in $\rm V\,m^2$, $\mu_{\rm e}^\star N$ in $\rm (m\,V\,s)^{-1}$'
          r' and $L_{\rm e}$ in $\rm W\,m^3$; $\ln$ is the natural logarithm.  Each spline is the monotone cubic'
          r' interpolant of EXM\_f\_from\_monotonespline() (lib/exm/exm.c) through the points listed, in'
          r' $\ln$--$\ln$ coordinates, with the argument clamped to the first and last knots.',
          r'\end{tablenotes}', r'\end{threeparttable}', r'\end{table}']
    with open(fn, 'w') as f:
        f.write('\n'.join(L) + '\n')
    print('Ar knots: ' + ', '.join('%s %d' % (k[0], len(C[k[0]][0])) for k in KTAB))


for fn in sys.argv[1:]:
    name = fn.rsplit('.', 1)[0]
    report = name.startswith('report_')        # a figure of report.pdf: no legend of its own
    if report:
        name = name[len('report_'):]
    if fn == 'report_legend.pdf':
        ep.legend(fn)
    elif fn == 'errors.tex':
        e = {n: maxerr(n) for n in FIG}
        print('Ar max spline error (%%): E/N(Te) %.2f, Te(E/N) %.2f, mueN %.2f, Le %.2f'
              % tuple(e[n] for n in FIG))
        with open(fn, 'w') as f:
            f.write('% generated by make (plots.py): maximum spline errors in per cent, as in the figures\n')
            for n in FIG:
                f.write('\\def\\ArErr%s{%.2f}\n' % (n, e[n]))
    elif fn == 'knots.tex':
        knots_tex(fn)
    elif fn.endswith('.pdf') and name in FIG:
        a, kw = FIG[name]
        if report:
            ep.figure(fn, *a, **kw)
        else:                                  # stand-alone: one panel, no error panel
            ep.journal(fn, *a[:8], **kw, **JLOC.get(name, {}))
    else:
        raise SystemExit('plots.py: unknown file %s' % fn)
