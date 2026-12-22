"""Reader for bolsigminus (BOLSIG+) output written by SAVERESULTS format 2 (one table per
quantity group, one row per run, keyed by R#) or format 4 (E/N: one two-column table per
quantity), used by runs.py and fit.py in this folder (each species folder of model/thermo/doc
has its own copy).

read(fn) returns the transport columns, the forward rate coefficient of every process and the
net energy loss coefficient of every process, each as an array over the runs, plus the process
labels.  The deck must save the transport, rate and energy loss coefficients
(SAVERESULTS flags: transport 1, rates 1, energy loss 1; with format 4, reverse rates may be 1
too: those tables are skipped).
"""
import re
import numpy as np

EOKB = 11604.525          # e/kB in K/eV; Te = (2/3) <eps> e/kB
TD = 1.0e-21              # V m2 per Td
E_CH = 1.602176634e-19    # C


def _float(t):
    """bolsigminus prints 3-digit exponents without the 'E' (1.234-100)."""
    m = re.match(r'^([+-]?\d*\.?\d+)([+-]\d{2,3})$', t)
    return float(m.group(1) + 'e' + m.group(2)) if m else float(t)


def _block(L, start):
    """(column labels, data) of the R#-keyed table that follows the line starting with `start`."""
    i = [k for k, l in enumerate(L) if l.startswith(start)][0]
    names = []
    for l in L[i + 1:]:
        m = re.match(r'^\s?([AC]\d+)\s\s+(.*?)\s*$', l)
        if m:
            names.append((m.group(1), m.group(2)))
        elif l.strip().startswith('R#'):
            break
    j = [k for k, l in enumerate(L[i:]) if l.strip().startswith('R#')][0] + i
    rows = []
    for l in L[j + 1:]:
        if not l.strip():
            break
        rows.append([_float(t) for t in l.split()])
    return names, np.array(rows)


def _read4(L):
    """SAVERESULTS format 4 (E/N): one two-column table (E/N, value) per quantity, each headed by
    'E/N (Td)<tab>quantity'; a per-process table follows its process label line (C#)."""
    T, label, i = [], None, 0
    while i < len(L):
        l = L[i]
        m = re.match(r'^\s?(C\d+)\s\s+(.*?)\s*$', l)
        if m:
            label = m.groups()
        elif l.startswith('E/N (Td)'):
            q = l.split('\t', 1)[1].strip()
            rows = []
            for r in L[i + 1:]:
                if not r.strip():
                    break
                rows.append([_float(t) for t in r.split()])
            i += len(rows)
            T.append((q, label, np.array(rows)))
            label = None
        i += 1
    EN = T[0][2][:, 0]
    assert all(np.allclose(a[:, 0], EN) for _, _, a in T), 'tables with different E/N lists'
    one = {q: a[:, 1] for q, p, a in T if p is None}
    rate = [(p, a[:, 1]) for q, p, a in T if p is not None and q == 'Rate coefficient (m3/s)']
    loss = [(p, a[:, 1]) for q, p, a in T if p is not None and q == 'Energy loss coefficient (eV m3/s)']
    pw = ['Power /N (eV m3/s)', 'Elastic power loss /N (eV m3/s)', 'Inelastic power loss /N (eV m3/s)',
          'Growth power /N (eV m3/s)']
    return dict(EN=EN, eps=one['Mean energy (eV)'], muN=one['Mobility *N (1/m/V/s)'],
                DN=one['Diffusion coefficient *N (1/m/s)'], A30=np.nan_to_num(one['Error code']),
                power=np.c_[tuple(one[k] for k in pw)],
                rate=np.array([v for _, v in rate]).T, loss=np.array([v for _, v in loss]).T,
                rate_names=['%s %s' % n for n, _ in rate], loss_names=['%s %s' % n for n, _ in loss])


def read(fn):
    """bolsigminus.dat written by SAVERESULTS format 2 (Combined) or format 4 (E/N)."""
    L = open(fn).read().splitlines()
    if any(l.startswith('E/N (Td)\tMean energy (eV)') for l in L):
        d = _read4(L)
        d['Te'] = (2.0 / 3.0) * d['eps'] * EOKB
        return d
    tn, td = _block(L, ' Transport coefficients')
    rn, rd = _block(L, 'Rate coefficients')
    ln, ld = _block(L, 'Energy loss coefficients')
    ti = {n: 2 + m for m, (n, _) in enumerate(tn)}
    assert np.allclose(rd[:, 1], td[:, 1]) and np.allclose(ld[:, 1], td[:, 1])
    assert rd.shape[1] == 3 + len(rn) and ld.shape[1] == 3 + len(ln)
    col = lambda n: td[:, ti[n]] if n in ti else np.zeros(len(td))
    d = dict(EN=td[:, 1],                       # Td
             eps=col('A1'),                     # mean energy, eV
             muN=col('A2'),                     # mobility x N, 1/m/V/s
             DN=col('A6'),                      # diffusion coefficient x N, 1/m/s
             A30=np.nan_to_num(col('A30')),     # error code: 0 ok, -1 extrapolated xs, 1 failed
             power=np.c_[col('A20'), col('A21'), col('A22'), col('A23')],
             rate=rd[:, 3:],                    # forward rate coefficients, m3/s, columns = rate_names
             loss=ld[:, 3:],                    # net energy loss coefficients, eV m3/s, columns = loss_names
             rate_names=['%s %s' % n for n in rn],
             loss_names=['%s %s' % n for n in ln])
    d['Te'] = (2.0 / 3.0) * d['eps'] * EOKB
    return d


def thresholds(xsfile, pattern):
    """[(label, threshold eV)] of the EXCITATION blocks of a BOLSIG+ cross-section file whose
    process line matches the regular expression `pattern`, in file order."""
    L = open(xsfile).read().splitlines()
    out = []
    for i in range(1, len(L) - 1):
        if L[i - 1].strip() == 'EXCITATION' and re.match(pattern, L[i].strip()):
            out.append((L[i].strip(), float(L[i + 1].split()[0])))
    return out
