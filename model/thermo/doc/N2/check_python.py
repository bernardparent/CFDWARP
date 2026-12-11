"""Checks, before any species is built, that the python given to make has what the spline
scripts need (see requirements.txt).  Silent when everything is there; otherwise says what is
missing and how to get it, and exits with code 1 so that make stops at once.

  make PYTHON=/path/to/python     selects another interpreter (default: python3)
"""
import os, sys

PYMIN = (3, 9)
MODULES = (('numpy', '1.21'), ('scipy', '1.7'), ('matplotlib', '3.5'))

def vtuple(s):
    out = []
    for p in s.split('.')[:2]:
        d = ''.join(c for c in p if c.isdigit())
        out.append(int(d) if d else 0)
    return tuple(out)

problems = []
if sys.version_info[:2] < PYMIN:
    problems.append('python %d.%d found, %d.%d or newer needed'
                    % (sys.version_info[0], sys.version_info[1], PYMIN[0], PYMIN[1]))
else:
    for name, vmin in MODULES:
        try:
            m = __import__(name)
        except ImportError:
            problems.append('%s is not installed' % name)
            continue
        if vtuple(m.__version__) < vtuple(vmin):
            problems.append('%s %s found, %s or newer needed' % (name, m.__version__, vmin))

if problems:
    req = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'requirements.txt')
    sys.stderr.write(
        '\nmake: the python used by make (%s) cannot run the spline scripts:\n' % sys.executable
        + ''.join('  - %s\n' % p for p in problems)
        + '\nEither install the packages for this python:\n'
        + '  %s -m pip install -r %s\n' % (sys.executable, req)
        + 'or make a separate environment and point make at it:\n'
        + '  python3 -m venv $HOME/eimpact-venv\n'
        + '  $HOME/eimpact-venv/bin/pip install -r %s\n' % req
        + '  make PYTHON=$HOME/eimpact-venv/bin/python\n\n')
    sys.exit(1)
