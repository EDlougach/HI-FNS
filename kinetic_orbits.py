"""Shared full-orbit integration for kinetic diagnostics and benchmarks."""

from contextlib import contextmanager
import ctypes
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.integrate import cumulative_trapezoid


@contextmanager
def integrator(*, profiles=False, shape_header=None, off_midplane=False):
    """Build the Cartesian Boris integrator in a private directory."""
    with tempfile.TemporaryDirectory() as folder:
        so = Path(folder) / "orbit.so"
        include = []
        if shape_header is not None:
            header = Path(folder) / "shape.h"
            header.write_text(shape_header)
            include = ["-include", str(header)]
        source = Path(__file__).parent / "benchmarks" / "sorokina_orbit.c"
        subprocess.run(["cc", *include, "-std=c99", "-O3", "-march=native", "-fno-math-errno", "-ffp-contract=off",
                        "-shared", "-fPIC", str(source), "-lm", "-o", str(so)],
                       check=True)
        lib = ctypes.CDLL(str(so))
        solve = lib.profile_weights if profiles else lib.orbit_weights
        array = np.ctypeslib.ndpointer(np.float64, ndim=2, flags="C_CONTIGUOUS")
        solve.argtypes = [ctypes.c_size_t, array, array] + [ctypes.c_double]*8 + [ctypes.c_int]*2
        if profiles:
            solve.argtypes += [array, array, ctypes.c_int, ctypes.c_int]
        solve.restype = None
        if off_midplane:
            yield solve
        else:
            def midplane(count, velocity, output, R0, a, q, R, *args):
                solve(count, velocity, output, R0, a, q, R, 0., *args)

            yield midplane


def table(name, primitive, values, grid):
    """C linear interpolation plus its exact primitive. Hold coefficients outside the LCFS."""
    n = len(values)-1

    def array(v):
        return ",".join(format(a, ".17g") for a in v)
    return f"""
static const double {name}_v[] = {{{array(values)}}};
static const double {name}_p[] = {{{array(cumulative_trapezoid(values, grid, initial=0.))}}};
static inline double {name}(double y) {{
    if (y >= 1.) return {name}_v[{n}];
    double s = y*{n};
    int i = (int)s;
    return {name}_v[i]+(s-i)*({name}_v[i+1]-{name}_v[i]);
}}
static inline double {primitive}(double y) {{
    int i = y >= 1. ? {n} : (int)(y*{n});
    return {name}_p[i]+.5*(y-(double)i/{n})*({name}_v[i]+{name}(y));
}}
"""


def field_header(kappa, delta, grid, correction, electric):
    return f"""#define SHAPED_ORBITS
#define PROFILE_ER
#define KAPPA {kappa:.17g}
#define TRI {delta:.17g}
static inline double radius2(double dr,double z,double a) {{
    double l=z/KAPPA, u=dr+TRI*l*l/a;
    return u*u+l*l;
}}
""" + table("correction", "flux", correction, grid) \
    + table("electric", "potential", electric, grid)
