"""Tests of fix wall/lj93/grid through the LAMMPS Python module.

Needs a LAMMPS built with fix_wall_lj93_grid.{h,cpp} in src/ as a shared
library (python module `lammps`) and numpy.  If DropletRelaxer is importable,
the field is also compared with DropletRelaxer's own evaluation.

    python tests/test_fix_wall_lj93_grid.py

Every test prints its largest deviation and fails with AssertionError.
"""

import math
import os
import sys
import tempfile

import numpy as np
from lammps import lammps

EPS, SIG, RC, ZW = 1.3, 0.9, 3.0, 0.0
LX, LY = 20.0, 16.0
TMP = tempfile.mkdtemp(prefix="wallgrid_")


def write_map(path, values, x0, y0, dx, dy, kappa0, periodic=(1, 1)):
    """Same format as DropletRelaxer/substrate_map.py (format 1)."""
    ny, nx = values.shape
    with open(path, "w") as f:
        f.write("# test map\nformat 1\ngeometry strip\ngamma_lv 0.88\n")
        f.write(f"kappa0 {kappa0:.17g}\ngrid {nx} {ny}\norigin {x0:.17g} {y0:.17g}\n")
        f.write(f"spacing {dx:.17g} {dy:.17g}\nperiodic {periodic[0]} {periodic[1]}\n")
        f.write("roughness chemical\ndefects 0\nerror 0\nvalues\n")
        flat = values.ravel()
        for i in range(0, len(flat), 5):
            f.write(" ".join("%.17g" % v for v in flat[i:i + 5]) + "\n")


def random_map(nx=21, ny=17, amp=0.4, seed=1):
    """Periodic random field on (nx, ny) nodes over LX x LY, x from -LX/2."""
    rng = np.random.default_rng(seed)
    v = amp * rng.standard_normal((ny - 1, nx - 1))
    v = np.pad(v, ((0, 1), (0, 1)), mode="wrap")
    return v, -0.5 * LX, 0.0, LX / (nx - 1), LY / (ny - 1)


def bilinear(values, x0, y0, dx, dy, x, y):
    """Reference: the formula of DropletRelaxer, periodic wrap."""
    ny, nx = values.shape
    u = np.mod((x - x0) / dx, nx - 1)
    v = np.mod((y - y0) / dy, ny - 1)
    i = np.minimum(np.floor(u).astype(int), nx - 2)
    j = np.minimum(np.floor(v).astype(int), ny - 2)
    t, w = u - i, v - j
    k00, k10, k01, k11 = values[j, i], values[j, i + 1], values[j + 1, i], values[j + 1, i + 1]
    return (1 - w) * ((1 - t) * k00 + t * k10) + w * ((1 - t) * k01 + t * k11)


def make(fixline, positions, box_z=(-1.0, 10.0)):
    lmp = lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
    lmp.commands_string(f"""
        units lj
        atom_style atomic
        boundary p p f
        region box block {-0.5 * LX} {0.5 * LX} 0 {LY} {box_z[0]} {box_z[1]}
        create_box 1 box
        mass 1 1.0
        pair_style zero 1.0
        pair_coeff * *
        """)
    for p in positions:
        lmp.command(f"create_atoms 1 single {p[0]:.15g} {p[1]:.15g} {p[2]:.15g} units box remap yes")
    lmp.command(fixline)
    lmp.command("fix_modify W energy yes")
    lmp.command("thermo_style custom step pe f_W")
    lmp.command("run 0 post no")
    return lmp


def forces(lmp):
    n = lmp.get_natoms()
    return np.ctypeslib.as_array(lmp.gather_atoms("f", 1, 3)).reshape(n, 3).copy()


def energy(lmp):
    return lmp.extract_fix("W", 0, 0)


def single_energy(fixline, p):
    lmp = make(fixline, [p])
    e = energy(lmp)
    lmp.close()
    return e


def random_positions(n, seed=2, zmin=0.75, zmax=RC + 0.5):
    rng = np.random.default_rng(seed)
    return np.column_stack([rng.uniform(-0.5 * LX, 0.5 * LX, n), rng.uniform(0, LY, n),
                            rng.uniform(zmin, zmax, n)])


def test_homogeneous_equals_wall_lj93():
    path = os.path.join(TMP, "zero.dat")
    v, x0, y0, dx, dy = random_map(amp=0.0)
    write_map(path, v, x0, y0, dx, dy, kappa0=0.3)
    pos = random_positions(200)
    worst = 0.0
    for mode in ("attract", "scale"):
        a = make(f"fix W all wall/lj93/grid {ZW} {EPS} {SIG} {RC} {path} map linear 1.0 0.0 mode {mode}", pos)
        b = make(f"fix W all wall/lj93 zlo {ZW} {EPS} {SIG} {RC}", pos)
        df = np.abs(forces(a) - forces(b)).max()
        de = abs(energy(a) - energy(b))
        worst = max(worst, df, de)
        assert df < 1e-10 and de < 1e-10, (mode, df, de)
        a.close(), b.close()
    print(f"homogeneous == fix wall/lj93          max deviation {worst:.2e}")


def test_finite_differences():
    path = os.path.join(TMP, "rand.dat")
    table = os.path.join(TMP, "table.dat")
    v, x0, y0, dx, dy = random_map()
    write_map(path, v, x0, y0, dx, dy, kappa0=0.1)
    with open(table, "w") as f:
        f.write("# kappa a\n-1.0 0.2\n-0.3 0.6\n0.2 0.9\n0.6 1.3\n1.0 1.5\n")
    rng = np.random.default_rng(5)
    worst = 0.0
    for extra in ("map linear 0.8 0.5 mode attract", "map linear 0.8 0.5 mode scale",
                  f"map table {table} mode attract", "map linear 0.8 0.5 side hi"):
        side_hi = "side hi" in extra
        zw = 6.0 if side_hi else ZW
        fixline = f"fix W all wall/lj93/grid {zw} {EPS} {SIG} {RC} {path} {extra}"
        for _ in range(12):
            p = np.array([rng.uniform(-0.5 * LX, 0.5 * LX), rng.uniform(0, LY),
                          rng.uniform(0.85, 2.8)])
            if side_hi:
                p[2] = zw - p[2]
            # keep away from cell edges, where the lateral force jumps
            for k, (o, d) in enumerate(((x0, dx), (y0, dy))):
                t = ((p[k] - o) / d) % 1.0
                if min(t, 1 - t) < 0.05:
                    p[k] += 0.1 * d
            lmp = make(fixline, [p])
            f = forces(lmp)[0]
            lmp.close()
            h = 1e-6
            fd = np.zeros(3)
            for k in range(3):
                pp, pm = p.copy(), p.copy()
                pp[k] += h
                pm[k] -= h
                fd[k] = -(single_energy(fixline, pp) - single_energy(fixline, pm)) / (2 * h)
            err = np.abs(f - fd).max() / max(1.0, np.abs(f).max())
            worst = max(worst, err)
            assert err < 1e-5, (extra, p, f, fd)
    print(f"forces == -grad(energy), 48 points      max rel. deviation {worst:.2e}")


def test_field_matches_reference():
    """Recover kappa at the atom from the energy (mode attract, linear map)
    and compare with the bilinear reference and with DropletRelaxer."""
    path = os.path.join(TMP, "rand.dat")
    v, x0, y0, dx, dy = random_map()
    kappa0, a0, a1 = 0.1, 0.8, 0.5
    write_map(path, v, x0, y0, dx, dy, kappa0)
    pos = random_positions(300, seed=9, zmin=1.0, zmax=2.5)
    h = pos[:, 2] - ZW
    R = 2.0 / 15.0 * ((SIG / h) ** 9 - (SIG / RC) ** 9)
    A = (SIG / h) ** 3 - (SIG / RC) ** 3
    def recovered(shift):
        fix = f"fix W all wall/lj93/grid {ZW} {EPS} {SIG} {RC} {path} map linear {a0} {a1} shift {shift[0]} {shift[1]}"
        got = np.array([single_energy(fix, p) for p in pos])
        return ((R - got / EPS) / A - a0) / a1 - kappa0

    dk = recovered((0.0, 0.0))
    err = np.abs(dk - bilinear(v, x0, y0, dx, dy, pos[:, 0], pos[:, 1])).max()
    # shifted map: the grid leaves the box, so the periodic wrap is exercised
    sx, sy = 7.3, -3.1
    err_shift = np.abs(recovered((sx, sy)) - bilinear(v, x0, y0, dx, dy, pos[:, 0] - sx, pos[:, 1] - sy)).max()
    assert err < 1e-9 and err_shift < 1e-9, (err, err_shift)
    msg = f"field == bilinear reference, 300 pts   max deviation {max(err, err_shift):.2e} (also shifted)"
    try:
        from DropletRelaxer.substrate_map import MapField, read_map
        field = MapField(None, read_map(path))
        err_dr = np.abs(dk - field.delta_kappa(pos[:, 0], pos[:, 1])).max()
        assert err_dr < 1e-9, err_dr
        msg += f"; == DropletRelaxer {err_dr:.2e}"
    except ImportError:
        msg += "; DropletRelaxer not importable, skipped"
    print(msg)


def test_wall_force_vector():
    """f_W[1..3] is minus the sum of the forces on the atoms."""
    path = os.path.join(TMP, "rand.dat")
    v, x0, y0, dx, dy = random_map()
    write_map(path, v, x0, y0, dx, dy, kappa0=0.1)
    pos = random_positions(100)
    lmp = make(f"fix W all wall/lj93/grid {ZW} {EPS} {SIG} {RC} {path} map linear 0.8 0.5", pos)
    f = forces(lmp).sum(axis=0)
    fw = np.array([lmp.extract_fix("W", 0, 1, k) for k in range(3)])
    n = lmp.extract_fix("W", 0, 1, 3)
    lmp.close()
    err = np.abs(f + fw).max()
    assert err < 1e-9 and n == np.sum(pos[:, 2] < RC), (err, n)
    print(f"wall force == -sum(atom forces)         max deviation {err:.2e}")


if __name__ == "__main__":
    test_homogeneous_equals_wall_lj93()
    test_finite_differences()
    test_field_matches_reference()
    test_wall_force_vector()
    print("all tests passed")
