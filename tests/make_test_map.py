"""Writes map.dat: a smooth periodic random delta_kappa field (rms 0.3) on
40 x 32 sigma, the box of tests/in.film.  Same file format as DropletRelaxer.

    python tests/make_test_map.py && lmp -in tests/in.film -var grid 1
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_fix_wall_lj93_grid import write_map  # noqa: E402

rng = np.random.default_rng(3)
nx, ny = 81, 65
F = np.fft.fft2(rng.standard_normal((ny - 1, nx - 1)))
ky, kx = np.fft.fftfreq(ny - 1)[:, None], np.fft.fftfreq(nx - 1)[None, :]
F[np.hypot(kx, ky) > 0.08] = 0
v = np.real(np.fft.ifft2(F))
v *= 0.3 / v.std()
write_map("map.dat", np.pad(v, ((0, 1), (0, 1)), mode="wrap"), 0.0, 0.0, 40 / (nx - 1), 32 / (ny - 1), kappa0=0.0)
