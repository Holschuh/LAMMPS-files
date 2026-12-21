/* -*- c++ -*- ----------------------------------------------------------
   fix wall/lj93/grid

   Flat Lennard-Jones 9-3 wall whose wettability varies laterally.  The
   lateral field is read from a DropletRelaxer substrate map
   (<run>.substrate.dat): delta_kappa(x, y) = cos(theta(x, y)) - kappa0 at the
   nodes of a rectangular grid, bilinear in between.  A map (linear or table)
   turns kappa = kappa0 + delta_kappa into the strength a(x, y) of the wall,
   which scales either the attractive term only (mode attract) or the whole
   potential (mode scale).

   See README_fix_wall_lj93_grid.md for the syntax and the physics.

   This file is meant to be copied into lammps/src before LAMMPS is built.
------------------------------------------------------------------------- */

#ifdef FIX_CLASS
// clang-format off
FixStyle(wall/lj93/grid,FixWallLJ93Grid);
// clang-format on
#else

#ifndef LMP_FIX_WALL_LJ93_GRID_H
#define LMP_FIX_WALL_LJ93_GRID_H

#include "fix.h"

#include <string>
#include <vector>

namespace LAMMPS_NS {

class FixWallLJ93Grid : public Fix {
 public:
  FixWallLJ93Grid(class LAMMPS *, int, char **);
  ~FixWallLJ93Grid() override;
  int setmask() override;
  void init() override;
  void setup(int) override;
  void min_setup(int) override;
  void post_force(int) override;
  void min_post_force(int) override;

  double compute_scalar() override;
  double compute_vector(int) override;

  // evaluation of the lateral field, public for tests and for derived styles
  void field(double x, double y, double &dk, double &dkdx, double &dkdy) const;
  void strength(double kappa, double &a, double &dadk) const;

 private:
  enum { ATTRACT, SCALE };
  enum { MAP_LINEAR, MAP_TABLE };

  // wall
  double zwall;
  char *zvarstr;
  int zvar;
  int side;                     // +1: wall below the atoms (lo), -1: above (hi)
  double epsilon, sigma, cutoff;
  double coeff_r9, coeff_r3;    // energy: eps*2/15*sig^9, eps*sig^3
  double coeff_f9, coeff_f3;    // force:  eps*6/5*sig^9,  3*eps*sig^3
  double offset_r9, offset_r3;  // energy terms at the cutoff
  int mode;

  // substrate map (DropletRelaxer format 1)
  std::string mapfile;
  int nx, ny;                   // number of NODES (both ends included)
  double x0, y0, dx, dy;
  int periodic_x, periodic_y;
  double kappa0;
  std::vector<double> values;   // values[j*nx + i] at (x0 + i dx, y0 + j dy)
  double shift_x, shift_y;      // grid coordinate = LAMMPS coordinate - shift

  // kappa -> a
  int maptype;
  double map_a0, map_a1;        // a = map_a0 + map_a1 * kappa
  std::string tablefile;
  std::vector<double> tab_k, tab_a;

  int force_flag;
  double fwall[5], fwall_loc[5];    // energy, force on the wall (3), atoms in range

  void read_map();
  void read_table();
  void locate(double u, int n, int periodic, int &i, double &t, int &inside) const;
};

}    // namespace LAMMPS_NS

#endif
#endif
