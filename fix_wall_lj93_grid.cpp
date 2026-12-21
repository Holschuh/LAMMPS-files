/* ----------------------------------------------------------------------
   fix wall/lj93/grid -- see fix_wall_lj93_grid.h and
   README_fix_wall_lj93_grid.md

   Potential of an atom at distance h from the wall (h = z - zw for side lo,
   h = zw - z for side hi), with a = a(kappa(x, y)):

     R(h) = 2/15 [(sig/h)^9 - (sig/rc)^9]
     A(h) =      (sig/h)^3 - (sig/rc)^3

     mode attract:  U = eps [R(h) - a A(h)]
     mode scale:    U = eps a [R(h) - A(h)]

   With a = 1 everywhere both modes are fix wall/lj93 (same energy offset).
   The forces are the exact negative gradient of U with the bilinear field,
   so they include lateral components  -dU/da * da/dkappa * grad(delta_kappa).
------------------------------------------------------------------------- */

#include "fix_wall_lj93_grid.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "input.h"
#include "update.h"
#include "utils.h"
#include "variable.h"

#include <cmath>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>

using namespace LAMMPS_NS;
using namespace FixConst;

static const char syntax[] =
    "Illegal fix wall/lj93/grid command, syntax is 'fix ID group-ID wall/lj93/grid "
    "<zw|v_name> <epsilon> <sigma> <cutoff> <substrate-map> map linear <a0> <a1> | map table <file> "
    "[mode attract|scale] [side lo|hi] [shift <sx> <sy>]'";

/* ---------------------------------------------------------------------- */

FixWallLJ93Grid::FixWallLJ93Grid(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), zvarstr(nullptr)
{
  if (narg < 8) error->all(FLERR, syntax);

  // wall position: number or equal-style variable

  zvar = -1;
  if (utils::strmatch(arg[3], "^v_")) {
    zvarstr = utils::strdup(arg[3] + 2);
    zwall = 0.0;
  } else {
    zwall = utils::numeric(FLERR, arg[3], false, lmp);
  }
  epsilon = utils::numeric(FLERR, arg[4], false, lmp);
  sigma = utils::numeric(FLERR, arg[5], false, lmp);
  cutoff = utils::numeric(FLERR, arg[6], false, lmp);
  mapfile = arg[7];
  if (sigma <= 0.0 || cutoff <= 0.0)
    error->all(FLERR, "fix wall/lj93/grid: sigma and cutoff must be positive");

  // keywords

  mode = ATTRACT;
  side = 1;
  shift_x = shift_y = 0.0;
  maptype = -1;
  map_a0 = map_a1 = 0.0;

  int iarg = 8;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "mode") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, syntax);
      if (strcmp(arg[iarg + 1], "attract") == 0) mode = ATTRACT;
      else if (strcmp(arg[iarg + 1], "scale") == 0) mode = SCALE;
      else error->all(FLERR, syntax);
      iarg += 2;
    } else if (strcmp(arg[iarg], "side") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, syntax);
      if (strcmp(arg[iarg + 1], "lo") == 0) side = 1;
      else if (strcmp(arg[iarg + 1], "hi") == 0) side = -1;
      else error->all(FLERR, syntax);
      iarg += 2;
    } else if (strcmp(arg[iarg], "shift") == 0) {
      if (iarg + 3 > narg) error->all(FLERR, syntax);
      shift_x = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      shift_y = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
      iarg += 3;
    } else if (strcmp(arg[iarg], "map") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, syntax);
      if (strcmp(arg[iarg + 1], "linear") == 0) {
        if (iarg + 4 > narg) error->all(FLERR, syntax);
        maptype = MAP_LINEAR;
        map_a0 = utils::numeric(FLERR, arg[iarg + 2], false, lmp);
        map_a1 = utils::numeric(FLERR, arg[iarg + 3], false, lmp);
        iarg += 4;
      } else if (strcmp(arg[iarg + 1], "table") == 0) {
        if (iarg + 3 > narg) error->all(FLERR, syntax);
        maptype = MAP_TABLE;
        tablefile = arg[iarg + 2];
        iarg += 3;
      } else
        error->all(FLERR, syntax);
    } else
      error->all(FLERR, syntax);
  }
  if (maptype < 0)
    error->all(FLERR, "fix wall/lj93/grid: keyword 'map linear <a0> <a1>' or 'map table <file>' is required");

  // potential coefficients, identical to fix wall/lj93

  coeff_r9 = 2.0 / 15.0 * epsilon * pow(sigma, 9.0);
  coeff_r3 = epsilon * pow(sigma, 3.0);
  coeff_f9 = 6.0 / 5.0 * epsilon * pow(sigma, 9.0);
  coeff_f3 = 3.0 * epsilon * pow(sigma, 3.0);
  double rinv = 1.0 / cutoff;
  double r3inv = rinv * rinv * rinv;
  offset_r9 = coeff_r9 * r3inv * r3inv * r3inv;
  offset_r3 = coeff_r3 * r3inv;

  read_map();
  if (maptype == MAP_TABLE) read_table();

  // range of the field (bilinear values stay between the node values)

  double vmin = values[0], vmax = values[0];
  for (double v : values) {
    vmin = std::min(vmin, v);
    vmax = std::max(vmax, v);
  }
  double amin, amax, d;
  strength(kappa0 + vmin, amin, d);
  strength(kappa0 + vmax, amax, d);
  if (comm->me == 0) {
    utils::logmesg(lmp,
                   "fix wall/lj93/grid: {} x {} nodes, spacing {} x {}, origin ({}, {}), "
                   "periodic {} {}\n  kappa from {:.6g} to {:.6g}, wall strength a from {:.6g} "
                   "to {:.6g} (mode {})\n",
                   nx, ny, dx, dy, x0, y0, periodic_x, periodic_y, kappa0 + vmin, kappa0 + vmax,
                   std::min(amin, amax), std::max(amin, amax), mode == ATTRACT ? "attract" : "scale");
    if (maptype == MAP_TABLE && (kappa0 + vmin < tab_k.front() || kappa0 + vmax > tab_k.back()))
      error->warning(FLERR,
                     "fix wall/lj93/grid: the field leaves the range of the map table; "
                     "a is held constant beyond its ends");
  }
  if (std::min(amin, amax) < 0.0 && comm->me == 0)
    error->warning(FLERR, "fix wall/lj93/grid: negative wall strength a somewhere on the wall");

  // fix behavior

  energy_global_flag = 1;
  virial_global_flag = virial_peratom_flag = 1;
  scalar_flag = 1;
  vector_flag = 1;
  size_vector = 4;
  global_freq = 1;
  extscalar = 1;
  extvector = 1;
  respa_level_support = 0;
  dynamic_group_allow = 1;

  force_flag = 0;
  for (int k = 0; k < 5; k++) fwall[k] = fwall_loc[k] = 0.0;
}

/* ---------------------------------------------------------------------- */

FixWallLJ93Grid::~FixWallLJ93Grid()
{
  delete[] zvarstr;
}

/* ---------------------------------------------------------------------- */

int FixWallLJ93Grid::setmask()
{
  int mask = 0;
  mask |= POST_FORCE;
  mask |= MIN_POST_FORCE;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixWallLJ93Grid::init()
{
  if (zvarstr) {
    zvar = input->variable->find(zvarstr);
    if (zvar < 0) error->all(FLERR, "fix wall/lj93/grid: variable {} does not exist", zvarstr);
    if (!input->variable->equalstyle(zvar))
      error->all(FLERR, "fix wall/lj93/grid: variable {} is not equal-style", zvarstr);
  }
  if (utils::strmatch(update->integrate_style, "^respa"))
    error->all(FLERR, "fix wall/lj93/grid does not support run_style respa");

  // the period of the map should be the period of the box

  if (comm->me == 0) {
    double lx = (nx - 1) * dx, ly = (ny - 1) * dy;
    if (periodic_x && domain->xperiodic && fabs(lx - domain->xprd) > 1e-6 * domain->xprd)
      error->warning(FLERR,
                     "fix wall/lj93/grid: map period in x ({}) differs from the box length ({})", lx,
                     domain->xprd);
    if (periodic_y && domain->yperiodic && fabs(ly - domain->yprd) > 1e-6 * domain->yprd)
      error->warning(FLERR,
                     "fix wall/lj93/grid: map period in y ({}) differs from the box length ({})", ly,
                     domain->yprd);
  }
}

/* ---------------------------------------------------------------------- */

void FixWallLJ93Grid::setup(int vflag)
{
  if (utils::strmatch(update->integrate_style, "^verlet")) post_force(vflag);
}

/* ---------------------------------------------------------------------- */

void FixWallLJ93Grid::min_setup(int vflag)
{
  post_force(vflag);
}

/* ---------------------------------------------------------------------- */

void FixWallLJ93Grid::min_post_force(int vflag)
{
  post_force(vflag);
}

/* ----------------------------------------------------------------------
   cell and position inside it along one axis; u in units of the spacing
------------------------------------------------------------------------- */

void FixWallLJ93Grid::locate(double u, int n, int periodic, int &i, double &t, int &inside) const
{
  const int ncell = n - 1;
  inside = 1;
  if (periodic) {
    u = fmod(u, (double) ncell);
    if (u < 0.0) u += ncell;
  } else if (u < 0.0) {
    u = 0.0;
    inside = 0;
  } else if (u > ncell) {
    u = ncell;
    inside = 0;
  }
  i = static_cast<int>(floor(u));
  if (i >= ncell) i = ncell - 1;
  if (i < 0) i = 0;
  t = u - i;
}

/* ----------------------------------------------------------------------
   bilinear delta_kappa and its gradient at a point in LAMMPS coordinates
   (same formulas as DropletRelaxer/substrate_map.py); beyond the end of a
   non-periodic map the field is held constant, as in DropletRelaxer
------------------------------------------------------------------------- */

void FixWallLJ93Grid::field(double x, double y, double &dk, double &dkdx, double &dkdy) const
{
  int i, j, inx, iny;
  double t, w;
  locate((x - shift_x - x0) / dx, nx, periodic_x, i, t, inx);
  locate((y - shift_y - y0) / dy, ny, periodic_y, j, w, iny);

  const double k00 = values[j * nx + i];
  const double k10 = values[j * nx + i + 1];
  const double k01 = values[(j + 1) * nx + i];
  const double k11 = values[(j + 1) * nx + i + 1];

  dk = (1.0 - w) * ((1.0 - t) * k00 + t * k10) + w * ((1.0 - t) * k01 + t * k11);
  dkdx = inx ? ((1.0 - w) * (k10 - k00) + w * (k11 - k01)) / dx : 0.0;
  dkdy = iny ? ((1.0 - t) * (k01 - k00) + t * (k11 - k10)) / dy : 0.0;
}

/* ----------------------------------------------------------------------
   wall strength a(kappa) and da/dkappa
------------------------------------------------------------------------- */

void FixWallLJ93Grid::strength(double kappa, double &a, double &dadk) const
{
  if (maptype == MAP_LINEAR) {
    a = map_a0 + map_a1 * kappa;
    dadk = map_a1;
    return;
  }
  const int n = tab_k.size();
  if (kappa <= tab_k[0]) {
    a = tab_a[0];
    dadk = 0.0;
    return;
  }
  if (kappa >= tab_k[n - 1]) {
    a = tab_a[n - 1];
    dadk = 0.0;
    return;
  }
  int lo = 0, hi = n - 1;    // bisection: tab_k[lo] <= kappa < tab_k[hi]
  while (hi - lo > 1) {
    int mid = (lo + hi) / 2;
    if (tab_k[mid] <= kappa) lo = mid;
    else hi = mid;
  }
  dadk = (tab_a[hi] - tab_a[lo]) / (tab_k[hi] - tab_k[lo]);
  a = tab_a[lo] + dadk * (kappa - tab_k[lo]);
}

/* ---------------------------------------------------------------------- */

void FixWallLJ93Grid::post_force(int vflag)
{
  double **x = atom->x;
  double **f = atom->f;
  int *mask = atom->mask;
  int nlocal = atom->nlocal;

  if (zvar >= 0) zwall = input->variable->compute_equal(zvar);

  v_init(vflag);
  for (int k = 0; k < 5; k++) fwall_loc[k] = 0.0;
  force_flag = 0;

  int onwall = 0;
  for (int i = 0; i < nlocal; i++) {
    if (!(mask[i] & groupbit)) continue;
    const double h = side * (x[i][2] - zwall);
    if (h >= cutoff) continue;
    if (h <= 0.0) {
      onwall = 1;
      continue;
    }

    const double rinv = 1.0 / h;
    const double r3inv = rinv * rinv * rinv;
    const double r9inv = r3inv * r3inv * r3inv;
    const double R = coeff_r9 * r9inv - offset_r9;    // eps * R(h)
    const double A = coeff_r3 * r3inv - offset_r3;    // eps * A(h)
    const double dR = -coeff_f9 * r9inv * rinv;       // eps * dR/dh
    const double dA = -coeff_f3 * r3inv * rinv;       // eps * dA/dh

    double dk, dkdx, dkdy, a, dadk;
    field(x[i][0], x[i][1], dk, dkdx, dkdy);
    strength(kappa0 + dk, a, dadk);

    double e, dedh, deda;
    if (mode == ATTRACT) {
      e = R - a * A;
      dedh = dR - a * dA;
      deda = -A;
    } else {
      e = a * (R - A);
      dedh = a * (dR - dA);
      deda = R - A;
    }

    const double fx = -deda * dadk * dkdx;
    const double fy = -deda * dadk * dkdy;
    const double fz = -dedh * side;

    f[i][0] += fx;
    f[i][1] += fy;
    f[i][2] += fz;

    fwall_loc[0] += e;
    fwall_loc[1] -= fx;
    fwall_loc[2] -= fy;
    fwall_loc[3] -= fz;
    fwall_loc[4] += 1.0;

    // virial: normal part only, as fix wall/lj93 does; the lateral forces
    // add a contribution that is not computed here

    if (evflag) v_tally(2, i, fz * side * h);
  }

  if (onwall) error->one(FLERR, "fix wall/lj93/grid: particle on or behind the wall surface");
}

/* ---------------------------------------------------------------------- */

double FixWallLJ93Grid::compute_scalar()
{
  if (force_flag == 0) {
    MPI_Allreduce(fwall_loc, fwall, 5, MPI_DOUBLE, MPI_SUM, world);
    force_flag = 1;
  }
  return fwall[0];
}

/* ----------------------------------------------------------------------
   0-2: total force on the wall, 3: number of atoms within the cutoff
------------------------------------------------------------------------- */

double FixWallLJ93Grid::compute_vector(int n)
{
  if (force_flag == 0) {
    MPI_Allreduce(fwall_loc, fwall, 5, MPI_DOUBLE, MPI_SUM, world);
    force_flag = 1;
  }
  return fwall[n + 1];
}

/* ----------------------------------------------------------------------
   DropletRelaxer substrate map, format 1; read by rank 0, broadcast
------------------------------------------------------------------------- */

void FixWallLJ93Grid::read_map()
{
  double head[8] = {0.0};    // nx ny x0 y0 dx dy px py ... kappa0 separately
  double k0 = 0.0;
  bigint nvalues = 0;

  if (comm->me == 0) {
    std::ifstream in(mapfile);
    if (!in) error->one(FLERR, "fix wall/lj93/grid: cannot open substrate map {}", mapfile);
    std::map<std::string, std::vector<std::string>> keys;
    std::string line;
    bool found_values = false;
    while (std::getline(in, line)) {
      line = line.substr(0, line.find('#'));
      std::istringstream ss(line);
      std::vector<std::string> words;
      std::string w;
      while (ss >> w) words.push_back(w);
      if (words.empty()) continue;
      if (words.size() == 1 && words[0] == "values") {
        found_values = true;
        break;
      }
      keys[words[0]] = std::vector<std::string>(words.begin() + 1, words.end());
    }
    auto need = [&](const std::string &k, size_t n) -> const std::vector<std::string> & {
      auto it = keys.find(k);
      if (it == keys.end() || it->second.size() < n)
        error->one(FLERR, "fix wall/lj93/grid: substrate map {}: no valid line '{}'", mapfile, k);
      return it->second;
    };
    if (!found_values) error->one(FLERR, "fix wall/lj93/grid: substrate map {}: no line 'values'", mapfile);
    if (utils::inumeric(FLERR, need("format", 1)[0], false, lmp) != 1)
      error->one(FLERR, "fix wall/lj93/grid: substrate map {}: only format 1 is supported", mapfile);
    const auto &g = need("grid", 2);
    const auto &o = need("origin", 2);
    const auto &s = need("spacing", 2);
    head[0] = utils::inumeric(FLERR, g[0], false, lmp);
    head[1] = utils::inumeric(FLERR, g[1], false, lmp);
    head[2] = utils::numeric(FLERR, o[0], false, lmp);
    head[3] = utils::numeric(FLERR, o[1], false, lmp);
    head[4] = utils::numeric(FLERR, s[0], false, lmp);
    head[5] = utils::numeric(FLERR, s[1], false, lmp);
    if (keys.count("periodic")) {
      const auto &p = need("periodic", 2);
      head[6] = utils::inumeric(FLERR, p[0], false, lmp);
      head[7] = utils::inumeric(FLERR, p[1], false, lmp);
    }
    k0 = utils::numeric(FLERR, need("kappa0", 1)[0], false, lmp);
    if (head[0] < 2 || head[1] < 2 || !(head[4] > 0.0) || !(head[5] > 0.0))
      error->one(FLERR, "fix wall/lj93/grid: substrate map {}: needs at least 2 x 2 nodes and positive spacings",
                 mapfile);

    nvalues = (bigint) head[0] * (bigint) head[1];
    values.reserve(nvalues);
    while (std::getline(in, line)) {
      line = line.substr(0, line.find('#'));
      const char *p = line.c_str();
      char *end;
      while (true) {
        while (*p == ' ' || *p == '\t' || *p == '\r') p++;
        if (*p == '\0') break;
        double v = strtod(p, &end);
        if (end == p) error->one(FLERR, "fix wall/lj93/grid: substrate map {}: bad number '{}'", mapfile, p);
        if (!std::isfinite(v)) error->one(FLERR, "fix wall/lj93/grid: substrate map {}: value not finite", mapfile);
        values.push_back(v);
        p = end;
      }
    }
    if ((bigint) values.size() != nvalues)
      error->one(FLERR, "fix wall/lj93/grid: substrate map {}: {} values instead of {} x {}", mapfile,
                 values.size(), (int) head[0], (int) head[1]);
  }

  MPI_Bcast(head, 8, MPI_DOUBLE, 0, world);
  MPI_Bcast(&k0, 1, MPI_DOUBLE, 0, world);
  nx = (int) head[0];
  ny = (int) head[1];
  x0 = head[2];
  y0 = head[3];
  dx = head[4];
  dy = head[5];
  periodic_x = (int) head[6];
  periodic_y = (int) head[7];
  kappa0 = k0;
  values.resize((size_t) nx * ny);
  MPI_Bcast(values.data(), nx * ny, MPI_DOUBLE, 0, world);
}

/* ----------------------------------------------------------------------
   map table: lines "kappa a", kappa = cos(theta) increasing
------------------------------------------------------------------------- */

void FixWallLJ93Grid::read_table()
{
  int n = 0;
  if (comm->me == 0) {
    std::ifstream in(tablefile);
    if (!in) error->one(FLERR, "fix wall/lj93/grid: cannot open map table {}", tablefile);
    std::string line;
    while (std::getline(in, line)) {
      line = line.substr(0, line.find('#'));
      std::istringstream ss(line);
      double k, a;
      if (!(ss >> k)) continue;
      if (!(ss >> a)) error->one(FLERR, "fix wall/lj93/grid: map table {}: line needs 'kappa a'", tablefile);
      tab_k.push_back(k);
      tab_a.push_back(a);
    }
    n = tab_k.size();
    if (n < 2) error->one(FLERR, "fix wall/lj93/grid: map table {} needs at least two lines", tablefile);
    for (int k = 1; k < n; k++)
      if (!(tab_k[k] > tab_k[k - 1]))
        error->one(FLERR, "fix wall/lj93/grid: map table {}: kappa must increase strictly", tablefile);
  }
  MPI_Bcast(&n, 1, MPI_INT, 0, world);
  tab_k.resize(n);
  tab_a.resize(n);
  MPI_Bcast(tab_k.data(), n, MPI_DOUBLE, 0, world);
  MPI_Bcast(tab_a.data(), n, MPI_DOUBLE, 0, world);
}
