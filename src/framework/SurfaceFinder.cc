/*******************************************************************************
 * Copyright (c) The JETSCAPE Collaboration, 2018
 *
 * Modular, task-based framework for simulating all aspects of heavy-ion
 *collisions
 *
 * For the list of contributors see AUTHORS.
 *
 * Report issues at https://github.com/JETSCAPE/JETSCAPE/issues
 *
 * or via email to bugs.jetscape@gmail.com
 *
 * Distributed under the GNU General Public License 3.0 (GPLv3 or later).
 * See COPYING for details.
 ******************************************************************************/
// This is a general basic class for a hyper-surface finder

#include "SurfaceFinder.h"

#include <Cornelius/Cornelius.h>
using JetscapeCornelius::Cornelius;
#include <cmath>
#include <cstdlib>
#include <iomanip>

#include "FluidEvolutionHistory.h"
#include "JetScapeLogger.h"
#include "RealType.h"

namespace Jetscape {

/**
 * @brief Prepares a `SurfaceCellInfo` object with the given parameters.
 *
 * This function constructs a `SurfaceCellInfo` object by populating its fields
 * with the provided space-time coordinates, normal vector components, and
 * fluid cell properties. The resulting `SurfaceCellInfo` encapsulates all
 * necessary information about a surface element for further processing or
 * output.
 *
 * @param tau Proper time coordinate of the surface cell.
 * @param x X coordinate of the surface cell.
 * @param y Y coordinate of the surface cell.
 * @param eta Pseudorapidity coordinate of the surface cell.
 * @param da0 Normal vector component in the tau direction.
 * @param da1 Normal vector component in the x direction.
 * @param da2 Normal vector component in the y direction.
 * @param da3 Normal vector component in the eta direction.
 * @param fluid_cell The `FluidCellInfo` object containing fluid properties at
 * the surface cell location.
 * @return A fully populated `SurfaceCellInfo` object representing the surface
 * element.
 */
SurfaceFinder::SurfaceFinder(const Jetscape::real T_in,
                             const EvolutionHistory &bulk_data,
                             const Jetscape::real tau_start_in)
    : bulk_info(bulk_data) {
  T_cut = T_in;
  tau_start = tau_start_in;
  JSINFO << "Find a surface with temperature T = " << T_cut;
  if (tau_start > 0.) {
    JSINFO << "Skipping tau < " << tau_start
           << " fm/c (warm-up exclusion for still-forming fields).";
  }
  boost_invariant = bulk_info.is_boost_invariant();
  if (boost_invariant) {
    JSINFO << "Hydro medium is boost invariant.";
  } else {
    JSINFO << "Hydro medium is not boost invariant.";
  }
  JSINFO << "Number of fluid cells = " << bulk_info.get_data_size();
}

/**
 * @brief Destructor for the `SurfaceFinder` class.
 *
 * This destructor clears the `surface_cell_list` to free up memory resources.
 * It ensures that all dynamically allocated memory for surface cells is
 * released when a `SurfaceFinder` object goes out of scope or is explicitly
 * deleted.
 */
SurfaceFinder::~SurfaceFinder() { surface_cell_list.clear(); }

/**
 * @brief Finds and constructs the full hypersurface in a 3D space-time grid.
 *
 * This function iterates through a predefined space-time grid to identify
 * the freeze-out hypersurface using the Cornelius algorithm. It initializes
 * a 3D grid, iterates over time and spatial coordinates, checks for
 * intersections, and extracts surface elements to store them in
 * `surface_cell_list`.
 */
void SurfaceFinder::Find_full_hypersurface() {
  char *surf_path = std::getenv("SURF_PATH");
  std::string surf_path_str;
  std::string filename;
  if (surf_path != NULL) {
    JSINFO << "SURF_PATH is set to " << surf_path;
    surf_path_str = std::string(surf_path);
    filename = surf_path_str + "/hypersurface.dat";
  } else {
    JSINFO << "SURF_PATH is not set.";
    filename = "hypersurface.dat";
  }

  if (boost_invariant) {
    JSINFO << "Finding a 2+1D hyper-surface at T = " << T_cut << " GeV ...";
    Find_full_hypersurface_3D();
  } else {
    JSINFO << "Finding a 3+1D hyper-surface at T = " << T_cut << " GeV ...";
    Find_full_hypersurface_4D();
  }
}

/**
 * @brief Checks if the temperature values in the cube intersect the cutoff
 * temperature.
 *
 * @param tau Central value of tau.
 * @param x Central value of x.
 * @param y Central value of y.
 * @param dt Time step size.
 * @param dx X step size.
 * @param dy Y step size.
 * @param cube 3D array to store temperature values of the grid cell.
 * @return True if the temperature values intersect the cutoff temperature,
 * false otherwise.
 */
bool SurfaceFinder::check_intersect_3D(
    Jetscape::real tau, Jetscape::real x, Jetscape::real y, Jetscape::real dt,
    Jetscape::real dx, Jetscape::real dy,
    std::array<std::array<std::array<double, 2>, 2>, 2> &cube) {
  bool intersect = true;

  auto tau_low = tau - dt / 2.;
  auto tau_high = tau + dt / 2.;
  auto x_left = x - dx / 2.;
  auto x_right = x + dx / 2.;
  auto y_left = y - dy / 2.;
  auto y_right = y + dy / 2.;

  auto fluid_cell = bulk_info.get(tau_low, x_left, y_left, 0.0);
  cube[0][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_left, y_right, 0.0);
  cube[0][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_left, 0.0);
  cube[0][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_right, 0.0);
  cube[0][1][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_left, 0.0);
  cube[1][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_right, 0.0);
  cube[1][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_left, 0.0);
  cube[1][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_right, 0.0);
  cube[1][1][1] = fluid_cell.temperature;

  if ((T_cut - cube[0][0][0]) * (cube[1][1][1] - T_cut) < 0.0)
    if ((T_cut - cube[0][1][0]) * (cube[1][0][1] - T_cut) < 0.0)
      if ((T_cut - cube[0][1][1]) * (cube[1][0][0] - T_cut) < 0.0)
        if ((T_cut - cube[0][0][1]) * (cube[1][1][0] - T_cut) < 0.0)
          intersect = false;

  return (intersect);
}

/**
 * @brief Finds and constructs the full hypersurface in a 3D space-time grid.
 *
 * This function iterates through a predefined space-time grid to identify
 * the freeze-out hypersurface using the Cornelius algorithm. It initializes
 * a 3D grid, iterates over time and spatial coordinates, checks for
 * intersections, and extracts surface elements to store them in
 * `surface_cell_list`.
 *
 * @note This function dynamically allocates memory for a 3D cube and ensures
 * proper cleanup.
 */
void SurfaceFinder::Find_full_hypersurface_3D() {
  auto grid_tau0 = bulk_info.Tau0();
  auto grid_tauf = bulk_info.TauMax();
  auto grid_x0 = bulk_info.XMin();
  auto grid_xf = bulk_info.XMax();
  auto grid_y0 = bulk_info.YMin();
  auto grid_yf = bulk_info.YMax();

  // Search grid spacing must match the simulation's own native grid, not an
  // arbitrary fixed value -- a hardcoded 0.1/0.2/0.2 here (now fixed) used to
  // run the Cornelius search on a grid structurally out of phase with
  // hydro modules whose native spacing differs (e.g. FnoHydro's
  // dx=0.3125/deta=0.125), aliasing the smooth input field into a spurious
  // checkerboard pattern in the resulting hypersurface. See
  // js-contrib/contribs/FnoHydro/PARTICLIZATION_INVESTIGATION.md, "The
  // freeze-out surface's geometry itself" / "Root cause of the checkerboard
  // pattern" for the full writeup.
  Jetscape::real grid_dt = bulk_info.dtau;
  Jetscape::real grid_dx = bulk_info.dx;
  Jetscape::real grid_dy = bulk_info.dy;

  const int dim = 3;
  std::array<double, 4> lattice_spacing{{grid_dt, grid_dx, grid_dy, 1.0}};

  // See the matching comment in Find_full_hypersurface_4D(): span exactly
  // [Min(), Max()], not the symmetric-domain assumption abs(2*min)/spacing,
  // which overshoots Max() by half a search cube and spuriously surfaces
  // the last x/y slice against an out-of-range all-zero cell.
  const int ntime = static_cast<int>((grid_tauf - grid_tau0) / grid_dt);
  const int nx = static_cast<int>((grid_xf - grid_x0) / grid_dx);
  const int ny = static_cast<int>((grid_yf - grid_y0) / grid_dy);

  int surface_cell_list_sz = ntime * nx * ny;
  std::vector<std::vector<SurfaceCellInfo>> surface_cell_list_local;
  surface_cell_list_local.resize(surface_cell_list_sz);

#pragma omp parallel
  {
    std::array<std::array<std::array<double, 2>, 2>, 2>
        cube{};  // zero-initialized 2x2x2 cube

    std::unique_ptr<Cornelius> cornelius_ptr(new Cornelius());
    cornelius_ptr->init_cornelius(dim, T_cut, lattice_spacing);

#pragma omp for collapse(3)
    for (int itime = 0; itime < ntime; itime++) {
      for (int i = 0; i < nx; i++) {
        for (int j = 0; j < ny; j++) {
          // loop over time evolution
          auto tau_local = grid_tau0 + (itime + 0.5) * grid_dt;
          if (tau_start > 0. && tau_local < tau_start) continue;

          // loops over the transverse plane
          auto x_local = grid_x0 + (i + 0.5) * grid_dx;

          auto y_local = grid_y0 + (j + 0.5) * grid_dy;
          bool intersect = check_intersect_3D(tau_local, x_local, y_local,
                                              grid_dt, grid_dx, grid_dy, cube);
          if (intersect) {
            cornelius_ptr->find_surface_3d(cube);
            for (int isurf = 0; isurf < cornelius_ptr->get_number_elements();
                 isurf++) {
              auto tau_center = (cornelius_ptr->get_centroid_element(isurf, 0) +
                                 tau_local - grid_dt / 2.);
              auto x_center = (cornelius_ptr->get_centroid_element(isurf, 1) +
                               x_local - grid_dx / 2.);
              auto y_center = (cornelius_ptr->get_centroid_element(isurf, 2) +
                               y_local - grid_dy / 2.);

              auto da_tau = cornelius_ptr->get_normal_element(isurf, 0);
              auto da_x = cornelius_ptr->get_normal_element(isurf, 1);
              auto da_y = cornelius_ptr->get_normal_element(isurf, 2);

              auto fluid_cell =
                  bulk_info.get(tau_center, x_center, y_center, 0.0);
              auto surface_cell =
                  PrepareASurfaceCell(tau_center, x_center, y_center, 0.0,
                                      da_tau, da_x, da_y, 0.0, fluid_cell);
              surface_cell_list_local[itime * nx * ny + i * ny + j].push_back(
                  surface_cell);
            }
          }
        }
      }
    }  // end of omp for loop
  }    // end of omp parallel region

  // reduction of local 2D vector to 1D class member vector
  for (int i = 0; i < surface_cell_list_sz; i++) {
    for (int j = 0; j < surface_cell_list_local[i].size(); j++) {
      surface_cell_list.push_back(surface_cell_list_local[i][j]);
    }
  }
}

/**
 * @brief Checks for an intersection between the hypersurface and a 4D
 * space-time grid cell.
 *
 * This function determines whether the freeze-out hypersurface intersects
 * a given space-time grid cell by evaluating the temperature values at its
 * corners. If an intersection is detected, it updates the provided `cube` with
 * temperature values.
 *
 * @param tau   Proper time coordinate at the center of the cell.
 * @param x     X coordinate at the center of the cell.
 * @param y     Y coordinate at the center of the cell.
 * @param eta   Pseudorapidity coordinate at the center of the cell.
 * @param dt    Proper time step size.
 * @param dx    X step size.
 * @param dy    Y step size.
 * @param deta  Eta step size.
 * @param cube  4D array to store temperature values at grid points.
 * @return True if an intersection occurs, false otherwise.
 */
bool SurfaceFinder::check_intersect_4D(
    Jetscape::real tau, Jetscape::real x, Jetscape::real y, Jetscape::real eta,
    Jetscape::real dt, Jetscape::real dx, Jetscape::real dy,
    Jetscape::real deta,
    std::array<std::array<std::array<std::array<double, 2>, 2>, 2>, 2> &cube) {
  bool intersect = true;

  auto tau_low = tau - dt / 2.;
  auto tau_high = tau + dt / 2.;
  auto x_left = x - dx / 2.;
  auto x_right = x + dx / 2.;
  auto y_left = y - dy / 2.;
  auto y_right = y + dy / 2.;
  auto eta_left = eta - deta / 2.;
  auto eta_right = eta + deta / 2.;

  auto fluid_cell = bulk_info.get(tau_low, x_left, y_left, eta_left);
  cube[0][0][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_left, y_left, eta_right);
  cube[0][0][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_left, y_right, eta_left);
  cube[0][0][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_left, y_right, eta_right);
  cube[0][0][1][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_left, eta_left);
  cube[0][1][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_left, eta_right);
  cube[0][1][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_right, eta_left);
  cube[0][1][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_right, eta_right);
  cube[0][1][1][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_left, eta_left);
  cube[1][0][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_left, eta_right);
  cube[1][0][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_right, eta_left);
  cube[1][0][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_right, eta_right);
  cube[1][0][1][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_left, eta_left);
  cube[1][1][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_left, eta_right);
  cube[1][1][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_right, eta_left);
  cube[1][1][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_right, eta_right);
  cube[1][1][1][1] = fluid_cell.temperature;

  if ((T_cut - cube[0][0][0][0]) * (cube[1][1][1][1] - T_cut) < 0.0)
    if ((T_cut - cube[0][0][1][1]) * (cube[1][1][0][0] - T_cut) < 0.0)
      if ((T_cut - cube[0][1][0][1]) * (cube[1][0][1][0] - T_cut) < 0.0)
        if ((T_cut - cube[0][1][1][0]) * (cube[1][0][0][1] - T_cut) < 0.0)
          if ((T_cut - cube[0][0][0][1]) * (cube[1][1][1][0] - T_cut) < 0.0)
            if ((T_cut - cube[0][0][1][0]) * (cube[1][1][0][1] - T_cut) < 0.0)
              if ((T_cut - cube[0][1][0][0]) * (cube[1][0][1][1] - T_cut) < 0.0)
                if ((T_cut - cube[0][1][1][1]) * (cube[1][0][0][0] - T_cut) <
                    0.0)
                  intersect = false;

  return (intersect);
}

/**
 * @brief Finds the full hypersurface in 4D space-time by identifying isothermal
 * surfaces.
 *
 * This function iterates over a 4D grid in space-time (τ, x, y, η) and extracts
 * hypersurface elements where the temperature crosses the critical value
 * (`T_cut`). It employs the Cornelius isosurface finder to locate and store
 * surface elements.
 *
 * @details
 * - Initializes the grid and retrieves limits from `bulk_info`.
 * - Allocates a 4D array (`cube`) to store temperature values at neighboring
 * grid points.
 * - Loops over time (`τ`), space-time rapidity (`η`), and transverse plane (`x,
 * y`).
 * - Calls `check_intersect_4D()` to determine intersections.
 * - If an intersection is detected, `Cornelius` finds the isothermal
 * hypersurface.
 * - Surface elements are extracted, including centroids and normal vectors.
 * - Fluid properties are retrieved and stored as `SurfaceCell` elements.
 * - Cleans up dynamically allocated memory at the end.
 *
 * @note This function is computationally expensive due to its iteration over a
 * 4D space-time grid. Parallelization with OpenMP or Kokkos can improve
 * performance.
 *
 * @see check_intersect_4D(), Cornelius::find_surface_4d(),
 * PrepareASurfaceCell()
 */
void SurfaceFinder::Find_full_hypersurface_4D() {
  auto grid_tau0 = bulk_info.Tau0();
  auto grid_tauf = bulk_info.TauMax();
  auto grid_x0 = bulk_info.XMin();
  auto grid_xf = bulk_info.XMax();
  auto grid_y0 = bulk_info.YMin();
  auto grid_yf = bulk_info.YMax();
  auto grid_eta0 = bulk_info.EtaMin();
  auto grid_etaf = bulk_info.EtaMax();

  // See the matching comment in Find_full_hypersurface_3D(): this must track
  // the simulation's own native grid spacing, not a fixed default.
  Jetscape::real grid_dt = bulk_info.dtau;
  Jetscape::real grid_dx = bulk_info.dx;
  Jetscape::real grid_dy = bulk_info.dy;
  Jetscape::real grid_deta = bulk_info.deta;

  const int dim = 4;
  std::array<double, 4> lattice_spacing{{grid_dt, grid_dx, grid_dy, grid_deta}};

  // Span the search exactly across [Min(), Max()] in each dimension.
  // XMax()/YMax()/EtaMax() = Min() + (n-1)*spacing -- the coordinate of the
  // last native grid point, not a mirror of Min() about 0. The old
  // abs(2*min)/spacing formula assumed a symmetric domain and so overshot
  // Max() by half a search cube at the top edge; the resulting cube's outer
  // corner then queried a point beyond the valid data range,
  // bulk_info.get() returned an all-zero cell there, and Cornelius read
  // that as a spurious freeze-out crossing spanning the entire last eta
  // slice. See PARTICLIZATION_INVESTIGATION.md, "Root cause of the
  // checkerboard pattern".
  const int ntime = static_cast<int>((grid_tauf - grid_tau0) / grid_dt);
  const int nx = static_cast<int>((grid_xf - grid_x0) / grid_dx);
  const int ny = static_cast<int>((grid_yf - grid_y0) / grid_dy);
  const int neta = static_cast<int>((grid_etaf - grid_eta0) / grid_deta);

  int surface_cell_list_sz = ntime * nx * ny * neta;
  std::vector<std::vector<SurfaceCellInfo>> surface_cell_list_local;
  surface_cell_list_local.resize(surface_cell_list_sz);

#pragma omp parallel
  {
    std::array<std::array<std::array<std::array<double, 2>, 2>, 2>, 2>
        cube{};  // zero-initialized 2x2x2x2 cube

    std::unique_ptr<Cornelius> cornelius_ptr(new Cornelius());
    cornelius_ptr->init_cornelius(dim, T_cut, lattice_spacing);

#pragma omp for collapse(4)

    for (int itime = 0; itime < ntime; itime++) {
      for (int l = 0; l < neta; l++) {
        for (int i = 0; i < nx; i++) {
          for (int j = 0; j < ny; j++) {
            // loop over time evolution
            auto tau_local = grid_tau0 + (itime + 0.5) * grid_dt;
            if (tau_start > 0. && tau_local < tau_start) continue;

            auto eta_local = grid_eta0 + (l + 0.5) * grid_deta;
            // loops over the transverse plane

            // loops over the transverse plane
            auto x_local = grid_x0 + (i + 0.5) * grid_dx;

            auto y_local = grid_y0 + (j + 0.5) * grid_dy;
            bool intersect =
                check_intersect_4D(tau_local, x_local, y_local, eta_local,
                                   grid_dt, grid_dx, grid_dy, grid_deta, cube);
            if (intersect) {
              cornelius_ptr->find_surface_4d(cube);
              for (int isurf = 0; isurf < cornelius_ptr->get_number_elements();
                   isurf++) {
                auto tau_center =
                    (cornelius_ptr->get_centroid_element(isurf, 0) + tau_local -
                     grid_dt / 2.);
                auto x_center = (cornelius_ptr->get_centroid_element(isurf, 1) +
                                 x_local - grid_dx / 2.);
                auto y_center = (cornelius_ptr->get_centroid_element(isurf, 2) +
                                 y_local - grid_dy / 2.);
                auto eta_center =
                    (cornelius_ptr->get_centroid_element(isurf, 3) + eta_local -
                     grid_deta / 2.);

                auto da_tau = (cornelius_ptr->get_normal_element(isurf, 0));
                auto da_x = (cornelius_ptr->get_normal_element(isurf, 1));
                auto da_y = (cornelius_ptr->get_normal_element(isurf, 2));
                auto da_eta = (cornelius_ptr->get_normal_element(isurf, 3));

                auto fluid_cell =
                    bulk_info.get(tau_center, x_center, y_center, eta_center);

                // Temporary diagnostic (gated by env var, not an XML flag,
                // so no jetscape_main.xml registration needed) for
                // investigating PARTICLIZATION_INVESTIGATION.md's "ed is
                // out of range" anomaly: dump the 16 raw corner
                // temperatures, how many disconnected surface elements
                // Cornelius found in this same cube, and the resulting
                // re-interpolated fluid cell for any anomalously
                // high-energy-density result. See that doc's "Does the
                // 'ed is out of range' anomaly correlate with multi-sheeted
                // Cornelius topology?" section.
                if (std::getenv("SURFACE_FINDER_ANOMALY_DIAG") != nullptr &&
                    fluid_cell.energy_density > 1.0) {
#pragma omp critical
                  {
                    std::ofstream diag("surface_finder_anomaly_diag.csv",
                                       std::ios::app);
                    diag << std::setprecision(8);
                    diag << tau_local << "," << x_local << "," << y_local
                         << "," << eta_local << ",";
                    diag << cornelius_ptr->get_number_elements() << ",";
                    diag << isurf << ",";
                    diag << fluid_cell.energy_density << ","
                         << fluid_cell.temperature << ",";
                    for (int ii = 0; ii < 2; ii++)
                      for (int jj = 0; jj < 2; jj++)
                        for (int kk = 0; kk < 2; kk++)
                          for (int ll = 0; ll < 2; ll++)
                            diag << cube[ii][jj][kk][ll] << ",";
                    diag << "\n";
                  }
                }

                auto surface_cell = PrepareASurfaceCell(
                    tau_center, x_center, y_center, eta_center, da_tau, da_x,
                    da_y, da_eta, fluid_cell);
                surface_cell_list_local[itime * nx * ny * neta + l * nx * ny +
                                        i * ny + j]
                    .push_back(surface_cell);
              }
            }
          }
        }
      }
    }  // end of omp for loop
  }    // end of omp parallel region

  // reduction of local 2D vector to 1D class member vector
  for (int i = 0; i < surface_cell_list_sz; i++) {
    for (int j = 0; j < surface_cell_list_local[i].size(); j++) {
      surface_cell_list.push_back(surface_cell_list_local[i][j]);
    }
  }
}

/**
 * @brief Prepares a SurfaceCellInfo object containing surface and fluid
 * properties.
 *
 * This function constructs a `SurfaceCellInfo` structure by populating it with
 * spatial coordinates, normal vectors, hydrodynamic properties, and flow
 * velocities from a given `FluidCellInfo` object.
 *
 * @param tau Proper time coordinate of the surface cell.
 * @param x X-coordinate of the surface cell.
 * @param y Y-coordinate of the surface cell.
 * @param eta Space-time rapidity of the surface cell.
 * @param da0 Normal vector component in the τ-direction.
 * @param da1 Normal vector component in the x-direction.
 * @param da2 Normal vector component in the y-direction.
 * @param da3 Normal vector component in the η-direction.
 * @param fluid_cell The hydrodynamic fluid cell containing thermodynamic
 * properties.
 *
 * @return A `SurfaceCellInfo` object populated with spatial, normal vector,
 *         thermodynamic, and flow velocity data.
 *
 *
 * @note The four-velocity transformation ensures compatibility with the
 * space-time rapidity coordinate.
 * @see SurfaceCellInfo, FluidCellInfo
 */
SurfaceCellInfo SurfaceFinder::PrepareASurfaceCell(
    Jetscape::real tau, Jetscape::real x, Jetscape::real y, Jetscape::real eta,
    Jetscape::real da0, Jetscape::real da1, Jetscape::real da2,
    Jetscape::real da3, const FluidCellInfo fluid_cell) {
  SurfaceCellInfo temp_cell;
  temp_cell.tau = tau;
  temp_cell.x = x;
  temp_cell.y = y;
  temp_cell.eta = eta;
  temp_cell.d3sigma_mu[0] = da0;
  temp_cell.d3sigma_mu[1] = da1;
  temp_cell.d3sigma_mu[2] = da2;
  temp_cell.d3sigma_mu[3] = da3;

  temp_cell.energy_density = fluid_cell.energy_density;
  temp_cell.entropy_density = fluid_cell.entropy_density;
  temp_cell.temperature = fluid_cell.temperature;
  temp_cell.pressure = fluid_cell.pressure;
  temp_cell.qgp_fraction = fluid_cell.qgp_fraction;
  temp_cell.mu_B = fluid_cell.mu_B;
  temp_cell.mu_Q = fluid_cell.mu_C;
  temp_cell.mu_S = fluid_cell.mu_S;

  double v2 = (fluid_cell.vx * fluid_cell.vx + fluid_cell.vy * fluid_cell.vy
               + fluid_cell.vz * fluid_cell.vz);
  double u0 = 1. / sqrt(1. - v2);
  double uz = u0 * fluid_cell.vz;
  temp_cell.umu[0] = u0 * cosh(eta) - uz * sinh(eta);
  temp_cell.umu[1] = u0 * fluid_cell.vx;
  temp_cell.umu[2] = u0 * fluid_cell.vy;
  temp_cell.umu[3] = -u0 * sinh(eta) + uz * cosh(eta);

  temp_cell.pi[0] = fluid_cell.pi[0][0];
  temp_cell.pi[1] = fluid_cell.pi[0][1];
  temp_cell.pi[2] = fluid_cell.pi[0][2];
  temp_cell.pi[3] = fluid_cell.pi[0][3];
  temp_cell.pi[4] = fluid_cell.pi[1][1];
  temp_cell.pi[5] = fluid_cell.pi[1][2];
  temp_cell.pi[6] = fluid_cell.pi[1][3];
  temp_cell.pi[7] = fluid_cell.pi[2][2];
  temp_cell.pi[8] = fluid_cell.pi[2][3];
  temp_cell.pi[9] = fluid_cell.pi[3][3];

  temp_cell.bulk_Pi = fluid_cell.bulk_Pi;

  return (temp_cell);
}

/**
 * @brief Writes the surface cell information to a specified file.
 *
 * This function appends the string representation of each `SurfaceCellInfo`
 * object in the provided vector to a file with the given filename. Each
 * surface cell's data is written in a formatted manner for easy readability.
 *
 * @param surface_cells A vector containing `SurfaceCellInfo` objects to be
 * written to the file.
 * @param filename The name of the file where the surface cell information will
 * be appended.
 */
void SurfaceFinder::WriteSurfaceToFile(
    const std::vector<SurfaceCellInfo> &surface_cells, std::string filename) {
  std::ofstream file;
  file.open(filename, std::ios::app);

  for (int i = 0; i < surface_cell_list.size(); i++) {
    file << surface_cell_list[i].sfi_to_string();
  }

  file.close();
}

}  // namespace Jetscape
