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

#include <stdio.h>
#include <sys/stat.h>
#include <unistd.h>
#include <MakeUniqueHelper.h>

#include <string>
#include <utility>
#include <sstream>
#include <vector>
#include <memory>
#include <regex>
#include <fstream>
#include <algorithm>
#include <cmath>

#include "JetScapeLogger.h"
#include "MusicWrapper.h"
#include "surfaceCell.h"
#include "music_logo.h"

namespace {
// Exploratory diagnostic for a direct same-initial-state comparison against
// FnoHydro's WritePeakTemperatureDiagnostics(): one row per native MUSIC tau
// step, with the max energy density/temperature found anywhere on the grid
// at that tau. Must run here (while bulk_info is still populated for the
// current event) rather than from the driver after Exec() returns -- the
// framework clears bulk_info as part of its own per-event cleanup before
// control returns to the caller.
int music_diag_event_counter = 0;

// Prefixed with this process's PID so two standardHydroLiveTest3D runs
// launched concurrently (same cwd, e.g. two centralities in the same
// ensemble sweep) don't silently clobber each other's per-event diagnostic
// CSVs -- every filename below used to be the same across processes
// (mirrors the identical fix in js-contrib FnoHydro.cc).
const std::string music_diag_run_prefix = "pid" + std::to_string(getpid()) + "_";

void WriteMusicPeakTemperatureDiagnostics(const Jetscape::EvolutionHistory &bi) {
  std::string out_path = music_diag_run_prefix +
      "music_peak_temperature_event" + std::to_string(music_diag_event_counter) + ".csv";
  int neta_range = bi.boost_invariant ? 1 : bi.neta;

  // A handful of eta slices (not just mid-rapidity), for
  // areal_energy_density_etaX_GeV_per_fm below -- same fine-grained (every
  // tau step) cross-check as js-contrib FnoHydro's companion column, to pin
  // down whether a FNO-vs-MUSIC total-energy deficit is already present at
  // tau0, develops over the evolution, and/or is worse at large |eta|; the
  // sparse WriteMusicEtaProfileDiagnostic (~12 checkpoints/event) is too
  // coarse to reliably catch the true initial condition. Same eta targets
  // and column-label convention as FnoHydro.cc's companion diagnostic, for
  // direct comparison.
  static const std::vector<std::pair<std::string, double>> eta_targets_def = {
      {"eta0p0", 0.0}, {"eta1p0", 1.0}, {"eta1p5", 1.5}, {"eta1p875", 1.875}};
  std::vector<std::pair<std::string, int>> eta_targets;  // (column label, ieta)
  if (!bi.boost_invariant) {
    for (auto &t : eta_targets_def) {
      int ieta_best = 0;
      double best = std::fabs(bi.EtaCoord(0) - t.second);
      for (int ieta = 1; ieta < bi.neta; ++ieta) {
        double d = std::fabs(bi.EtaCoord(ieta) - t.second);
        if (d < best) { best = d; ieta_best = ieta; }
      }
      eta_targets.emplace_back(t.first, ieta_best);
    }
  }

  std::ofstream f(out_path);
  f << "k,tau_fm,max_energy_density_GeV_fm3,max_temperature_GeV";
  for (auto &et : eta_targets) f << ",areal_energy_density_" << et.first << "_GeV_per_fm";
  for (auto &et : eta_targets) f << ",mean_vz_" << et.first;
  f << "\n";

  for (int k = 0; k < bi.ntau; ++k) {
    double max_ed = 0.0, max_T = 0.0;
    std::vector<double> areal_ed(eta_targets.size(), 0.0);
    std::vector<double> sum_vz(eta_targets.size(), 0.0);
    for (int ix = 0; ix < bi.nx; ++ix) {
      for (int iy = 0; iy < bi.ny; ++iy) {
        for (int ieta = 0; ieta < neta_range; ++ieta) {
          auto cell = bi.GetFluidCell(k, ix, iy, ieta);
          max_ed = std::max(max_ed, (double)cell.energy_density);
          max_T = std::max(max_T, (double)cell.temperature);
        }
        for (size_t i = 0; i < eta_targets.size(); ++i) {
          auto cell_eta = bi.GetFluidCell(k, ix, iy, eta_targets[i].second);
          areal_ed[i] += cell_eta.energy_density;
          sum_vz[i] += cell_eta.vz;
        }
      }
    }
    f << k << "," << bi.TauCoord(k) << "," << max_ed << "," << max_T;
    for (double a : areal_ed) f << "," << (a * bi.dx * bi.dy);
    for (double s : sum_vz) f << "," << (s / (bi.nx * bi.ny));
    f << "\n";
  }
  f.close();
  JSINFO << "Wrote MUSIC peak-temperature diagnostics to " << out_path;
  ++music_diag_event_counter;
}

// Same CSV format/columns as js-contrib FnoHydro's WriteEtaProfileDiagnostics
// (k,tau_fm,eta_index,eta_value,sum_energy_density_GeV_fm3,
// areal_energy_density_GeV_per_fm,max_energy_density_GeV_fm3,mean_vz), so
// the same plotting script (contribs/FnoHydro/example/plot_eta_evolution.py)
// works unchanged against either -- used to compare FNO's bulk evolution
// against real MUSIC's for the particlization investigation. boost_invariant
// (2D+1) runs skip this (eta isn't meaningful there).
//
// sum_energy_density_GeV_fm3 is a raw cell-value sum, NOT multiplied by
// cell area -- not directly comparable to FNO's same-named column unless
// both grids use the same dx*dy. MUSIC's live grid here uses dx=dy=0.3 fm
// (from this run's own "Grid info" log line) vs FNO's dx_fno=0.3125 fm --
// close, but different enough that comparing the raw sums directly inflated
// MUSIC's apparent total by a resolution-driven factor having nothing to do
// with physics (see "Volume-integrated energy density vs eta" in
// PARTICLIZATION_INVESTIGATION.md). areal_energy_density_GeV_per_fm (=
// sum_ed * bi.dx * bi.dy) is the one that's actually comparable across
// different-resolution grids.
int music_eta_diag_event_counter = 0;

void WriteMusicEtaProfileDiagnostic(const Jetscape::EvolutionHistory &bi) {
  if (bi.boost_invariant || bi.neta <= 1) return;

  std::string out_path = music_diag_run_prefix + "music_eta_profile_event"
      + std::to_string(music_eta_diag_event_counter) + ".csv";

  std::vector<int> steps_to_dump;
  int stride = std::max(1, bi.ntau / 12);
  for (int k = 0; k < bi.ntau; k += stride) steps_to_dump.push_back(k);
  if (steps_to_dump.empty() || steps_to_dump.back() != bi.ntau - 1)
    steps_to_dump.push_back(bi.ntau - 1);

  std::ofstream f(out_path);
  f << "k,tau_fm,eta_index,eta_value,sum_energy_density_GeV_fm3,"
    << "areal_energy_density_GeV_per_fm,max_energy_density_GeV_fm3,mean_vz\n";
  for (int k : steps_to_dump) {
    for (int ieta = 0; ieta < bi.neta; ++ieta) {
      double sum_ed = 0.0, max_ed = 0.0, sum_vz = 0.0;
      for (int ix = 0; ix < bi.nx; ++ix) {
        for (int iy = 0; iy < bi.ny; ++iy) {
          auto cell = bi.GetFluidCell(k, ix, iy, ieta);
          sum_ed += cell.energy_density;
          max_ed = std::max(max_ed, (double)cell.energy_density);
          sum_vz += cell.vz;
        }
      }
      double mean_vz = sum_vz / (bi.nx * bi.ny);
      f << k << "," << bi.TauCoord(k) << "," << ieta << "," << bi.EtaCoord(ieta)
        << "," << sum_ed << "," << sum_ed * bi.dx * bi.dy << ","
        << max_ed << "," << mean_vz << "\n";
    }
  }
  f.close();
  JSINFO << "Wrote MUSIC eta-profile diagnostic to " << out_path;
  ++music_eta_diag_event_counter;
}

// Same CSV format/columns as js-contrib FnoHydro's
// WriteMidRapidityVelocityDiagnostics -- energy-density-weighted mean vx,
// mean vy, RMS transverse flow magnitude sqrt(vx^2+vy^2), and RMS
// transverse radius sqrt(<x^2+y^2>) (a proxy for the energy-density
// footprint's physical size in the transverse plane), restricted to the
// mid-rapidity window |eta|<0.5 (same numerical cut used throughout this
// investigation's hadron-level mid-rapidity comparisons) and averaged over
// x,y, every tau step. boost_invariant (2D+1) runs skip this.
int music_vel_diag_event_counter = 0;

void WriteMusicMidRapidityVelocityDiagnostic(const Jetscape::EvolutionHistory &bi) {
  if (bi.boost_invariant || bi.neta <= 1) return;

  std::string out_path = music_diag_run_prefix + "music_mid_rapidity_velocity_event"
      + std::to_string(music_vel_diag_event_counter) + ".csv";

  std::ofstream f(out_path);
  f << "k,tau_fm,mean_vx,mean_vy,rms_vT,rms_r_transverse,mean_energy_density_GeV_fm3\n";
  for (int k = 0; k < bi.ntau; ++k) {
    double sum_w = 0.0, sum_w_vx = 0.0, sum_w_vy = 0.0, sum_w_vT2 = 0.0, sum_w_r2 = 0.0, sum_ed = 0.0;
    int n_cells = 0;
    for (int ieta = 0; ieta < bi.neta; ++ieta) {
      if (std::fabs(bi.EtaCoord(ieta)) > 0.5) continue;
      for (int ix = 0; ix < bi.nx; ++ix) {
        double x = bi.XCoord(ix);
        for (int iy = 0; iy < bi.ny; ++iy) {
          double y = bi.YCoord(iy);
          auto cell = bi.GetFluidCell(k, ix, iy, ieta);
          double w = cell.energy_density;
          sum_w += w;
          sum_w_vx += w * cell.vx;
          sum_w_vy += w * cell.vy;
          sum_w_vT2 += w * (cell.vx * cell.vx + cell.vy * cell.vy);
          sum_w_r2 += w * (x * x + y * y);
          sum_ed += cell.energy_density;
          ++n_cells;
        }
      }
    }
    sum_w += 1e-12;
    double mean_vx = sum_w_vx / sum_w;
    double mean_vy = sum_w_vy / sum_w;
    double rms_vT = std::sqrt(sum_w_vT2 / sum_w);
    double rms_r_transverse = std::sqrt(sum_w_r2 / sum_w);
    double mean_ed = n_cells > 0 ? sum_ed / n_cells : 0.0;
    f << k << "," << bi.TauCoord(k) << "," << mean_vx << "," << mean_vy << ","
      << rms_vT << "," << rms_r_transverse << "," << mean_ed << "\n";
  }
  f.close();
  JSINFO << "Wrote MUSIC mid-rapidity velocity diagnostic to " << out_path;
  ++music_vel_diag_event_counter;
}

// Same CSV format/columns as js-contrib FnoHydro's inline surface
// eta-profile/x-y-profile diagnostic in FnoHydro::EvolveHydro() -- cell
// count, all four raw |d3sigma_mu[i]| components, the proper rest-frame
// volume element dsigma_mu*u^mu, the mean flow 4-velocity umu[3] (eta
// component), and the mean freeze-out tau, per eta bin, plus marginal x/y
// surface-cell counts for the transverse-containment check. Lets the
// hypersurface itself (not just the bulk fields that feed it) be compared
// directly between the two arms -- same SurfaceCellInfo type and same
// JETSCAPE-framework surface-finder output on both sides, binned onto
// MUSIC's own native grid here (vs. FNO's fixed 64x64x32 grid on its side).
void WriteMusicSurfaceDiagnostics(const std::vector<Jetscape::SurfaceCellInfo> &surface,
                                   const Jetscape::EvolutionHistory &bi,
                                   int event_index) {
  if (bi.boost_invariant || bi.neta <= 1) return;

  std::vector<long long> count_per_bin(bi.neta, 0);
  std::vector<double> dsigma_abs_per_bin[4];
  for (int c = 0; c < 4; ++c) dsigma_abs_per_bin[c].assign(bi.neta, 0.0);
  std::vector<double> dsigma_dot_u_per_bin(bi.neta, 0.0);
  std::vector<double> umu3_per_bin(bi.neta, 0.0);
  std::vector<double> tau_per_bin(bi.neta, 0.0);
  std::vector<long long> count_per_xbin(bi.nx, 0);
  std::vector<long long> count_per_ybin(bi.ny, 0);
  int out_of_range = 0;
  for (const auto &cell : surface) {
    int bin = static_cast<int>(std::round((cell.eta - bi.eta_min) / bi.deta));
    int xbin = static_cast<int>(std::round((cell.x - bi.x_min) / bi.dx));
    int ybin = static_cast<int>(std::round((cell.y - bi.y_min) / bi.dy));
    if (xbin >= 0 && xbin < bi.nx) ++count_per_xbin[xbin];
    if (ybin >= 0 && ybin < bi.ny) ++count_per_ybin[ybin];
    if (bin < 0 || bin >= bi.neta) { ++out_of_range; continue; }
    ++count_per_bin[bin];
    double dot_u = 0.0;
    for (int c = 0; c < 4; ++c) {
      dsigma_abs_per_bin[c][bin] += std::fabs(cell.d3sigma_mu[c]);
      dot_u += cell.d3sigma_mu[c] * cell.umu[c];
    }
    dsigma_dot_u_per_bin[bin] += dot_u;
    umu3_per_bin[bin] += cell.umu[3];
    tau_per_bin[bin] += cell.tau;
  }

  std::string out_path = music_diag_run_prefix +
      "music_surface_eta_profile_event" + std::to_string(event_index) + ".csv";
  std::ofstream f(out_path);
  f << "eta_bin,eta_value,n_surface_cells,sum_abs_dsigma0,sum_abs_dsigma1,"
    << "sum_abs_dsigma2,sum_abs_dsigma3,sum_dsigma_dot_u,mean_umu3,mean_tau\n";
  for (int b = 0; b < bi.neta; ++b) {
    double mean_umu3 = count_per_bin[b] > 0 ? umu3_per_bin[b] / count_per_bin[b] : 0.0;
    double mean_tau = count_per_bin[b] > 0 ? tau_per_bin[b] / count_per_bin[b] : 0.0;
    f << b << "," << (bi.eta_min + b * bi.deta) << "," << count_per_bin[b] << ","
      << dsigma_abs_per_bin[0][b] << "," << dsigma_abs_per_bin[1][b] << ","
      << dsigma_abs_per_bin[2][b] << "," << dsigma_abs_per_bin[3][b] << ","
      << dsigma_dot_u_per_bin[b] << "," << mean_umu3 << "," << mean_tau << "\n";
  }
  f.close();
  JSINFO << "Wrote MUSIC surface eta-profile diagnostic (" << out_of_range
         << " surface cells outside the MUSIC eta grid range).";

  std::string out_path_xy = music_diag_run_prefix +
      "music_surface_xy_profile_event" + std::to_string(event_index) + ".csv";
  std::ofstream fxy(out_path_xy);
  fxy << "x_bin,x_value,n_cells_x,y_bin,y_value,n_cells_y\n";
  int n_rows = std::max(bi.nx, bi.ny);
  for (int b = 0; b < n_rows; ++b) {
    double x_val = bi.x_min + b * bi.dx;
    double y_val = bi.y_min + b * bi.dy;
    long long nx_count = (b < bi.nx) ? count_per_xbin[b] : 0;
    long long ny_count = (b < bi.ny) ? count_per_ybin[b] : 0;
    fxy << b << "," << x_val << "," << nx_count << "," << b << "," << y_val
        << "," << ny_count << "\n";
  }
  fxy.close();
  JSINFO << "Wrote MUSIC surface x/y transverse-containment diagnostic.";
}
}  // namespace

using namespace Jetscape;

// Register the module with the base class
RegisterJetScapeModule<MpiMusic> MpiMusic::reg("MUSIC");

MpiMusic::MpiMusic() {
  hydro_status = NOT_START;
  freezeout_temperature = 0.0;
  doCooperFrye = 0;
  flag_output_evo_to_file = 0;
  flag_output_evo_to_memory = 0;
  flag_surface_in_memory = 0;
  has_source_terms = false;
  SetId("MUSIC");
  hydro_source_terms_ptr =
      std::shared_ptr<HydroSourceJETSCAPE>(new HydroSourceJETSCAPE());
  hydro_source_terms_ptr->set_source_tau_max(1000.0);
}

MpiMusic::~MpiMusic() {}

void MpiMusic::InitializeHydro(Parameter parameter_list) {
  int suppress_logo = GetXMLElementInt({"Hydro", "MUSIC", "suppress_logo"}, false);
  if (!suppress_logo) MUSIC_LOGO::display_logo(0);
  JSINFO << "Initialize MUSIC ...";
  VERBOSE(8);

  string input_file = GetXMLElementText({"Hydro", "MUSIC", "MUSIC_input_file"});
  doCooperFrye =
      GetXMLElementInt({"Hydro", "MUSIC", "Perform_CooperFrye_Freezeout"});
  use_framework_surface_finder_ = GetXMLElementInt(
      {"Hydro", "MUSIC", "use_framework_surface_finder"}, false);
  framework_surface_finder_tau_start_ = -1.;

  music_hydro_ptr = std::unique_ptr<MUSIC>(new MUSIC(input_file));

  // overwrite input options
  int echoLevel = GetXMLElementInt({"vlevel"});
  music_hydro_ptr->set_parameter("JSechoLevel", echoLevel);

  flag_output_evo_to_file =
      (GetXMLElementInt({"Hydro", "MUSIC", "output_evolution_to_file"}));
  if (flag_output_evo_to_file == 1) {
    music_hydro_ptr->set_parameter("output_evolution_data", 2);
  } else {
    music_hydro_ptr->set_parameter("output_evolution_data", 0);
  }

  flag_preEq_output_evo_to_memory =
      (GetXMLElementInt({"Preequilibrium", "evolutionInMemory"}));
  flag_output_evo_to_memory =
      (GetXMLElementInt({"Hydro", "MUSIC", "output_evolution_to_memory"}));
  if (flag_output_evo_to_memory == 1) {
    music_hydro_ptr->set_parameter("store_hydro_info_in_memory", 1);
  } else {
    music_hydro_ptr->set_parameter("store_hydro_info_in_memory", 0);
  }
  music_hydro_ptr->set_parameter(
      "output_evolution_every_N_timesteps",
      GetXMLElementInt(
          {"Hydro", "MUSIC", "output_evolution_every_N_timesteps"}));

  flag_surface_in_memory =
      GetXMLElementInt({"Hydro", "MUSIC", "surface_in_memory"});
  if (flag_surface_in_memory == 1) {
    music_hydro_ptr->set_parameter("surface_in_memory", 1);
  } else {
    music_hydro_ptr->set_parameter("surface_in_memory", 0);
  }

  flag_ensure_MusicWrapper_output = (bool) GetXMLElementInt(
          {"RootBulkWriter", "ensure_MusicWrapper_output"});

  // Fast hydro-only ROOT dump (FastRootBulkWriter): keep MUSIC's native
  // in-memory evolution store and skip the framework AoS copy. Requires
  // output_evolution_to_memory = 1.
  dump_hydro_only_ = (bool) GetXMLElementInt(
      {"Hydro", "MUSIC", "dump_hydro_only"}, false);
  if (dump_hydro_only_ && flag_output_evo_to_memory != 1) {
    JSWARN << "MUSIC: dump_hydro_only=1 requires output_evolution_to_memory=1; "
              "the native evolution store will otherwise be empty.";
  }

  // Skip exporting MUSIC's freeze-out surface (hand-off + surface*.dat). MUSIC
  // still finds the surface internally (it is the hydro stop condition); this
  // only drops the unused export in a hydro-only dump. See <skip_surface>.
  skip_surface_ = (bool) GetXMLElementInt(
      {"Hydro", "MUSIC", "skip_surface"}, false);

  int EOS = GetXMLElementInt({"Hydro", "MUSIC", "EOS"});
  music_hydro_ptr->set_parameter("EOS", EOS);
  // Try to reset the EOS in the music input file
  // This is needed for iSS, which reads this parameter from the music input
  // file
  try {
    update_music_input_parameter(input_file, "EOS_to_use", EOS);
  } catch (const std::exception &e) {
    JSWARN << "Error updating EOS_to_use in MUSIC input file: " << e.what();
  }

  int beastMode = (GetXMLElementInt({"Hydro", "MUSIC", "beastMode"}));
  music_hydro_ptr->set_parameter("beastMode", beastMode);

  double tau_hydro =
      (GetXMLElementDouble({"Hydro", "MUSIC", "Initial_time_tau_0"}));
  music_hydro_ptr->set_parameter("Initial_time_tau_0", tau_hydro);

  double eta_over_s =
      (GetXMLElementDouble({"Hydro", "MUSIC", "shear_viscosity_eta_over_s"}));
  if (eta_over_s > 1e-6) {
    music_hydro_ptr->set_parameter("Viscosity_Flag_Yes_1_No_0", 1);
    music_hydro_ptr->set_parameter("Include_Shear_Visc_Yes_1_No_0", 1);
    music_hydro_ptr->set_parameter("Shear_to_S_ratio", eta_over_s);
  } else if (eta_over_s >= 0.) {
    music_hydro_ptr->set_parameter("Viscosity_Flag_Yes_1_No_0", 0);
    music_hydro_ptr->set_parameter("Include_Shear_Visc_Yes_1_No_0", 0);
  } else {
    JSWARN << "The input shear viscosity is negative! eta/s = " << eta_over_s;
    exit(1);
  }

  initialProfile_ = (GetXMLElementInt({"Hydro", "MUSIC", "InitialProfile"}));
  music_hydro_ptr->set_parameter("Initial_profile", initialProfile_);
  double string_source_sigma_x =
      (GetXMLElementDouble({"Hydro", "MUSIC", "string_source_sigma_x"}));
  music_hydro_ptr->set_parameter("string_source_sigma_x",
                                 string_source_sigma_x);
  double string_source_sigma_eta =
      (GetXMLElementDouble({"Hydro", "MUSIC", "string_source_sigma_eta"}));
  music_hydro_ptr->set_parameter("string_source_sigma_eta",
                                 string_source_sigma_eta);
  double stringPreEqFlowFactor =
      (GetXMLElementDouble({"Hydro", "MUSIC", "stringPreEqFlowFactor"}));
  music_hydro_ptr->set_parameter("stringPreEqFlowFactor",
                                 stringPreEqFlowFactor);

  int flag_shear_Tdep =
      (GetXMLElementInt({"Hydro", "MUSIC", "T_dependent_Shear_to_S_ratio"}));
  if (flag_shear_Tdep > 0) {
    music_hydro_ptr->set_parameter("Viscosity_Flag_Yes_1_No_0", 1);
    music_hydro_ptr->set_parameter("T_dependent_Shear_to_S_ratio",
                                   flag_shear_Tdep);
    if (flag_shear_Tdep == 3) {
      double shear_kinkT = (GetXMLElementDouble(
          {"Hydro", "MUSIC", "shear_viscosity_3_T_kink_in_GeV"}));
      music_hydro_ptr->set_parameter("shear_viscosity_3_T_kink_in_GeV",
                                     shear_kinkT);
      double shear_lowTslope = (GetXMLElementDouble(
          {"Hydro", "MUSIC", "shear_viscosity_3_low_T_slope_in_GeV"}));
      music_hydro_ptr->set_parameter("shear_viscosity_3_low_T_slope_in_GeV",
                                     shear_lowTslope);
      double shear_highTslope = (GetXMLElementDouble(
          {"Hydro", "MUSIC", "shear_viscosity_3_high_T_slope_in_GeV"}));
      music_hydro_ptr->set_parameter("shear_viscosity_3_high_T_slope_in_GeV",
                                     shear_highTslope);
      double shear_kink = (GetXMLElementDouble(
          {"Hydro", "MUSIC", "shear_viscosity_3_at_kink"}));
      music_hydro_ptr->set_parameter("shear_viscosity_3_at_kink", shear_kink);
    } else if (flag_shear_Tdep == 2) {
      double shear_min =
          GetXMLElementDouble({"Hydro", "MUSIC", "shear_viscosity_2_min"});
      music_hydro_ptr->set_parameter("shear_viscosity_2_min", shear_min);
      double shear_slope =
          GetXMLElementDouble({"Hydro", "MUSIC", "shear_viscosity_2_slope"});
      music_hydro_ptr->set_parameter("shear_viscosity_2_slope", shear_slope);
      double shear_curv =
          GetXMLElementDouble({"Hydro", "MUSIC", "shear_viscosity_2_curv"});
      music_hydro_ptr->set_parameter("shear_viscosity_2_curv", shear_curv);
    }
  }
  int muB_dependent_Shear_to_S_ratio =
      GetXMLElementInt({"Hydro", "MUSIC", "muB_dependent_Shear_to_S_ratio"});
  if (muB_dependent_Shear_to_S_ratio > 0) {
    music_hydro_ptr->set_parameter("muB_dependent_Shear_to_S_ratio",
                                   muB_dependent_Shear_to_S_ratio);
    if (muB_dependent_Shear_to_S_ratio == 10) {
      double shear_muBDep_alpha =
          GetXMLElementDouble({"Hydro", "MUSIC", "shear_10_muBDep_alpha"});
      music_hydro_ptr->set_parameter("shear_10_muBDep_alpha",
                                     shear_muBDep_alpha);
      double shear_muBDep_slope =
          GetXMLElementDouble({"Hydro", "MUSIC", "shear_10_muBDep_slope"});
      music_hydro_ptr->set_parameter("shear_10_muBDep_slope",
                                     shear_muBDep_slope);
      double shear_muBDep_scale =
          GetXMLElementDouble({"Hydro", "MUSIC", "shear_10_muBDep_scale"});
      music_hydro_ptr->set_parameter("shear_10_muBDep_scale",
                                     shear_muBDep_scale);
    } else if (muB_dependent_Shear_to_S_ratio == 7) {
      double shear_muBf0p4 =
          GetXMLElementDouble({"Hydro", "MUSIC", "shear_7_muBf0p4"});
      if (shear_muBf0p4 < 0) {
        // set to 1
        shear_muBf0p4 = 1.0;
      }
      music_hydro_ptr->set_parameter("shear_7_muBf0p4", shear_muBf0p4);
      double shear_muBf0p2 =
          GetXMLElementDouble({"Hydro", "MUSIC", "shear_7_muBf0p2"});
      if (shear_muBf0p2 < 0) {
        // set to (shear_muBf0p4 + 1) / 2
        shear_muBf0p2 = (shear_muBf0p4 + 1) / 2.;
      }
      music_hydro_ptr->set_parameter("shear_7_muBf0p2", shear_muBf0p2);
    }
  }

  int flag_bulkvis = GetXMLElementInt(
      {"Hydro", "MUSIC", "temperature_dependent_bulk_viscosity"});
  if (flag_bulkvis != 0) {
    music_hydro_ptr->set_parameter("Include_Bulk_Visc_Yes_1_No_0", 1);
    // Try to reset the flag Include_Bulk_Visc_Yes_1_No_0 in the music input
    // file This is needed for iSS, which reads this parameter from the music
    // input file
    try {
      update_music_input_parameter(input_file, "Include_Bulk_Visc_Yes_1_No_0",
                                   flag_bulkvis);
    } catch (const std::exception &e) {
      JSWARN
          << "Error updating Include_Bulk_Visc_Yes_1_No_0 in MUSIC input file: "
          << e.what();
    }
    music_hydro_ptr->set_parameter("T_dependent_Bulk_to_S_ratio", flag_bulkvis);
    if (flag_bulkvis == 3) {
      double bulk_max =
          GetXMLElementDouble({"Hydro", "MUSIC", "bulk_viscosity_3_max"});
      music_hydro_ptr->set_parameter("bulk_viscosity_3_max", bulk_max);
      double bulk_peakT = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_3_T_peak_in_GeV"});
      music_hydro_ptr->set_parameter("bulk_viscosity_3_T_peak_in_GeV",
                                     bulk_peakT);
      double bulk_width = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_3_width_in_GeV"});
      music_hydro_ptr->set_parameter("bulk_viscosity_3_width_in_GeV",
                                     bulk_width);
      double bulk_asy = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_3_lambda_asymm"});
      music_hydro_ptr->set_parameter("bulk_viscosity_3_lambda_asymm", bulk_asy);
    } else if (flag_bulkvis == 2) {
      double bulk_norm = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_2_normalisation"});
      music_hydro_ptr->set_parameter("bulk_viscosity_2_normalisation",
                                     bulk_norm);
      double bulk_width = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_2_width_in_GeV"});
      music_hydro_ptr->set_parameter("bulk_viscosity_2_width_in_GeV",
                                     bulk_width);
      double bulk_T = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_2_peak_in_GeV"});
      music_hydro_ptr->set_parameter("bulk_viscosity_2_peak_in_GeV", bulk_T);
    } else if (flag_bulkvis == 10) {
      double bulk_viscosity_10_max =
          GetXMLElementDouble({"Hydro", "MUSIC", "bulk_viscosity_10_max"});
      music_hydro_ptr->set_parameter("bulk_viscosity_10_max",
                                     bulk_viscosity_10_max);
      double bulk_viscosity_10_max_muB0p4 = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_10_max_muB0p4"});
      if (bulk_viscosity_10_max_muB0p4 < 0) {
        // set to bulk_viscosity_10_max
        bulk_viscosity_10_max_muB0p4 = bulk_viscosity_10_max;
      }
      music_hydro_ptr->set_parameter("bulk_viscosity_10_max_muB0p4",
                                     bulk_viscosity_10_max_muB0p4);
      double bulk_viscosity_10_max_muB0p2 = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_10_max_muB0p2"});
      if (bulk_viscosity_10_max_muB0p2 < 0) {
        // set to (bulk_viscosity_10_max + bulk_viscosity_10_max_muB0p4)/2
        bulk_viscosity_10_max_muB0p2 =
            (bulk_viscosity_10_max + bulk_viscosity_10_max_muB0p4) / 2.;
      }
      music_hydro_ptr->set_parameter("bulk_viscosity_10_max_muB0p2",
                                     bulk_viscosity_10_max_muB0p2);
      double bulk_viscosity_10_width_high = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_10_width_high"});
      music_hydro_ptr->set_parameter("bulk_viscosity_10_width_high",
                                     bulk_viscosity_10_width_high);
      double bulk_viscosity_10_width_low = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_10_width_low"});
      music_hydro_ptr->set_parameter("bulk_viscosity_10_width_low",
                                     bulk_viscosity_10_width_low);
      double bulk_viscosity_10_T_peak =
          GetXMLElementDouble({"Hydro", "MUSIC", "bulk_viscosity_10_T_peak"});
      music_hydro_ptr->set_parameter("bulk_viscosity_10_T_peak",
                                     bulk_viscosity_10_T_peak);
      double bulk_viscosity_10_T_peak_muBcurv = GetXMLElementDouble(
          {"Hydro", "MUSIC", "bulk_viscosity_10_T_peak_muBcurv"});
      music_hydro_ptr->set_parameter("bulk_viscosity_10_T_peak_muBcurv",
                                     bulk_viscosity_10_T_peak_muBcurv);
    }
  }

  int flag_secondorderTerms =
      GetXMLElementInt({"Hydro", "MUSIC", "Include_second_order_terms"});
  if (flag_secondorderTerms == 1) {
    music_hydro_ptr->set_parameter("Include_second_order_terms", 1);
  }
  int flag_include_Rhob = GetXMLElementInt({"Hydro", "MUSIC", "Include_Rhob"});
  music_hydro_ptr->set_parameter("Include_Rhob", flag_include_Rhob);
  int flag_include_QS = GetXMLElementInt({"Hydro", "MUSIC", "Include_QS"});
  music_hydro_ptr->set_parameter("Include_QS", flag_include_QS);

  int use_eps_for_freeze_out =
      GetXMLElementInt({"Hydro", "MUSIC", "use_eps_for_freeze_out"});
  music_hydro_ptr->set_parameter("use_eps_for_freeze_out",
                                 use_eps_for_freeze_out);
  if (use_eps_for_freeze_out == 0) {
    freezeout_temperature =
        GetXMLElementDouble({"Hydro", "MUSIC", "freezeout_temperature"});
    if (freezeout_temperature > 0.05) {
      music_hydro_ptr->set_parameter("T_freeze", freezeout_temperature);
    } else {
      JSWARN << "The input freeze-out temperature is too low! T_frez = "
             << freezeout_temperature << " GeV!";
      exit(1);
    }
  } else {
    double eps_switch = GetXMLElementDouble({"Hydro", "MUSIC", "eps_switch"});
    music_hydro_ptr->set_parameter("eps_switch", eps_switch);
  }
  int freezeout_lowtemp_flag =
      GetXMLElementInt({"Hydro", "MUSIC", "Do_FreezeOut_lowtemp"});
  music_hydro_ptr->set_parameter("Do_FreezeOut_lowtemp",
                                 freezeout_lowtemp_flag);
  int average_surface_over_this_many_time_steps = GetXMLElementInt(
      {"Hydro", "MUSIC", "average_surface_over_this_many_time_steps"});
  music_hydro_ptr->set_parameter("average_surface_over_this_many_time_steps",
                                 average_surface_over_this_many_time_steps);

  music_hydro_ptr->check_parameters();
}

int MpiMusic::InitializeHydroEnergyProfile() {
  VERBOSE(8);
  JSINFO << "Initialize density profiles in MUSIC ...";
  int status = 0;
  std::vector<double> entropy_density = ini->GetEntropyDensityDistribution();
  double dx = ini->GetXStep();
  double dy = ini->GetYStep();
  double dz = ini->GetZStep();
  double z_max = ini->GetZMax();
  int nx = ini->GetXSize();
  int ny = ini->GetYSize();
  int nz = ini->GetZSize();

  // need further improvement to accept multiple source term objects
  // this is a temporary solution
  music_hydro_ptr->add_hydro_source_terms_from_jet(hydro_source_terms_ptr);

  if (pre_eq_ptr == nullptr) {
    JSINFO << "Setting up the hydro without pre-equilibrium module ...";
    music_hydro_ptr->initialize_hydro_xscape(nx, ny, nz, dx, dy, dz);
    hydro_source_terms_ptr->set_hydro_dtau(
        music_hydro_ptr->get_hydro_dtau_grid());
  } else if (initialProfile_ == 13 || initialProfile_ == 131) {
    auto QCDStringList = ini->GetQCDStringList();
    if (QCDStringList.size() == 0) {
      status = -1;
    } else {
      music_hydro_ptr->generate_hydro_source_terms(ini->GetQCDStringList());
      music_hydro_ptr->initialize_hydro_xscape(nx, ny, nz, dx, dy, dz);
      if (use_framework_surface_finder_) {
        framework_surface_finder_tau_start_ =
            music_hydro_ptr->get_freezeout_tau_start();
        JSINFO << "Framework surface finder: skipping tau < "
               << framework_surface_finder_tau_start_
               << " fm/c (warm-up exclusion, mirrors MUSIC's own "
                  "iFreezeStart).";
      }
    }
  } else {
    music_hydro_ptr->generate_hydro_source_terms();
    double tau0 = pre_eq_ptr->GetPreequilibriumEndTime();
    JSINFO << "Hydro initial time  tau0 = " << tau0 << " fm";
    music_hydro_ptr->initialize_hydro_from_jetscape_preequilibrium_vectors(
        tau0, dx, dz, z_max, nz, pre_eq_ptr->e_, pre_eq_ptr->P_,
        pre_eq_ptr->utau_, pre_eq_ptr->ux_, pre_eq_ptr->uy_, pre_eq_ptr->ueta_,
        pre_eq_ptr->pi00_, pre_eq_ptr->pi01_, pre_eq_ptr->pi02_,
        pre_eq_ptr->pi03_, pre_eq_ptr->pi11_, pre_eq_ptr->pi12_,
        pre_eq_ptr->pi13_, pre_eq_ptr->pi22_, pre_eq_ptr->pi23_,
        pre_eq_ptr->pi33_, pre_eq_ptr->bulk_Pi_);
  }

  if (pre_eq_ptr == nullptr &&
      (initialProfile_ != 13 && initialProfile_ != 131 &&
       initialProfile_ != 43)) {
    JSWARN << "Missing the pre-equilibrium module ...";
    exit(1);
  }
  if (pre_eq_ptr == nullptr && flag_preEq_output_evo_to_memory == 1 &&
      initialProfile_ != 43) {
    JSWARN << "The pre-equilibrium module is not initialized! If you want to "
           << "run hydro with InitialProfile = 13 or 131 (3D-Glauber), please "
           << "set Preequilibrium/evolutionInMemory = 0 in the XML file.";
    exit(1);
  }

  JSINFO << "Initial density profile dx = " << dx << " fm";
  JSINFO << "Number of source terms: "
         << hydro_source_terms_ptr->get_number_of_sources();
  JSINFO << "Total E sources = "
         << hydro_source_terms_ptr->get_total_E_of_sources() << " GeV.";
  JSINFO << "Total net baryon number of sources = "
         << hydro_source_terms_ptr->get_net_baryon_number_of_sources()
         << ", total net electric charge = "
         << hydro_source_terms_ptr->get_net_electric_charge_of_sources()
         << ", total net strangeness = "
         << hydro_source_terms_ptr->get_net_strangeness_of_sources() << ".";
  if (status == 0)
    hydro_status = INITIALIZED;
  return (status);
}

void MpiMusic::EvolveHydroUpto(const double tauEnd) {
  if (hydro_status == NOT_START) {
    int ini_status = InitializeHydroEnergyProfile();
    if (ini_status != 0) {
      hydro_status = FINISHED;
      return;
    }
    music_hydro_ptr->prepare_run_hydro_one_time_step();
    hydro_source_terms_ptr->set_source_tau_max(GetSourceTermTauMax());
    // see EvolveHydro(): MUSIC never clears this flag itself
    music_hydro_ptr->setReRunHydro(false);
    hit_grid_boundary_ = false;
  }

  if (hydro_status != FINISHED) {
    int status = music_hydro_ptr->run_hydro_upto(tauEnd);
    if (status != 0) {
      hydro_status = FINISHED;
      WarnIfGridBoundaryHit();
    }
  }
  // PassHydroSurfaceToFramework();
}

void MpiMusic::CalculateTime() {
  VERBOSE(2) << "MpiMusic::CalculateTime() main Clock = "
             << GetMainClock()->GetCurrentTime() << " fm/c ...";
  EvolveHydroUpto(GetMainClock()->GetCurrentTime());
}

void MpiMusic::ExecTime() {
  VERBOSE(2) << "MpiMusic::ExecTime() main Clock = "
             << GetMainClock()->GetCurrentTime() << " fm/c ...";
  VERBOSE(2) << "Energy sources ="
             << hydro_source_terms_ptr->get_total_E_of_sources();

  // Pass the FO surface for the current time step to framework
  if (hydro_status == INITIALIZED) {
    VERBOSE(2) << "Passing hydro surface cells to JETSCAPE ... ";
    PassHydroSurfaceToFramework();
  }
}

void MpiMusic::EvolveHydro() {
  if (hydro_status == NOT_START) {
    int ini_status = InitializeHydroEnergyProfile();
    if (ini_status != 0) {
        hydro_status = FINISHED;
        if (flag_surface_in_memory == 1) {
            clearSurfaceCellVector();
        }
        if (flag_output_evo_to_memory == 1 && !flag_ensure_MusicWrapper_output) {
            clear_up_evolution_data();
        }
        return;
    }
  }

  if (dump_hydro_only_) {
    // Drop any native evolution left over from a previous event so cells from
    // multiple events cannot accumulate in MUSIC's in-memory store. The
    // FastRootBulkWriter also clears it after consuming each event.
    music_hydro_ptr->clear_hydro_info_from_memory();
  }

  has_source_terms = false;
  if (hydro_source_terms_ptr->get_number_of_sources() > 0) {
    has_source_terms = true;
  }

  if (flag_preEq_output_evo_to_memory == 1 && pre_eq_ptr != nullptr &&
      initialProfile_ == 42) {
    double tau0 = pre_eq_ptr->GetPreequilibriumEndTime();
    JSINFO << "Hydro initial time set by pre-equilibrium module tau0 = " << tau0
           << " fm/c";
    if (flag_output_evo_to_memory == 1) {
      // need to ensure preEq and hydro use the same dtau so that
      // the combined evolution history file is properly set
      double dtau = pre_eq_ptr->GetPreequilibriumEvodtau();
      JSINFO << "Reset MUSIC dtau by PreEq module: dtau = " << dtau << " fm/c";
      music_hydro_ptr->set_parameter("dtau", dtau);
      if (!has_source_terms) {
        // only the preEq evo with the first hydro without source term
        // will be stored in memory for jet energy loss calculations
        clear_up_evolution_data();
        PassPreEqEvolutionHistoryToFramework();
      }
    }
  }

  hydro_status = INITIALIZED;

  if (hydro_status == INITIALIZED) {
    JSINFO << "running MUSIC ...";
    // MUSIC stops when its freeze-out surface reaches the transverse grid
    // edge and sets reRunHydro, expecting its driver to re-run on a larger
    // grid (MUSIC's own main.cpp does). X-SCAPE does not re-run, and MUSIC
    // clears the flag only in its constructor, so without this reset every
    // later event of this instance would stop at its first freeze-out check.
    music_hydro_ptr->setReRunHydro(false);
    hit_grid_boundary_ = false;
    music_hydro_ptr->run_hydro();
    hydro_status = FINISHED;
    WarnIfGridBoundaryHit();
  }

  if (dump_hydro_only_) {
    // Fast path: keep MUSIC's native in-memory store for the FastRootBulkWriter.
    // Publish the grid metadata (cheap scalars) but do NOT build bulk_info.data
    // (the per-cell framework AoS copy). Overrides ensure_MusicWrapper_output.
    SetHydroGridInfo();
    JSINFO << "MUSIC dump_hydro_only: retaining native store ("
           << music_hydro_ptr->get_number_of_fluid_cells()
           << " cells), skipping framework copy.";
  } else if (flag_output_evo_to_memory == 1 && !has_source_terms) {
    if (!has_source_terms) {
      // only the first hydro without source term will be stored
      // in memory for jet energy loss calculations
      if (flag_preEq_output_evo_to_memory == 0) {
        clear_up_evolution_data();
      }
      PassHydroEvolutionHistoryToFramework();
      JSINFO << "Number of fluid cells received by JETSCAPE: "
             << bulk_info.data.size();
      WriteMusicPeakTemperatureDiagnostics(bulk_info);
      WriteMusicEtaProfileDiagnostic(bulk_info);
      WriteMusicMidRapidityVelocityDiagnostic(bulk_info);
    }
  } else if (flag_ensure_MusicWrapper_output) {
      PassHydroEvolutionHistoryToFramework();
      JSINFO << "number of fluid cells received by the JETSCAPE: "
               << bulk_info.data.size();
  }

  if (flag_output_evo_to_file == 1) {
    // add hydro_id to the hydro evolution filename
    std::ostringstream system_command;
    system_command << "mv evolution_all_xyeta.dat "
                   << "evolution_all_xyeta_" << GetId() << ".dat";
    system(system_command.str().c_str());
  }

  if (skip_surface_) {
    // Hydro-only dump: MUSIC still finds the freeze-out surface internally
    // (it is the hydro stop condition), but nothing downstream consumes the
    // exported surface, so skip the hand-off / file collection entirely.
    JSINFO << "MUSIC skip_surface: not exporting freeze-out surface "
              "(found internally for hydro termination only).";
    if (flag_surface_in_memory == 1) {
      clearSurfaceCellVector();
    }
  } else if (flag_surface_in_memory == 1) {
    clearSurfaceCellVector();
    if (use_framework_surface_finder_) {
      // Same generic surface finder FnoHydro uses (SurfaceFinder on
      // bulk_info, already populated above by
      // PassHydroEvolutionHistoryToFramework()), instead of MUSIC's own
      // native Cornelius-based surface construction -- lets the two be
      // compared directly on identical MUSIC bulk data. See
      // PARTICLIZATION_INVESTIGATION.md's "MUSIC with the framework
      // surface finder" section.
      FindAConstantTemperatureSurface(freezeout_temperature,
                                      surfaceCellVector_,
                                      framework_surface_finder_tau_start_);
    } else {
      PassHydroSurfaceToFramework();
    }
  } else {
    collect_freeze_out_surface();
  }

  if (!skip_surface_ && flag_output_evo_to_memory == 1) {
    WriteMusicSurfaceDiagnostics(surfaceCellVector_, bulk_info,
                                  music_diag_event_counter - 1);
  }

  if (hydro_status == FINISHED && doCooperFrye == 1) {
    music_hydro_ptr->run_Cooper_Frye();
  }
}

void MpiMusic::WarnIfGridBoundaryHit() {
  hit_grid_boundary_ = music_hydro_ptr->getReRunHydro();
  if (hit_grid_boundary_) {
    JSWARN << "MUSIC " << GetId() << ": the freeze-out surface reached the "
           << "transverse grid boundary, so MUSIC stopped this event's "
           << "evolution there (it expects a re-run on a larger grid, which "
           << "X-SCAPE does not do). The stored evolution is truncated; "
           << "enlarge <IS><grid_max_x>/<grid_max_y>.";
  }
}

void MpiMusic::Clear() {
  if (preserve_bulk_info_) {
    // Keep bulk_info.data alive so Python can inspect it after Exec().
    // Only discard the freeze-out surface (re-computed each event).
    clearSurfaceCellVector();
    return;
  }
  FluidDynamics::Clear();
}

void MpiMusic::collect_freeze_out_surface() {
  system("rm surface.dat 2> /dev/null");

  std::ostringstream surface_filename;
  surface_filename << "surface_" << GetId() << ".dat";

  std::ostringstream system_command;
  system_command << "rm " << surface_filename.str() << " 2> /dev/null";
  system(system_command.str().c_str());
  system_command.str("");
  system_command.clear();
  system_command << "cat surface_eps* >> " << surface_filename.str();
  system(system_command.str().c_str());
  system_command.str("");
  system_command.clear();

  system_command << "ln -s " << surface_filename.str() << " surface.dat";
  system(system_command.str().c_str());
  system_command.str("");
  system_command.clear();
  system("rm surface_eps* 2> /dev/null");
}

void MpiMusic::SetPreEqGridInfo() {
  bulk_info.tau_min = pre_eq_ptr->GetPreequilibriumStartTime();
  bulk_info.dtau = pre_eq_ptr->GetPreequilibriumEvodtau();
  JSINFO << "Pre-equilibrium evolution: tau_0 = " << bulk_info.tau_min
         << " fm/c, dtau = " << bulk_info.dtau << " fm/c.";
}

void MpiMusic::SetHydroGridInfo() {
  bulk_info.neta = music_hydro_ptr->get_neta();
  bulk_info.nx = music_hydro_ptr->get_nx();
  bulk_info.ny = music_hydro_ptr->get_nx();
  bulk_info.x_min = -music_hydro_ptr->get_hydro_x_max();
  bulk_info.dx = music_hydro_ptr->get_hydro_dx();
  bulk_info.y_min = -music_hydro_ptr->get_hydro_x_max();
  bulk_info.dy = music_hydro_ptr->get_hydro_dx();
  bulk_info.eta_min = -music_hydro_ptr->get_hydro_eta_max();
  bulk_info.deta = music_hydro_ptr->get_hydro_deta();

  bulk_info.boost_invariant = music_hydro_ptr->is_boost_invariant();

  // tau_min/dtau always come from the hydro's own solved grid, regardless
  // of whether a preEq stage's frame count also needs folding into ntau --
  // leaving them unset here (as the old code did for the
  // flag_preEq_output_evo_to_memory==1 branch) left bulk_info.tau_min/dtau
  // at EvolutionHistory's default-constructed 0, making TauMax() == 0 and
  // CheckInRange() reject every real query tau, silently returning a
  // zero-valued FluidCellInfo for any GetHydroInfo() call in that mode.
  bulk_info.tau_min = music_hydro_ptr->get_hydro_tau0();
  bulk_info.dtau = music_hydro_ptr->get_hydro_dtau();
  if (flag_preEq_output_evo_to_memory == 0) {
    bulk_info.ntau = music_hydro_ptr->get_ntau();
  } else {
    bulk_info.ntau = music_hydro_ptr->get_ntau() + pre_eq_ptr->get_ntau();
  }
}

void MpiMusic::PassHydroSurfaceToFramework() {
  JSINFO << "Passing hydro surface cells to JETSCAPE ... ";
  auto number_of_cells = music_hydro_ptr->get_number_of_surface_cells();
  JSINFO << "Total number of MUSIC surface cells: " << number_of_cells;
  SurfaceCell surfaceCell_i;
  for (long i = 0; i < number_of_cells; i++) {
    SurfaceCellInfo surface_cell_info;
    music_hydro_ptr->get_surface_cell_with_index(i, surfaceCell_i);
    surface_cell_info.tau = surfaceCell_i.xmu[0];
    surface_cell_info.x = surfaceCell_i.xmu[1];
    surface_cell_info.y = surfaceCell_i.xmu[2];
    surface_cell_info.eta = surfaceCell_i.xmu[3];
    double u[4];
    for (int j = 0; j < 4; j++) {
      surface_cell_info.d3sigma_mu[j] = surfaceCell_i.d3sigma_mu[j];
      surface_cell_info.umu[j] = surfaceCell_i.umu[j];
    }
    surface_cell_info.energy_density = surfaceCell_i.energy_density;
    surface_cell_info.temperature = surfaceCell_i.temperature;
    surface_cell_info.pressure = surfaceCell_i.pressure;
    surface_cell_info.baryon_density = surfaceCell_i.rho_b;
    surface_cell_info.electric_charge_density = surfaceCell_i.rho_q;
    surface_cell_info.strangeness_density = surfaceCell_i.rho_s;
    surface_cell_info.mu_B = surfaceCell_i.mu_B;
    surface_cell_info.mu_Q = surfaceCell_i.mu_Q;
    surface_cell_info.mu_S = surfaceCell_i.mu_S;
    for (int j = 0; j < 10; j++) {
      surface_cell_info.pi[j] = surfaceCell_i.shear_pi[j];
    }
    surface_cell_info.bulk_Pi = surfaceCell_i.bulk_Pi;
    StoreSurfaceCell(surface_cell_info);
  }
  music_hydro_ptr->clear_surface_cell_vector();
}

void MpiMusic::PassPreEqEvolutionHistoryToFramework() {
  JSINFO << "Passing pre-equilibrium evolution information to JETSCAPE ... ";
  auto number_of_cells = pre_eq_ptr->get_number_of_fluid_cells();
  JSINFO << "Total number of pre-equilibrium fluid cells: " << number_of_cells;

  SetPreEqGridInfo();

  for (int i = 0; i < number_of_cells; i++) {
    std::unique_ptr<FluidCellInfo> fluid_cell_info_ptr(new FluidCellInfo);
    pre_eq_ptr->get_fluid_cell_with_index(i, fluid_cell_info_ptr);
    StoreHydroEvolutionHistory(fluid_cell_info_ptr);
  }
  pre_eq_ptr->clear_evolution_data();
}

void MpiMusic::PassHydroEvolutionHistoryToFramework() {
  JSINFO << "Passing hydro evolution information to JETSCAPE ... ";
  auto number_of_cells = music_hydro_ptr->get_number_of_fluid_cells();
  JSINFO << "Total number of MUSIC fluid cells: " << number_of_cells;

  SetHydroGridInfo();

  fluidCell *fluidCell_ptr = new fluidCell;
  for (int i = 0; i < number_of_cells; i++) {
    std::unique_ptr<FluidCellInfo> fluid_cell_info_ptr(new FluidCellInfo);
    music_hydro_ptr->get_fluid_cell_with_index(i, fluidCell_ptr);

    fluid_cell_info_ptr->energy_density = fluidCell_ptr->ed;
    fluid_cell_info_ptr->entropy_density = fluidCell_ptr->sd;
    fluid_cell_info_ptr->temperature = fluidCell_ptr->temperature;
    fluid_cell_info_ptr->pressure = fluidCell_ptr->pressure;
    fluid_cell_info_ptr->vx = fluidCell_ptr->vx;
    fluid_cell_info_ptr->vy = fluidCell_ptr->vy;
    fluid_cell_info_ptr->vz = fluidCell_ptr->vz;
    fluid_cell_info_ptr->mu_B = 0.0;
    fluid_cell_info_ptr->mu_C = 0.0;
    fluid_cell_info_ptr->mu_S = 0.0;
    fluid_cell_info_ptr->qgp_fraction = 0.0;
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 4; j++) {
        fluid_cell_info_ptr->pi[i][j] = fluidCell_ptr->pi[i][j];
      }
    }
    fluid_cell_info_ptr->bulk_Pi = fluidCell_ptr->bulkPi;
    StoreHydroEvolutionHistory(fluid_cell_info_ptr);
  }
  // check the cells now
  delete fluidCell_ptr;
  // check the cells now
  music_hydro_ptr->clear_hydro_info_from_memory();
}

void MpiMusic::GetHydroInfo(
    Jetscape::real t, Jetscape::real x, Jetscape::real y, Jetscape::real z,
    std::unique_ptr<FluidCellInfo> &fluid_cell_info_ptr) {
  GetHydroInfo_JETSCAPE(t, x, y, z, fluid_cell_info_ptr);
  // GetHydroInfo_MUSIC(t, x, y, z, fluid_cell_info_ptr);
}

void MpiMusic::GetHydroInfo_JETSCAPE(
    Jetscape::real t, Jetscape::real x, Jetscape::real y, Jetscape::real z,
    std::unique_ptr<FluidCellInfo> &fluid_cell_info_ptr) {
  auto temp = bulk_info.get_tz(t, x, y, z);
  fluid_cell_info_ptr = std::unique_ptr<FluidCellInfo>(new FluidCellInfo(temp));
}

void MpiMusic::GetHydroInfo_MUSIC(
    Jetscape::real t, Jetscape::real x, Jetscape::real y, Jetscape::real z,
    std::unique_ptr<FluidCellInfo> &fluid_cell_info_ptr) {
  fluid_cell_info_ptr = Jetscape::make_unique<FluidCellInfo>();
  fluidCell *fluidCell_ptr = new fluidCell;
  music_hydro_ptr->get_hydro_info(x, y, z, t, fluidCell_ptr);
  fluid_cell_info_ptr->energy_density = fluidCell_ptr->ed;
  fluid_cell_info_ptr->entropy_density = fluidCell_ptr->sd;
  fluid_cell_info_ptr->temperature = fluidCell_ptr->temperature;
  fluid_cell_info_ptr->pressure = fluidCell_ptr->pressure;
  fluid_cell_info_ptr->vx = fluidCell_ptr->vx;
  fluid_cell_info_ptr->vy = fluidCell_ptr->vy;
  fluid_cell_info_ptr->vz = fluidCell_ptr->vz;
  fluid_cell_info_ptr->mu_B = 0.0;
  fluid_cell_info_ptr->mu_C = 0.0;
  fluid_cell_info_ptr->mu_S = 0.0;
  fluid_cell_info_ptr->qgp_fraction = 0.0;

  for (int i = 0; i < 4; i++) {
    for (int j = 0; j < 4; j++) {
      fluid_cell_info_ptr->pi[i][j] = fluidCell_ptr->pi[i][j];
    }
  }
  fluid_cell_info_ptr->bulk_Pi = fluidCell_ptr->bulkPi;
  delete fluidCell_ptr;
}

bool MpiMusic::update_music_input_parameter(const std::string &filename,
                                            const std::string &key,
                                            int new_value) {
  std::ifstream infile(filename);
  if (!infile.is_open()) {
    std::cerr << "Error opening input file: " << filename << "\n";
    return false;
  }

  std::ostringstream buffer;
  std::string line;
  bool found = false;

  std::regex pattern("^\\s*" + key + R"(\s+([-+]?[0-9]*\.?[0-9]+)(\s+|$))");

  while (std::getline(infile, line)) {
    std::smatch match;
    if (std::regex_search(line, match, pattern)) {
      found = true;
      std::string comment;
      size_t comment_pos = line.find("#");
      if (comment_pos != std::string::npos) {
        comment = line.substr(comment_pos);
      }
      std::ostringstream newline;
      newline << key << " " << new_value;
      if (!comment.empty()) {
        newline << " " << comment;
      }
      buffer << newline.str() << "\n";
    } else {
      buffer << line << "\n";
    }
  }
  infile.close();

  if (!found) {
    std::cerr << "Parameter \"" << key << "\" not found in " << filename
              << "\n";
    return false;
  }

  std::ofstream outfile(filename);
  if (!outfile.is_open()) {
    std::cerr << "Error writing to file: " << filename << "\n";
    return false;
  }
  outfile << buffer.str();
  outfile.close();

  return true;
}
