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
#include <cstdlib>
#include <sys/stat.h>
#include <MakeUniqueHelper.h>

#include <string>
#include <sstream>
#include <vector>
#include <map>
#include <memory>
#include <regex>

#include "JetScapeLogger.h"
#include "MusicWrapper.h"
#include "CausalLiquefier.h"
#include "surfaceCell.h"
#include "music_logo.h"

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

namespace {
// The MUSIC instances by module id, for <restart_from> (an instance names the
// one whose checkpoint it starts from).
std::map<std::string, MpiMusic *> &MusicInstances() {
  static std::map<std::string, MpiMusic *> instances;
  return instances;
}
}  // namespace

MpiMusic::~MpiMusic() {
  auto &instances = MusicInstances();
  auto it = instances.find(GetId());
  if (it != instances.end() && it->second == this)
    instances.erase(it);
}

void MpiMusic::InitializeHydro(Parameter parameter_list) {
  MusicInstances()[GetId()] = this;
  int suppress_logo =
      GetXMLElementInt({"Hydro", "MUSIC", "suppress_logo"}, false);
  if (!suppress_logo)
    MUSIC_LOGO::display_logo(0);
  JSINFO << "Initialize MUSIC ...";
  VERBOSE(8);

  string input_file = GetXMLElementText({"Hydro", "MUSIC", "MUSIC_input_file"});
  doCooperFrye =
      GetXMLElementInt({"Hydro", "MUSIC", "Perform_CooperFrye_Freezeout"});

  // Write the EOS into the music input file BEFORE constructing MUSIC: MUSIC
  // builds its EOS tables from EOS_to_use in the constructor, and
  // set_parameter("EOS") afterwards only changes DATA.whichEOS. Updating the
  // file later made the first instance in a process use whatever EOS the
  // previous run (or a CMake re-configure, which restores the EOS 91 template)
  // left there. The file is also read by iSS.
  int EOS = GetXMLElementInt({"Hydro", "MUSIC", "EOS"});
  try {
    update_music_input_parameter(input_file, "EOS_to_use", EOS);
  } catch (const std::exception &e) {
    JSWARN << "Error updating EOS_to_use in MUSIC input file: " << e.what();
  }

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

  flag_ensure_MusicWrapper_output =
      (bool)GetXMLElementInt({"RootBulkWriter", "ensure_MusicWrapper_output"});

  // dump_hydro_only, skip_surface and store_evolution: the first
  // <Hydro><MUSIC> block sets them for every instance, the same tag in the
  // instance's own block overrides it (as freeze_out_surface below), e.g. a
  // two-stage jet leg that hands nothing to the framework and stores nothing.

  // Fast hydro-only ROOT dump (FastRootBulkWriter): keep MUSIC's native
  // in-memory evolution store and skip the framework AoS copy. Requires
  // output_evolution_to_memory = 1.
  dump_hydro_only_ =
      (bool)GetXMLElementInt({"Hydro", "MUSIC", "dump_hydro_only"}, false);
  const int own_dump_hydro_only = ReadOwnMusicBlockInt("dump_hydro_only");
  if (own_dump_hydro_only >= 0)
    dump_hydro_only_ = own_dump_hydro_only != 0;
  if (dump_hydro_only_ && flag_output_evo_to_memory != 1) {
    JSWARN << "MUSIC: dump_hydro_only=1 requires output_evolution_to_memory=1; "
              "the native evolution store will otherwise be empty.";
  }

  // Skip exporting MUSIC's freeze-out surface (hand-off + surface*.dat). MUSIC
  // still finds the surface internally (it is the hydro stop condition); this
  // only drops the unused export in a hydro-only dump. See <skip_surface>.
  skip_surface_ =
      (bool)GetXMLElementInt({"Hydro", "MUSIC", "skip_surface"}, false);
  const int own_skip_surface = ReadOwnMusicBlockInt("skip_surface");
  if (own_skip_surface >= 0)
    skip_surface_ = own_skip_surface != 0;

  // Store the evolution frames in MUSIC's in-memory store (see
  // set_store_evolution). Missing tag: on, as before.
  int store_evolution = 1;
  if (auto *el = JetScapeXML::Instance()->GetElement(
          {"Hydro", "MUSIC", "store_evolution"}, false)) {
    el->QueryIntText(&store_evolution);
  }
  const int own_store_evolution = ReadOwnMusicBlockInt("store_evolution");
  if (own_store_evolution >= 0)
    store_evolution = own_store_evolution;
  store_evolution_ = store_evolution != 0;

  ReadRestartSettings();
  ReadDropletWeight();

  // Slim framework copy of the evolution: e, s, T, vx, vy, vz only. See
  // <slim_bulk_info> and PassHydroEvolutionHistoryToFramework.
  slim_bulk_info_ =
      (bool)GetXMLElementInt({"Hydro", "MUSIC", "slim_bulk_info"}, false);
  if (slim_bulk_info_ && flag_preEq_output_evo_to_memory == 1) {
    JSWARN << "MUSIC: slim_bulk_info is not supported with a pre-equilibrium "
              "evolution in memory; handing over the full copy.";
    slim_bulk_info_ = false;
  }

  // MUSIC's momentum anisotropy / eccentricities vs eta_s (.dat files at four
  // steps per run, a serial pass over every cell). Missing tag: on, as before.
  int output_anisotropy_vs_etas = 1;
  if (auto *el = JetScapeXML::Instance()->GetElement(
          {"Hydro", "MUSIC", "output_momentum_anisotropy_vs_etas"}, false)) {
    el->QueryIntText(&output_anisotropy_vs_etas);
  }
  music_hydro_ptr->set_parameter("output_momentum_anisotropy_vs_etas",
                                 output_anisotropy_vs_etas);

  // Freeze-out surface: the first <Hydro><MUSIC> block sets it for every
  // instance, as for all MUSIC settings; the same tag inside this instance's
  // own block (matched by <name>) overrides it, e.g. no surface for a
  // two-stage background leg but one for the jet leg that gets particlized.
  freeze_out_surface_ =
      GetXMLElementInt({"Hydro", "MUSIC", "freeze_out_surface"});
  const int own_freeze_out_surface = ReadOwnMusicBlockInt("freeze_out_surface");
  if (own_freeze_out_surface >= 0) {
    freeze_out_surface_ = own_freeze_out_surface;
  }

  music_hydro_ptr->set_parameter("EOS", EOS);

  int beastMode = (GetXMLElementInt({"Hydro", "MUSIC", "beastMode"}));
  music_hydro_ptr->set_parameter("beastMode", beastMode);

  // A larger time step from <late_tau_switch> on (<late_delta_tau>; absent or
  // 0: a constant step).  MUSIC keeps the checks and the stored frames at
  // their spacing; the jet source follows the step
  // (HydroSourceJETSCAPE::hydro_dtau_changed, CausalLiquefier's schedule).
  late_delta_tau_ = 0.;
  late_tau_switch_ = 0.;
  if (auto *el = JetScapeXML::Instance()->GetElement(
          {"Hydro", "MUSIC", "late_delta_tau"}, false)) {
    el->QueryDoubleText(&late_delta_tau_);
  }
  if (auto *el = JetScapeXML::Instance()->GetElement(
          {"Hydro", "MUSIC", "late_tau_switch"}, false)) {
    el->QueryDoubleText(&late_tau_switch_);
  }
  music_hydro_ptr->set_parameter("late_delta_tau", late_delta_tau_);
  music_hydro_ptr->set_parameter("late_tau_switch", late_tau_switch_);
  if (late_delta_tau_ > 0.) {
    JSINFO << "MUSIC late step: delta_tau " << late_delta_tau_
           << " fm/c from tau = " << late_tau_switch_ << " fm/c on";
  }

  // <symmetric_flux_fallback> (music4gpu): a KT half-cell state that cannot be
  // reconstructed falls back to the cell on its side of the interface, so the
  // two cells of an interface use the same flux (1, the default since
  // 2026-11-17). 0 keeps the old fallback to the cell computing the flux
  // (not conserving; only to continue a campaign begun with it).
  int symmetric_flux_fallback = 1;
  if (auto *el = JetScapeXML::Instance()->GetElement(
          {"Hydro", "MUSIC", "symmetric_flux_fallback"}, false)) {
    el->QueryIntText(&symmetric_flux_fallback);
  }
  music_hydro_ptr->set_parameter("symmetric_flux_fallback",
                                 symmetric_flux_fallback);
  JSINFO << "MUSIC: KT flux fallback "
         << (symmetric_flux_fallback == 1
                 ? "symmetric, conserving (<symmetric_flux_fallback> 1)"
                 : "to the computing cell, the old rule "
                   "(<symmetric_flux_fallback> 0)");

  // <quest_revert_as_cpu> (music4gpu): the GPU shear regulator sets W^{mu nu}
  // to 0 when pi^{mu nu} pi_{mu nu} comes out negative, as the CPU does (1,
  // the default since 2026-11-17). 0 keeps the old GPU clamp.
  int quest_revert_as_cpu = 1;
  if (auto *el = JetScapeXML::Instance()->GetElement(
          {"Hydro", "MUSIC", "quest_revert_as_cpu"}, false)) {
    el->QueryIntText(&quest_revert_as_cpu);
  }
  music_hydro_ptr->set_parameter("quest_revert_as_cpu", quest_revert_as_cpu);
  JSINFO << "MUSIC: GPU shear regulator "
         << (quest_revert_as_cpu == 1
                 ? "as on the CPU (<quest_revert_as_cpu> 1)"
                 : "with the old clamp (<quest_revert_as_cpu> 0)");

  // The GPU evolves only the region with matter (music4gpu, CUDA; opt-in):
  // <active_region_eps> [GeV/fm^3] > 0 turns it on (absent or 0: the whole
  // grid), <active_region_halo> [cells, default 3] and <active_region_dtau>
  // [fm/c, default 0.1] set the margin and how often the region is rebuilt.
  double active_region_eps = 0.;
  if (auto *el = JetScapeXML::Instance()->GetElement(
          {"Hydro", "MUSIC", "active_region_eps"}, false)) {
    el->QueryDoubleText(&active_region_eps);
  }
  if (active_region_eps > 0.) {
    int active_region_halo = 3;
    double active_region_dtau = 0.1;
    if (auto *el = JetScapeXML::Instance()->GetElement(
            {"Hydro", "MUSIC", "active_region_halo"}, false)) {
      el->QueryIntText(&active_region_halo);
    }
    if (auto *el = JetScapeXML::Instance()->GetElement(
            {"Hydro", "MUSIC", "active_region_dtau"}, false)) {
      el->QueryDoubleText(&active_region_dtau);
    }
    music_hydro_ptr->set_parameter("active_region_eps", active_region_eps);
    music_hydro_ptr->set_parameter("active_region_halo", active_region_halo);
    music_hydro_ptr->set_parameter("active_region_dtau", active_region_dtau);
    JSINFO << "MUSIC active region: e > " << active_region_eps
           << " GeV/fm^3, halo " << active_region_halo
           << " cells, rebuilt every " << active_region_dtau
           << " fm/c (GPU only)";
  }

  // The strings' energy-momentum source filled on the GPU (music4gpu
  // StringSourceGPU; opt-in): <string_source_gpu> 1.  3dMCGlauber strings
  // without baryon source (Include_Rhob 0) and pre-flow; otherwise MUSIC keeps
  // the CPU fill and says why.  Absent or 0: the CPU fill.
  int string_source_gpu = 0;
  if (auto *el = JetScapeXML::Instance()->GetElement(
          {"Hydro", "MUSIC", "string_source_gpu"}, false)) {
    el->QueryIntText(&string_source_gpu);
  }
  if (string_source_gpu != 0) {
    music_hydro_ptr->set_parameter("string_source_gpu", string_source_gpu);
    JSINFO << "MUSIC: the string source is filled on the GPU "
              "(<string_source_gpu> 1)";
  }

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
      // the temperature of MUSIC's surface, for the modules that take it
      // (HybridHadronization's thermal partons)
      hydro_freeze_out_temperature = freezeout_temperature;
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
  } else if (initialProfile_ == 13 || initialProfile_ == 131) {
    auto QCDStringList = ini->GetQCDStringList();
    if (QCDStringList.size() == 0) {
      status = -1;
    } else {
      music_hydro_ptr->generate_hydro_source_terms(ini->GetQCDStringList());
      music_hydro_ptr->initialize_hydro_xscape(nx, ny, nz, dx, dy, dz);
    }
  } else {
    music_hydro_ptr->generate_hydro_source_terms();
    double tau0 = pre_eq_ptr->GetPreequilibriumEndTime();
    JSINFO << "Hydro initial time  tau0 = " << tau0 << " fm";
    // <extrude_eta> N (> 1) with a boost-invariant (one eta cell) initial
    // state: the same transverse profile in N eta_s cells of <extrude_deta>,
    // a boost-invariant 3+1D medium (the reference for the 2+1D wake).
    const int n_ext =
        GetXMLElementInt({"Hydro", "MUSIC", "extrude_eta"}, false);
    if (n_ext > 1 && nz == 1) {
      const double d_ext =
          GetXMLElementDouble({"Hydro", "MUSIC", "extrude_deta"}, false);
      if (!(d_ext > 0.0)) {
        JSWARN << "<Hydro><MUSIC><extrude_eta> needs <extrude_deta> > 0";
        exit(1);
      }
      // MUSIC's index (ny neta) ix + neta iy + ieta: eta runs fastest
      auto ext = [n_ext](const std::vector<double> &v) {
        std::vector<double> o(v.size() * n_ext);
        for (std::size_t i = 0; i < v.size(); i++)
          for (int k = 0; k < n_ext; k++)
            o[i * n_ext + k] = v[i];
        return o;
      };
      nz = n_ext;
      dz = d_ext;
      z_max = 0.5 * n_ext * d_ext;
      JSINFO << "MUSIC " << GetId() << ": the boost-invariant initial state "
             << "extruded to " << nz << " eta_s cells of " << dz;
      music_hydro_ptr->initialize_hydro_from_jetscape_preequilibrium_vectors(
          tau0, dx, dz, z_max, nz, ext(pre_eq_ptr->e_), ext(pre_eq_ptr->P_),
          ext(pre_eq_ptr->utau_), ext(pre_eq_ptr->ux_), ext(pre_eq_ptr->uy_),
          ext(pre_eq_ptr->ueta_), ext(pre_eq_ptr->pi00_),
          ext(pre_eq_ptr->pi01_), ext(pre_eq_ptr->pi02_),
          ext(pre_eq_ptr->pi03_), ext(pre_eq_ptr->pi11_),
          ext(pre_eq_ptr->pi12_), ext(pre_eq_ptr->pi13_),
          ext(pre_eq_ptr->pi22_), ext(pre_eq_ptr->pi23_),
          ext(pre_eq_ptr->pi33_), ext(pre_eq_ptr->bulk_Pi_));
    } else {
      music_hydro_ptr->initialize_hydro_from_jetscape_preequilibrium_vectors(
          tau0, dx, dz, z_max, nz, pre_eq_ptr->e_, pre_eq_ptr->P_,
          pre_eq_ptr->utau_, pre_eq_ptr->ux_, pre_eq_ptr->uy_,
          pre_eq_ptr->ueta_, pre_eq_ptr->pi00_, pre_eq_ptr->pi01_,
          pre_eq_ptr->pi02_, pre_eq_ptr->pi03_, pre_eq_ptr->pi11_,
          pre_eq_ptr->pi12_, pre_eq_ptr->pi13_, pre_eq_ptr->pi22_,
          pre_eq_ptr->pi23_, pre_eq_ptr->pi33_, pre_eq_ptr->bulk_Pi_);
    }
  }
  // The jet source needs the hydro time step whatever the initial condition:
  // it sets the droplet pruning window (HydroSourceJETSCAPE::
  // prepare_list_for_current_tau_frame, [tau - dtau, tau + 2 dtau]) and the
  // hadronic liquefier's 1/dtau.  It used to be set only without a
  // pre-equilibrium module, so string initial conditions (13 / 131) kept the
  // 0.1 fm default window, five times wider than needed with Delta_Tau 0.02:
  // correct (the window only has to hold the query times) but the droplet
  // source was evaluated at ~2.6x as many steps.
  hydro_source_terms_ptr->set_hydro_dtau(
      music_hydro_ptr->get_hydro_dtau_grid());
  hydro_source_terms_ptr->set_late_hydro_step(late_delta_tau_,
                                              late_tau_switch_);

  // MUSIC's computational grid, as initialize_hydro_xscape() and the
  // pre-equilibrium path set it (cell centres -size/2 + i d, size = n d; the
  // pre-equilibrium path uses dy = dx).  The liquefier normalizes each
  // droplet on exactly these cells.  One eta cell (boost invariant): no grid.
  {
    HydroGrid grid;
    const bool pre_eq_path = !(pre_eq_ptr == nullptr || initialProfile_ == 13 ||
                               initialProfile_ == 131);
    grid.nx = nx;
    grid.ny = ny;
    grid.neta = nz;
    grid.dx = dx;
    grid.dy = pre_eq_path ? dx : dy;
    grid.deta = dz;
    grid.x_min = -0.5 * grid.nx * grid.dx;
    grid.y_min = -0.5 * grid.ny * grid.dy;
    grid.eta_min = -0.5 * grid.neta * grid.deta;
    if (nz == 1) {
      // 2+1D: the source is per unit eta_s (the liquefier's 2D mode)
      grid.boost_invariant = true;
      grid.deta = 1.0;
      grid.eta_min = 0.0;
    }
    hydro_source_terms_ptr->set_hydro_grid(grid);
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
    ApplyFreezeOutSurface();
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
      // The combined history (pre-equilibrium frames, then MUSIC's) has one
      // spacing, the pre-equilibrium module's.  MUSIC stores a frame every
      // output_evolution_every_N_timesteps steps (hydroDtau = dtau x N), so its
      // step is that spacing / N: with N > 1 the earlier rule (step = spacing)
      // stored MUSIC's frames N times farther apart than the history assumed.
      // The pre-equilibrium frame count and N together set MUSIC's step.
      const double dtau_frames = pre_eq_ptr->GetPreequilibriumEvodtau();
      int n_every = GetXMLElementInt(
          {"Hydro", "MUSIC", "output_evolution_every_N_timesteps"}, false);
      if (n_every < 1) n_every = 1;
      const double dtau = dtau_frames / n_every;
      JSINFO << "Reset MUSIC dtau by PreEq module: dtau = " << dtau
             << " fm/c (frames every " << dtau_frames
             << " fm/c, a MUSIC frame every " << n_every << " steps)";
      music_hydro_ptr->set_parameter("dtau", dtau);
      // MUSIC's late step keeps the frames on their grid only when it divides
      // the frame spacing: take the nearest such step.
      if (late_delta_tau_ > 0.) {
        const double ratio = dtau_frames / late_delta_tau_;
        const long k = std::max(1L, std::lround(ratio));
        if (std::abs(ratio - k) > 1e-6 * std::max(1.0, ratio)) {
          const double late = dtau_frames / k;
          JSWARN << "late_delta_tau " << late_delta_tau_
                 << " fm/c does not divide the frame spacing " << dtau_frames
                 << " fm/c of the combined history: using " << late << " fm/c";
          late_delta_tau_ = late;
          music_hydro_ptr->set_parameter("late_delta_tau", late_delta_tau_);
        }
      }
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
    ApplyFreezeOutSurface();
    music_hydro_ptr->set_parameter("store_hydro_info_frames",
                                   store_evolution_ ? 1 : 0);
    restart_status_.clear();
    if (restart_from_ == nullptr && !restart_from_id_.empty()) {
      ResolveRestartFrom();
    }
    SetUpEtaMomentSolver();
#if defined(USE_CUDA) || defined(USE_METAL)
    music_hydro_ptr->set_checkpoint_tau(CheckpointTauForMusic());
    if (restart_from_ != nullptr) {
      auto checkpoint = restart_from_->music_hydro_ptr->get_checkpoint();
      if (checkpoint && checkpoint->valid) {
        music_hydro_ptr->set_resume_from(checkpoint);
      } else {
        restart_status_ =
            "run from tau0: " + restart_from_->GetId() + " has no checkpoint";
      }
    }
#endif
    music_hydro_ptr->run_hydro();
    // The fluid starts at MUSIC's tau0 of this run (with 3dMCGlauber strings
    // set per event by the earliest string). Matter and LBT read it as their
    // tStart (GetHydroTau0Signal) and start the medium interaction there, i.e.
    // when the stored evolution begins. FluidDynamics' setter:
    // MpiMusic::SetHydroStartTime would also reset MUSIC's Initial_time_tau_0.
    FluidDynamics::SetHydroStartTime(music_hydro_ptr->get_hydro_tau0());
#if defined(USE_CUDA) || defined(USE_METAL)
    if (restart_from_ != nullptr) {
      if (restart_status_.empty()) {
        restart_status_ = music_hydro_ptr->get_resume_status();
      }
      JSINFO << "MUSIC " << GetId() << " restart: " << restart_status_;
    }
#endif
    hydro_status = FINISHED;
    WarnIfGridBoundaryHit();
    if (has_source_terms) {
      const std::string s =
          hydro_source_terms_ptr->liquefier_normalization_summary();
      if (!s.empty())
        JSINFO << "Jet source: " << s;
      const auto &w = hydro_source_terms_ptr->get_droplet_weight();
      if (!w.trivial()) {
        const auto &st = hydro_source_terms_ptr->get_droplet_eta_stats();
        if (auto sv = hydro_source_terms_ptr->get_eta_moment_solver())
          JSINFO << "Jet source " << GetId() << ": second-moment solver, "
                 << sv->steps() << " steps, max |Q| " << sv->q_max()
                 << ", sum Q dx dy " << sv->q_total();
        JSINFO << "Jet source " << GetId() << ": droplet weight " << w.name()
               << " about eta_c = " << w.eta_c << " (droplets: " << st.n << ", "
               << st.sum_e << " GeV, mean eta " << st.eta_mean << ", var "
               << st.eta_var << ")";
      }
    }
  }

  if (dump_hydro_only_) {
    // Fast path: keep MUSIC's native in-memory store for the
    // FastRootBulkWriter. Publish the grid metadata (cheap scalars) but do NOT
    // build bulk_info.data (the per-cell framework AoS copy). Overrides
    // ensure_MusicWrapper_output.
    // The native store holds hydro steps only: MUSIC's tau axis, not the
    // combined pre-eq + hydro history (whose tau_min and dtau a leg that keeps
    // its native store never sets, so its check reported garbage).
    SetHydroGridInfo(false);
    bulk_info.tau_min = music_hydro_ptr->get_hydro_tau0();
    bulk_info.dtau = music_hydro_ptr->get_hydro_dtau();
    bulk_info.ntau = music_hydro_ptr->get_ntau();
    if (store_evolution_) {
      JSINFO << "MUSIC dump_hydro_only: retaining native store ("
             << music_hydro_ptr->get_number_of_fluid_cells()
             << " cells), skipping framework copy.";
    } else {
      JSINFO << "MUSIC " << GetId() << ": evolution not stored ("
             << bulk_info.ntau << " steps, grid metadata only).";
    }
  } else if (flag_output_evo_to_memory == 1 && !has_source_terms) {
    if (!has_source_terms) {
      // only the first hydro without source term will be stored
      // in memory for jet energy loss calculations
      if (flag_preEq_output_evo_to_memory == 0) {
        clear_up_evolution_data();
      }
      PassHydroEvolutionHistoryToFramework();
      JSINFO << "Number of fluid cells received by JETSCAPE: "
             << bulk_info.get_data_size()
             << (bulk_info.UsesDataVector() ? " (slim copy)" : "");
      LogEnergyLossStartTime();
    }
  } else if (flag_ensure_MusicWrapper_output) {
    PassHydroEvolutionHistoryToFramework();
    JSINFO << "number of fluid cells received by the JETSCAPE: "
           << bulk_info.get_data_size()
           << (bulk_info.UsesDataVector() ? " (slim copy)" : "");
    LogEnergyLossStartTime();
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
    PassHydroSurfaceToFramework();
  } else {
    collect_freeze_out_surface();
  }

  if (hydro_status == FINISHED && doCooperFrye == 1) {
    music_hydro_ptr->run_Cooper_Frye();
  }
}

namespace {
// The text of `el` without surrounding white space ("" if none).
std::string TrimmedText(const tinyxml2::XMLElement *el) {
  if (el == nullptr || el->GetText() == nullptr)
    return "";
  std::string s = el->GetText();
  s.erase(0, s.find_first_not_of(" \t\n\r"));
  s.erase(s.find_last_not_of(" \t\n\r") + 1);
  return s;
}

// The <Hydro><MUSIC> blocks of the user XML.
std::vector<tinyxml2::XMLElement *> UserMusicBlocks() {
  std::vector<tinyxml2::XMLElement *> blocks;
  auto *root = JetScapeXML::Instance()->GetXMLRootUser();
  if (root == nullptr)
    return blocks;
  for (auto *hydro = root->FirstChildElement("Hydro"); hydro != nullptr;
       hydro = hydro->NextSiblingElement("Hydro")) {
    if (auto *music = hydro->FirstChildElement("MUSIC"))
      blocks.push_back(music);
  }
  return blocks;
}
}  // namespace

// The element `tag` inside this instance's own <Hydro><MUSIC> block of the
// user XML (the one whose <name> is this module's id), or nullptr.
tinyxml2::XMLElement *MpiMusic::OwnMusicBlockElement(const char *tag) const {
  for (auto *music : UserMusicBlocks()) {
    if (TrimmedText(music->FirstChildElement("name")) != GetId())
      continue;
    return music->FirstChildElement(tag);
  }
  return nullptr;
}

// The value of `tag` inside this instance's own <Hydro><MUSIC> block, or -1 if
// not set there.
int MpiMusic::ReadOwnMusicBlockInt(const char *tag) const {
  auto *value = OwnMusicBlockElement(tag);
  if (value == nullptr || value->GetText() == nullptr)
    return -1;
  return std::atoi(value->GetText());
}

bool MpiMusic::set_droplet_weight(const std::string &name,
                                  const std::string &eta_c,
                                  bool kernel_moments) {
  DropletWeight w;
  if (!DropletWeight::parse(name, w))
    return false;
  w.kernel_moments = kernel_moments;
  std::string ec = eta_c;
  ec.erase(0, ec.find_first_not_of(" \t\n\r"));
  ec.erase(ec.find_last_not_of(" \t\n\r") + 1);
  double fixed = 0.0;
  const bool from_event = ec.empty() || ec == "event";
  if (!from_event) {
    try {
      std::size_t pos = 0;
      fixed = std::stod(ec, &pos);
      if (pos != ec.size())
        return false;
    } catch (...) {
      return false;
    }
  }
  hydro_source_terms_ptr->set_droplet_weight(w, from_event, fixed);
  if (!w.trivial())
    JSINFO << "MUSIC " << GetId() << ": droplet weight " << w.name()
           << " in u = eta_d - eta_c, eta_c "
           << (from_event ? std::string("the event's droplet mean")
                          : std::to_string(fixed))
           << (kernel_moments && w.power >= 2
                   ? ", the kernel's own eta moments included (2D mode)"
                   : "");
  return true;
}

// <droplet_weight> and <droplet_weight_eta_c>, only in the instance's own
// block (a first-block default would weight the background's ... nothing, but
// every jet leg alike).
void MpiMusic::ReadDropletWeight() {
  const std::string name = TrimmedText(OwnMusicBlockElement("droplet_weight"));
  const std::string eta_c =
      TrimmedText(OwnMusicBlockElement("droplet_weight_eta_c"));
  eta_moment_leg_id_ = TrimmedText(OwnMusicBlockElement("eta_moment_leg"));
  eta_moment_bg_id_ =
      TrimmedText(OwnMusicBlockElement("eta_moment_background"));
  if (eta_moment_leg_id_ == "none")
    eta_moment_leg_id_.clear();
  if (eta_moment_bg_id_ == "none")
    eta_moment_bg_id_.clear();
  if (!eta_moment_leg_id_.empty() || !eta_moment_bg_id_.empty()) {
    if (eta_moment_leg_id_.empty() || eta_moment_bg_id_.empty()) {
      JSWARN << "MUSIC " << GetId() << ": <eta_moment_leg> and "
             << "<eta_moment_background> go together";
      exit(1);
    }
    JSINFO << "MUSIC " << GetId() << ": second-moment solver on (leg A "
           << eta_moment_leg_id_ << ", background " << eta_moment_bg_id_ << ")";
  }
  const std::string km =
      TrimmedText(OwnMusicBlockElement("droplet_weight_kernel_moments"));
  const bool kernel_moments = km.empty() || km != "0";
  if (name.empty() && eta_c.empty())
    return;
  if (!set_droplet_weight(name, eta_c, kernel_moments)) {
    JSWARN << "MUSIC " << GetId() << ": <droplet_weight> '" << name
           << "' / <droplet_weight_eta_c> '" << eta_c
           << "' not understood (weights: 1, eta, eta+, eta-, etaN, etaN+, "
              "etaN-; eta_c: event or a number)";
    exit(1);
  }
}

// The second-moment solver of a 2+1D moment leg C: per evolution, leg A's
// stored frames (store_evolution 1; read cell by cell on the common grid) and
// the background's framework evolution give the solver its fields.
void MpiMusic::SetUpEtaMomentSolver() {
  if (eta_moment_leg_id_.empty()) {
    hydro_source_terms_ptr->set_eta_moment_solver(nullptr);
    return;
  }
  auto &instances = MusicInstances();
  auto ia = instances.find(eta_moment_leg_id_);
  auto ib = instances.find(eta_moment_bg_id_);
  if (ia == instances.end() || ib == instances.end() || ia->second == this) {
    JSWARN << "MUSIC " << GetId() << ": the second-moment solver's leg "
           << eta_moment_leg_id_ << " / background " << eta_moment_bg_id_
           << " is no other MUSIC instance";
    exit(1);
  }
  MpiMusic *leg = ia->second;
  MpiMusic *bg = ib->second;
  MUSIC *ma = leg->music_hydro_ptr.get();
  const int n_cells = ma->get_number_of_fluid_cells();
  const int ntau = ma->get_ntau(), nx = ma->get_nx(), neta = ma->get_neta();
  const auto &hg = hydro_source_terms_ptr->get_hydro_grid();
  if (n_cells <= 0 || neta != 1 || nx != hg.nx || hg.ny != nx ||
      static_cast<long>(ntau) * nx * nx != n_cells) {
    JSWARN << "MUSIC " << GetId() << ": the second-moment solver needs "
           << eta_moment_leg_id_ << "'s stored 2+1D evolution on this grid "
           << "(store_evolution 1; cells " << n_cells << ", ntau " << ntau
           << ", nx " << nx << ", neta " << neta << ", this grid " << hg.nx
           << " x " << hg.ny << "): no solver this event";
    hydro_source_terms_ptr->set_eta_moment_solver(nullptr);
    return;
  }
  const double tau0 = ma->get_hydro_tau0(), dtau = ma->get_hydro_dtau();
  EtaMomentSolver::Grid g;
  g.nx = hg.nx;
  g.ny = hg.ny;
  g.x_min = hg.x_min;
  g.y_min = hg.y_min;
  g.dx = hg.dx;
  g.dy = hg.dy;
  auto solver = std::make_shared<EtaMomentSolver>();
  auto bg_fn = [bg](double t, double x, double y, double &p, double &vx,
                    double &vy) {
    std::unique_ptr<FluidCellInfo> c;
    bg->GetHydroInfo(t, x, y, 0.0, c);
    if (!c || !(c->energy_density > 0.0))
      return false;
    p = c->pressure;
    vx = c->vx;
    vy = c->vy;
    return true;
  };
  auto leg_fn = [ma, g, tau0, dtau, ntau, nx](double t, double x, double y,
                                              double &p) {
    const long k = std::lround((t - tau0) / dtau);
    const long ix = std::lround((x - g.x_min) / g.dx);
    const long iy = std::lround((y - g.y_min) / g.dy);
    if (k < 0 || k >= ntau || ix < 0 || ix >= nx || iy < 0 || iy >= nx)
      return false;
    fluidCell cell;
    ma->get_fluid_cell_with_index(static_cast<int>(iy + nx * (ix + nx * k)),
                                  &cell);
    p = cell.pressure;
    return true;
  };
  auto src = hydro_source_terms_ptr.get();
  auto cur_fn = [src](double tau, std::vector<double> &out) {
    src->eta_current_on_grid(tau, out);
  };
  solver->configure(g, tau0, dtau, tau0 + (ntau - 1) * dtau, bg_fn, leg_fn,
                    cur_fn);
  hydro_source_terms_ptr->set_eta_moment_solver(solver);
}

// <restart_from> and <checkpoint_tau>, both only in an instance's own block
// (a first-block default would make every instance restart or keep a
// checkpoint; the main XML's none / 0 are off). The jet leg names the
// background in <restart_from>; the background then keeps a checkpoint at its
// own <checkpoint_tau> if > 0, else at the liquefier's tau_delay, before which
// no droplet deposits.
// The setters (set_restart_from, set_checkpoint_tau) override both.
void MpiMusic::ReadRestartSettings() {
  restart_from_id_ = TrimmedText(OwnMusicBlockElement("restart_from"));
  if (restart_from_id_ == "none")
    restart_from_id_.clear();
  if (restart_from_id_ == GetId()) {
    JSWARN << "MUSIC " << GetId() << ": <restart_from> names this instance "
           << "itself; ignored.";
    restart_from_id_.clear();
  }

  bool restart_source = false;
  for (auto *music : UserMusicBlocks()) {
    if (TrimmedText(music->FirstChildElement("restart_from")) == GetId() &&
        TrimmedText(music->FirstChildElement("name")) != GetId()) {
      restart_source = true;
    }
  }
  checkpoint_tau_ = 0.;
  if (auto *el = OwnMusicBlockElement("checkpoint_tau")) {
    el->QueryDoubleText(&checkpoint_tau_);
  }
  // the liquefier's deposit schedule, for CheckpointTauForMusic()
  liquefier_tau_delay_ = 0.;
  liquefier_dtau_ = 0.;
  auto *delay_el = JetScapeXML::Instance()->GetElement(
      {"Liquefier", "CausalLiquefier", "tau_delay"}, false);
  if (delay_el != nullptr)
    delay_el->QueryDoubleText(&liquefier_tau_delay_);
  if (auto *el = JetScapeXML::Instance()->GetElement(
          {"Liquefier", "CausalLiquefier", "dtau"}, false)) {
    el->QueryDoubleText(&liquefier_dtau_);
  }
  if (checkpoint_tau_ <= 0. && restart_source) {
    if (delay_el != nullptr) {
      checkpoint_tau_ = liquefier_tau_delay_;
    } else {
      JSWARN << "MUSIC " << GetId() << ": an instance restarts from this one "
             << "but there is neither <checkpoint_tau> in its block nor a "
             << "<Liquefier><CausalLiquefier><tau_delay>: no checkpoint, every "
             << "restart runs from tau0.";
    }
  }
  if (checkpoint_tau_ > 0.) {
    JSINFO << "MUSIC " << GetId()
           << ": checkpoint at tau <= " << checkpoint_tau_ << " fm/c"
           << (restart_source ? " (for <restart_from>)" : "");
  }
#if !defined(USE_CUDA) && !defined(USE_METAL)
  if (!restart_from_id_.empty() || checkpoint_tau_ > 0.) {
    JSWARN << "MUSIC " << GetId() << ": <restart_from> / <checkpoint_tau> "
           << "need music4gpu (CUDA or Metal); CPU MUSIC ignores them.";
  }
#endif
}

// The checkpoint time handed to MUSIC.  A jet leg takes a checkpoint only if
// its jet source reports nothing for every step before the checkpoint's: MUSIC
// replays the per-step test of HydroSourceJETSCAPE, which keeps a droplet from
// two steps plus CausalLiquefier::deposit_half_width() before its deposit time
// on.  A droplet made at the hard vertex (tau = 0) deposits at tau_delay.  A
// checkpoint whose step ends less than that half width before tau_delay is
// therefore refused by every event with such a droplet -- two of six Pb+Pb
// Z+jet events, which then ran from tau0 -- although it gains a few steps at
// most.  So a checkpoint time in that last stretch up to tau_delay, which
// includes the default and set_checkpoint_tau(tau_delay), is moved to the
// start of the stretch.  An earlier time, or one after tau_delay (which only
// events without early droplets can use), is taken as given.
double MpiMusic::CheckpointTauForMusic() {
  double tau = checkpoint_tau_;
  if (tau > 0. && liquefier_tau_delay_ > 0.) {
    // the largest step of the schedule, as the liquefier sees it
    const double step = std::max({music_hydro_ptr->get_hydro_dtau_grid(),
                                  late_delta_tau_, liquefier_dtau_});
    const double safe =
        liquefier_tau_delay_ - CausalLiquefier::half_width(step) - 1e-6;
    if (tau > safe && tau <= liquefier_tau_delay_ + 1e-9)
      tau = safe;
  }
  if (tau != reported_checkpoint_tau_) {
    reported_checkpoint_tau_ = tau;
    if (tau != checkpoint_tau_) {
      JSINFO << "MUSIC " << GetId() << ": checkpoint at tau <= " << tau
             << " fm/c, not " << checkpoint_tau_ << ": a droplet made at the "
             << "hard vertex is in reach of the jet source from there on "
             << "(tau_delay " << liquefier_tau_delay_ << " fm/c).";
    }
  }
  return tau;
}

// <restart_from>: the instance of that id, once (at the first evolution, when
// every instance is initialized).
void MpiMusic::ResolveRestartFrom() {
  const std::string id = restart_from_id_;
  restart_from_id_.clear();
  auto &instances = MusicInstances();
  auto it = instances.find(id);
  if (it == instances.end() || it->second == this) {
    JSWARN << "MUSIC " << GetId() << ": <restart_from> " << id << " is no "
           << "other MUSIC instance; every evolution runs from tau0.";
    return;
  }
  restart_from_ = it->second;
  JSINFO << "MUSIC " << GetId() << " starts from " << id << "'s state at tau "
         << "<= " << restart_from_->checkpoint_tau_ << " fm/c (<restart_from>)";
  if (restart_from_->checkpoint_tau_ <= 0.) {
    JSWARN << "MUSIC " << GetId() << ": " << id << " keeps no checkpoint "
           << "(checkpoint_tau 0), so every evolution runs from tau0.";
  }
  if (freeze_out_surface_ != 0 && restart_from_->freeze_out_surface_ == 0) {
    JSWARN << "MUSIC " << GetId() << " builds the freeze-out surface and " << id
           << " does not, so its checkpoint lacks it: every evolution "
           << "runs from tau0. Build the surface on both legs or on neither.";
  }
}

// Hand the freeze-out surface setting to MUSIC at the start of every
// evolution, so a change made after Init() (set_freeze_out_surface) applies.
void MpiMusic::ApplyFreezeOutSurface() {
  music_hydro_ptr->set_parameter("freeze_out_surface", freeze_out_surface_);
  if (freeze_out_surface_ == reported_freeze_out_surface_)
    return;
  reported_freeze_out_surface_ = freeze_out_surface_;  // report on change only
  JSINFO << "MUSIC " << GetId() << ": freeze-out surface "
         << (freeze_out_surface_ ? "built"
                                 : "NOT built (stops on max e < e_fo instead)");
  if (freeze_out_surface_ == 0 && !skip_surface_) {
    JSWARN << "MUSIC " << GetId() << ": freeze_out_surface = 0, so there is no "
           << "freeze-out surface to hand on (soft particlization of this "
           << "instance would get none).";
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

void MpiMusic::SetHydroGridInfo(bool with_history) {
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

  history_info_.clear();
  if (flag_preEq_output_evo_to_memory == 0 || !with_history) {
    bulk_info.tau_min = music_hydro_ptr->get_hydro_tau0();
    bulk_info.dtau = music_hydro_ptr->get_hydro_dtau();
    bulk_info.ntau = music_hydro_ptr->get_ntau();
  } else {
    bulk_info.ntau = music_hydro_ptr->get_ntau() + pre_eq_frames_in_history_;
    // The combined history's last frame should be MUSIC's: one spacing for
    // both parts, MUSIC's frames every dtau x N.
    const double tau_last = bulk_info.tau_min + (bulk_info.ntau - 1) * bulk_info.dtau;
    const double tau_music = music_hydro_ptr->get_hydro_tau0() +
        (music_hydro_ptr->get_ntau() - 1) * music_hydro_ptr->get_hydro_dtau();
    JSINFO << "Pre-equilibrium + hydro history: " << bulk_info.ntau
           << " frames from " << bulk_info.tau_min << " fm/c every "
           << bulk_info.dtau << " fm/c, last " << tau_last
           << " fm/c (MUSIC's last frame " << tau_music << " fm/c)";
    const bool consistent = std::abs(tau_last - tau_music) <= 0.5 * bulk_info.dtau;
    history_info_ = {{"tau_min", bulk_info.tau_min},
                     {"dtau", bulk_info.dtau},
                     {"ntau", double(bulk_info.ntau)},
                     {"tau_last", tau_last},
                     {"pre_eq_frames", double(pre_eq_frames_in_history_)},
                     {"music_tau0", music_hydro_ptr->get_hydro_tau0()},
                     {"music_dtau", music_hydro_ptr->get_hydro_dtau()},
                     {"music_last", tau_music},
                     {"consistent", consistent ? 1.0 : 0.0}};
    if (!consistent) {
      JSWARN << "the combined history's frames do not match MUSIC's: MUSIC "
             << "stores a frame every " << music_hydro_ptr->get_hydro_dtau()
             << " fm/c, the history assumes " << bulk_info.dtau << " fm/c";
    }
  }
}

// Per event, after the history is stored: where Matter, LBT and AdSCFT start the
// medium interaction (<Eloss><tStart>, or MUSIC's tau0 with <tStartFromHydro> 1;
// JetEnergyLoss::EnergyLossStartTime) and where the stored medium they read begins.
void MpiMusic::LogEnergyLossStartTime() {
  if (GetXMLElement({"Eloss", "tStart"}, false) == nullptr)
    return;  // no energy loss configured
  const double t_xml = GetXMLElementDouble({"Eloss", "tStart"});
  const bool from_hydro =
      GetXMLElementInt({"Eloss", "tStartFromHydro"}, false) != 0;
  const double tau0 = music_hydro_ptr->get_hydro_tau0();
  const double t_medium = bulk_info.tau_min;
  const double t = from_hydro ? tau0 : t_xml;
  std::ostringstream msg;
  msg << "Energy loss start time = " << t << " fm/c ("
      << (from_hydro ? "MUSIC's tau0, <Eloss><tStartFromHydro> 1"
                     : "<Eloss><tStart>")
      << "); " << GetId() << ": tau0 = " << tau0
      << " fm/c, stored medium from " << t_medium << " fm/c";
  if (t < t_medium - 1e-4)
    msg << "; before " << t_medium
        << " fm/c the medium lookup is vacuum";
  JSINFO << msg.str();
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

  // The pre-equilibrium frames run from tauj to its end time, which is MUSIC's
  // tau0; MUSIC's first stored frame is at tau0 as well.  Keep that time once
  // (MUSIC's frame, which starts from these fields): with both, every hydro
  // frame of the combined history sat one spacing too late.
  const int n_frames = pre_eq_ptr->get_ntau();
  const int per_frame = n_frames > 0 ? number_of_cells / n_frames : 0;
  int n_store = number_of_cells;
  pre_eq_frames_in_history_ = n_frames;
  if (n_frames > 1 && per_frame * n_frames == number_of_cells) {
    n_store = number_of_cells - per_frame;
    pre_eq_frames_in_history_ = n_frames - 1;
  } else if (number_of_cells > 0) {
    JSWARN << "pre-equilibrium history: " << number_of_cells << " cells in "
           << n_frames << " frames; its last frame is kept (and doubles "
           << "MUSIC's first)";
  }
  for (int i = 0; i < n_store; i++) {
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

  if (slim_bulk_info_) {
    PassSlimEvolutionHistoryToFramework(number_of_cells);
    music_hydro_ptr->clear_hydro_info_from_memory();
    return;
  }
  // the FluidCellInfo layout (and no slim buffer left from set_slim_bulk_info)
  bulk_info.SetDataInfo({});
  std::vector<float>().swap(bulk_info.data_vector);

  // Size the store once and fill it in parallel, instead of one heap-allocated
  // FluidCellInfo and one push_back per cell: a 0-10% Au+Au event has ~10^8
  // cells, and the growing vector's reallocations alone took ~3 s per event.
  // get_fluid_cell_with_index only reads MUSIC's store, so the cells are
  // independent, and each lands at the index the serial loop gave it.
  const std::size_t first = bulk_info.data.size();
  const std::size_t total = first + static_cast<std::size_t>(number_of_cells);
  // clear_up_evolution_data() keeps the capacity, so an event larger than every
  // earlier one would reallocate with the old buffer still resident: both at
  // once, ~13 GB at 0-10% Au+Au.  With nothing to keep, free the old one first.
  if (first == 0 && total > bulk_info.data.capacity())
    std::vector<FluidCellInfo>().swap(bulk_info.data);
  bulk_info.data.resize(total);
  FluidCellInfo *const out = bulk_info.data.data() + first;
#pragma omp parallel
  {
    fluidCell cell;
#pragma omp for schedule(static)
    for (int i = 0; i < number_of_cells; i++) {
      music_hydro_ptr->get_fluid_cell_with_index(i, &cell);
      FluidCellInfo &info = out[i];
      info.energy_density = cell.ed;
      info.entropy_density = cell.sd;
      info.temperature = cell.temperature;
      info.pressure = cell.pressure;
      info.vx = cell.vx;
      info.vy = cell.vy;
      info.vz = cell.vz;
      info.mu_B = 0.0;
      info.mu_C = 0.0;
      info.mu_S = 0.0;
      info.qgp_fraction = 0.0;
      for (int a = 0; a < 4; a++) {
        for (int b = 0; b < 4; b++) {
          info.pi[a][b] = cell.pi[a][b];
        }
      }
      info.bulk_Pi = cell.bulkPi;
    }
  }
  music_hydro_ptr->clear_hydro_info_from_memory();
}

// The slim copy: per cell the floats of EvolutionHistory::SlimDataInfo(), the
// same values the full copy's FluidCellInfo gets, so the fields jet energy loss
// reads interpolate to the same numbers.
void MpiMusic::PassSlimEvolutionHistoryToFramework(int number_of_cells) {
  const auto &names = EvolutionHistory::SlimDataInfo();
  const std::size_t width = names.size();
  std::vector<FluidCellInfo>().swap(bulk_info.data);  // no full copy left over
  bulk_info.SetDataInfo(names);
  const std::size_t total = width * static_cast<std::size_t>(number_of_cells);
  // As in the full copy: free a smaller buffer before allocating a larger one.
  if (total > bulk_info.data_vector.capacity())
    std::vector<float>().swap(bulk_info.data_vector);
  bulk_info.data_vector.resize(total);
  float *const out = bulk_info.data_vector.data();
#pragma omp parallel
  {
    fluidCell cell;
#pragma omp for schedule(static)
    for (int i = 0; i < number_of_cells; i++) {
      music_hydro_ptr->get_fluid_cell_with_index(i, &cell);
      float *const rec = out + width * static_cast<std::size_t>(i);
      // in the order of SlimDataInfo(): e, s, T, vx, vy, vz
      rec[0] = cell.ed;
      rec[1] = cell.sd;
      rec[2] = cell.temperature;
      rec[3] = cell.vx;
      rec[4] = cell.vy;
      rec[5] = cell.vz;
    }
  }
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
