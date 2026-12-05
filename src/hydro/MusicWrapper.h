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

#ifndef MUSICWRAPPER_H
#define MUSICWRAPPER_H

#include <map>
#include <memory>

#include "FluidDynamics.h"
#include "music.h"
#include "hydro_source_base.h"
#include "LiquefierBase.h"
#include "EtaMomentSolver.h"
#include "data_struct.h"
#include "JetScapeConstants.h"
#include "MakeUniqueHelper.h"
#include <string>
#include <vector>

using namespace Jetscape;

class HydroSourceJETSCAPE : public HydroSourceBase {
 private:
  std::weak_ptr<LiquefierBase> liquefier_ptr;
  std::weak_ptr<HadronicLiquefier> hadronic_liquefier_ptr;

  double dtau;

  // Per-step droplet pruning, see prepare_list_for_current_tau_frame().
  double pruning_step_ = 0.1;  // [fm]; the hydro dtau once set_hydro_dtau() ran
  std::shared_ptr<LiquefierBase> liquefier_step_;  // locked once per step
  // MUSIC's computational grid, for the liquefier to normalize each droplet
  // on the cells MUSIC samples it at (LiquefierBase::normalize_active_droplets)
  HydroGrid hydro_grid_;
  double last_tau_ = -1.0;  // the previous step's tau, to notice a new dtau
  // the weight of each droplet in its rapidity (a 2+1D moment leg; trivial:
  // every droplet whole), and whether its eta_c is the event's droplet mean
  DropletWeight droplet_weight_;
  bool eta_c_from_event_ = true;
  double eta_c_fixed_ = 0.0;
  DropletEtaStats eta_stats_;  // the droplets' at the last step
  // the second-moment solver of a 2+1D moment leg C (nullptr: none)
  std::shared_ptr<EtaMomentSolver> eta_moment_;
  // the cell centres MUSIC asks at, for the solver's eta-current source
  std::vector<double> grid_x_, grid_y_;
  const DropletWeight *weight_or_null() const {
    return droplet_weight_.trivial() ? nullptr : &droplet_weight_;
  }

 public:
  HydroSourceJETSCAPE() = default;
  ~HydroSourceJETSCAPE() {}

  // set the dtau of the hydro and if the hadronic source terms are present
  // add the value to the hadronic liquefier
  void set_hydro_dtau(double val) {
    dtau = val;
    pruning_step_ = val;
    if (!weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      hadronic_liquefier_ptr.lock()->set_hydro_dtau(dtau);
    }
  };

  void add_a_liquefier(std::shared_ptr<LiquefierBase> new_liquefier) {
    liquefier_ptr = new_liquefier;
    liquefier_step_.reset();
  }

  //! This instance receives each droplet times w(eta_d) (DropletWeight), u =
  //! eta_d - eta_c.  eta_c: the energy-weighted mean rapidity of the event's
  //! droplets at each step (from_event; they are all known when a two-stage
  //! jet leg runs), or eta_c_fixed.
  void set_droplet_weight(const DropletWeight &w, bool eta_c_from_event,
                          double eta_c_fixed = 0.0) {
    droplet_weight_ = w;
    eta_c_from_event_ = eta_c_from_event;
    eta_c_fixed_ = eta_c_fixed;
    droplet_weight_.eta_c = eta_c_from_event ? 0.0 : eta_c_fixed;
  }
  const DropletWeight &get_droplet_weight() const { return droplet_weight_; }
  bool get_eta_c_from_event() const { return eta_c_from_event_; }
  //! the droplets' rapidity statistics at the last step (n = 0: none yet)
  const DropletEtaStats &get_droplet_eta_stats() const { return eta_stats_; }

  //! The second-moment solver (EtaMomentSolver), advanced once per hydro
  //! step from prepare_list_for_current_tau_frame(); its source 2 Q (1, v) /
  //! tau^3 is added to this instance's jet source.  nullptr: none.
  void set_eta_moment_solver(std::shared_ptr<EtaMomentSolver> s) {
    eta_moment_ = std::move(s);
  }
  std::shared_ptr<EtaMomentSolver> get_eta_moment_solver() const {
    return eta_moment_;
  }
  //! The eta-current moment (tau J^eta)_1 of this event's droplets on the
  //! hydro grid at query time tau [GeV/fm^4], for the solver.
  void eta_current_on_grid(double tau, std::vector<double> &out) const {
    const auto &g = hydro_grid_;
    out.assign(static_cast<std::size_t>(g.nx) * g.ny, 0.0);
    std::shared_ptr<LiquefierBase> lq =
        liquefier_step_ ? liquefier_step_ : liquefier_ptr.lock();
    if (!lq || g.nx <= 0)
      return;
    std::vector<double> xs(g.nx), ys(g.ny), es(1, 0.0);
    for (int i = 0; i < g.nx; i++)
      xs[i] = g.x_min + i * g.dx;
    for (int i = 0; i < g.ny; i++)
      ys[i] = g.y_min + i * g.dy;
    DropletWeight w;
    w.eta_current = true;
    std::vector<int> cells;
    std::vector<Jetscape::real> jmu;
    lq->get_source_on_grid(tau, xs, ys, es, cells, jmu, &w);
    for (std::size_t k = 0; k < cells.size() / 3; k++)
      out[static_cast<std::size_t>(cells[3 * k]) * g.ny + cells[3 * k + 1]] +=
          jmu[4 * k + 3];
  }

  //! Called by MUSIC once per time step, before its Runge-Kutta substeps
  //! (query times tau and tau + dtau). A CausalLiquefier droplet deposits only
  //! in the step containing tau_drop + tau_delay, so the liquefier keeps just
  //! the droplets that can deposit at a query time in
  //! [tau - step, tau + 2 step]; the result is unchanged, because the others
  //! add exactly zero, and queries outside the window still see every droplet.
  //! Also locks the liquefier once per step instead of once per cell.
  //! Then normalizes the droplets that deposit within reach of this step on
  //! MUSIC's grid (set_hydro_grid()), so that each deposits exactly its
  //! four-momentum; the step's query times are tau and tau + dtau.
  //! MUSIC's step changed to dtau_new at tau (late_delta_tau): the pruning
  //! window, the hadronic liquefier's 1/dtau and the causal liquefier's
  //! 1/dtau follow it.  No `override`, so this also compiles against a
  //! MUSIC without the hook.
  void hydro_dtau_changed(const double dtau_new, const double /*tau*/) {
    set_hydro_dtau(dtau_new);
    last_tau_ = -1.0;  // the next step's tau is one new step away
    if (!weak_ptr_is_uninitialized(liquefier_ptr)) {
      liquefier_ptr.lock()->set_hydro_step(dtau_new);
    }
  }

  //! The step schedule, for the liquefier's deposition windows (set once,
  //! from the MUSIC settings; 0: constant step).
  void set_late_hydro_step(double dtau_late, double tau_switch) {
    if (!weak_ptr_is_uninitialized(liquefier_ptr)) {
      liquefier_ptr.lock()->set_late_hydro_step(dtau_late, tau_switch);
    }
  }

  void prepare_list_for_current_tau_frame(const double tau_local) {
    if (weak_ptr_is_uninitialized(liquefier_ptr))
      return;
    liquefier_step_ = liquefier_ptr.lock();
    if (liquefier_step_) {
      // MUSIC can change dtau during a run (beastMode 2): follow the steps
      if (last_tau_ > 0. && tau_local > last_tau_ &&
          std::abs((tau_local - last_tau_) - pruning_step_) >
              1e-6 * pruning_step_) {
        pruning_step_ = tau_local - last_tau_;
      }
      last_tau_ = tau_local;
      eta_stats_ = liquefier_step_->droplet_eta_stats();
      if (!droplet_weight_.trivial())
        droplet_weight_.eta_c =
            eta_c_from_event_ ? eta_stats_.eta_mean : eta_c_fixed_;
      liquefier_step_->prepare_active_droplets(tau_local - pruning_step_,
                                               tau_local + 2. * pruning_step_);
      if (hydro_grid_.valid()) {
        liquefier_step_->set_hydro_grid(hydro_grid_);
        liquefier_step_->normalize_active_droplets(tau_local, pruning_step_);
      }
    }
    if (eta_moment_)
      eta_moment_->advance(tau_local);
  }

  //! MUSIC's computational grid (cell centres -size/2 + i d); an invalid
  //! grid (e.g. boost-invariant, one eta cell) leaves the droplets as sampled.
  void set_hydro_grid(const HydroGrid &grid) {
    hydro_grid_ = grid;
    last_tau_ = -1.0;
  }
  const HydroGrid &get_hydro_grid() const { return hydro_grid_; }

  //! The liquefier's summary of this event's normalization ("" without one).
  std::string liquefier_normalization_summary() const {
    if (weak_ptr_is_uninitialized(liquefier_ptr))
      return "";
    auto lq = liquefier_ptr.lock();
    return lq ? lq->normalization_summary() : "";
  }

  //! Whether this source can be non-zero at the current step's query times
  //! (tau and tau + dtau), for MUSIC to skip evaluating it at steps where it
  //! cannot (MUSIC4GPU HydroSourceBase::has_active_sources_current_tau; no
  //! `override`, so this also compiles against a MUSIC without it).
  //! prepare_list_for_current_tau_frame(tau) keeps the droplets that can
  //! deposit at a query time in [tau - step, tau + 2 step], which holds both;
  //! with none kept, get_source() adds exactly zero there.  Anything else --
  //! a hadronic liquefier (not pruned), no prepared window -- stays true.
  bool has_active_sources_current_tau() const {
    if (!weak_ptr_is_uninitialized(hadronic_liquefier_ptr))
      return true;
    if (eta_moment_ && eta_moment_->q_max() > 0.0)
      return true;  // the solver's source
    if (weak_ptr_is_uninitialized(liquefier_ptr))
      return false;
    if (!liquefier_step_ || !liquefier_step_->active_droplets_prepared()) {
      return true;
    }
    return liquefier_step_->get_number_of_active_droplets() > 0;
  }

  void add_a_hadronic_liquefier(
      std::shared_ptr<HadronicLiquefier> new_liquefier) {
    hadronic_liquefier_ptr = new_liquefier;
  }

  int get_number_of_sources() const {
    int num_sources = 0;
    if (weak_ptr_is_uninitialized(liquefier_ptr)) {
      num_sources += 0;
    } else {
      num_sources += (liquefier_ptr.lock()->get_dropletlist_size());
    }

    if (weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      num_sources += 0;
    } else {
      num_sources += (hadronic_liquefier_ptr.lock()->get_dropletlist_size());
    }
    return num_sources;
  }

  double get_total_E_of_sources() const {
    double total_E = 0.0;
    if (weak_ptr_is_uninitialized(liquefier_ptr)) {
      total_E += 0.0;
    } else {
      total_E += (liquefier_ptr.lock()->get_dropletlist_total_energy());
    }

    if (weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      total_E += 0.0;
    } else {
      total_E +=
          (hadronic_liquefier_ptr.lock()->get_dropletlist_total_energy());
    }
    return total_E;
  }

  double get_net_baryon_number_of_sources() const {
    double net_baryon_number = 0.0;
    if (weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      net_baryon_number += 0.0;
    } else {
      net_baryon_number +=
          (hadronic_liquefier_ptr.lock()->get_dropletlist_net_baryon_number());
    }
    return net_baryon_number;
  }

  double get_net_electric_charge_of_sources() const {
    double net_electric_charge = 0.0;
    if (weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      net_electric_charge += 0.0;
    } else {
      net_electric_charge += (hadronic_liquefier_ptr.lock()
                                  ->get_dropletlist_net_electric_charge());
    }
    return net_electric_charge;
  }

  double get_net_strangeness_of_sources() const {
    double net_strangeness = 0.0;
    if (weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      net_strangeness += 0.0;
    } else {
      net_strangeness +=
          (hadronic_liquefier_ptr.lock()->get_dropletlist_net_strangeness());
    }
    return net_strangeness;
  }

  //! this function returns the energy source term J^\mu at a given point
  //! (tau, x, y, eta_s)
  void get_hydro_energy_source(const double tau, const double x, const double y,
                               const double eta_s, const FlowVec &u_mu,
                               EnergyFlowVec &j_mu) const {
    j_mu = {0.0};
    if (!weak_ptr_is_uninitialized(liquefier_ptr)) {
      std::array<Jetscape::real, 4> jmu_tmp = {0.0};
      if (liquefier_step_) {
        liquefier_step_->get_source(tau, x, y, eta_s, jmu_tmp,
                                    weight_or_null());
      } else {
        liquefier_ptr.lock()->get_source(tau, x, y, eta_s, jmu_tmp,
                                         weight_or_null());
      }
      for (int i = 0; i < 4; i++) {
        j_mu[i] =
            jmu_tmp[i] / hbarC;  // convert the unit from GeV/fm^4 to 1/fm^5
      }
    }
    if (eta_moment_) {
      const auto &g = eta_moment_->grid();
      const long ix = std::lround((x - g.x_min) / g.dx);
      const long iy = std::lround((y - g.y_min) / g.dy);
      double jt, jx, jy;
      if (ix >= 0 && ix < g.nx && iy >= 0 && iy < g.ny &&
          eta_moment_->source(static_cast<int>(ix), static_cast<int>(iy), jt,
                              jx, jy)) {
        j_mu[0] += jt / hbarC;
        j_mu[1] += jx / hbarC;
        j_mu[2] += jy / hbarC;
      }
    }

    if (!weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      std::array<double, 4> jmu_tmp = {0.0};
      hadronic_liquefier_ptr.lock()->get_source_energy(tau, x, y, eta_s,
                                                       jmu_tmp);
      for (int i = 0; i < 4; i++) {
        // convert the unit from GeV/fm^4 to 1/fm^5
        j_mu[i] += jmu_tmp[i] / hbarC / dtau;
      }
    }
  }

  //! The energy source of every cell of MUSIC's grid at one query time
  //! (MUSIC4GPU HydroSourceBase::get_hydro_energy_source_on_grid; no
  //! `override`, so this also compiles against a MUSIC without it).  Each
  //! droplet is evaluated on the cells inside its light cone only
  //! (LiquefierBase::get_source_on_grid), not at every cell of the grid; the
  //! values are those of get_hydro_energy_source(), bit for bit.  cells:
  //! (ix, iy, ieta) per cell with a non-zero source, j_mu: its four
  //! components; all other cells are exactly zero.  Returns false -- MUSIC
  //! then asks cell by cell -- with a hadronic liquefier, which has charge
  //! sources and no grid version.
  bool get_hydro_energy_source_on_grid(const double tau,
                                       const std::vector<double> &x,
                                       const std::vector<double> &y,
                                       const std::vector<double> &eta_s,
                                       std::vector<int> &cells,
                                       std::vector<double> &j_mu) const {
    cells.clear();
    j_mu.clear();
    if (!weak_ptr_is_uninitialized(hadronic_liquefier_ptr))
      return false;
    if (weak_ptr_is_uninitialized(liquefier_ptr))
      return true;  // no source
    std::vector<Jetscape::real> jmu_tmp;
    if (liquefier_step_) {
      liquefier_step_->get_source_on_grid(tau, x, y, eta_s, cells, jmu_tmp,
                                          weight_or_null());
    } else {
      liquefier_ptr.lock()->get_source_on_grid(tau, x, y, eta_s, cells, jmu_tmp,
                                               weight_or_null());
    }
    j_mu.resize(jmu_tmp.size());
    for (std::size_t i = 0; i < jmu_tmp.size(); i++) {
      j_mu[i] = jmu_tmp[i] / hbarC;  // from GeV/fm^4 to 1/fm^5
    }
    if (eta_moment_ && eta_moment_->q_max() > 0.0) {
      // the solver's cells (the grid's, eta index 0), merged with the
      // droplets': every cell once
      const auto &g = eta_moment_->grid();
      std::vector<int> where(static_cast<std::size_t>(g.nx) * g.ny, -1);
      for (std::size_t k = 0; k < cells.size() / 3; k++)
        where[static_cast<std::size_t>(cells[3 * k]) * g.ny +
              cells[3 * k + 1]] = static_cast<int>(k);
      for (int ix = 0; ix < g.nx; ix++) {
        for (int iy = 0; iy < g.ny; iy++) {
          double jt, jx, jy;
          if (!eta_moment_->source(ix, iy, jt, jx, jy))
            continue;
          const std::size_t c = static_cast<std::size_t>(ix) * g.ny + iy;
          int k = where[c];
          if (k < 0) {
            k = static_cast<int>(cells.size() / 3);
            cells.insert(cells.end(), {ix, iy, 0});
            j_mu.insert(j_mu.end(), {0.0, 0.0, 0.0, 0.0});
          }
          j_mu[4 * k + 0] += jt / hbarC;
          j_mu[4 * k + 1] += jx / hbarC;
          j_mu[4 * k + 2] += jy / hbarC;
        }
      }
    }
    return true;
  }

  //! these functions return the B, Q, S density source terms at a given point
  //! (tau, x, y, eta_s)
  double get_hydro_rhob_source(const double tau, const double x, const double y,
                               const double eta_s, const FlowVec &u_mu) const {
    if (weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      return 0.0;
    }
    return hadronic_liquefier_ptr.lock()->get_source_rhob(tau, x, y, eta_s) /
           dtau;
  }

  double get_hydro_rhoq_source(const double tau, const double x, const double y,
                               const double eta_s, const FlowVec &u_mu) const {
    if (weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      return 0.0;
    }
    return hadronic_liquefier_ptr.lock()->get_source_rhoq(tau, x, y, eta_s) /
           dtau;
  }

  double get_hydro_rhos_source(const double tau, const double x, const double y,
                               const double eta_s, const FlowVec &u_mu) const {
    if (weak_ptr_is_uninitialized(hadronic_liquefier_ptr)) {
      return 0.0;
    }
    return hadronic_liquefier_ptr.lock()->get_source_rhos(tau, x, y, eta_s) /
           dtau;
  }
};

//! this is wrapper class for MUSIC so that it can be used as a external
//! library for the JETSCAPE integrated framework
class MpiMusic : public FluidDynamics {
 private:
  // music4gpu late_delta_tau / late_tau_switch (0: constant step)
  double late_delta_tau_ = 0.;
  double late_tau_switch_ = 0.;
  // int mode;            //!< records running mode
  std::unique_ptr<MUSIC> music_hydro_ptr;

  Jetscape::real freezeout_temperature;  //!< [GeV]
  int doCooperFrye;                      //!< flag to run Cooper-Frye freeze-out
                                         //!< for soft particles

  int flag_preEq_output_evo_to_memory;
  int flag_output_evo_to_file;
  int flag_output_evo_to_memory;
  int flag_surface_in_memory;
  bool flag_ensure_MusicWrapper_output;
  bool has_source_terms;
  std::shared_ptr<HydroSourceJETSCAPE> hydro_source_terms_ptr;

  int initialProfile_;
  //! Pre-equilibrium frames put into the combined history (its last one, at
  //! MUSIC's tau0, is left out: MUSIC stores a frame there too).
  int pre_eq_frames_in_history_ = 0;
  //! The last check of a pre-equilibrium + hydro history (SetHydroGridInfo).
  std::map<std::string, double> history_info_;

  // Allows the registration of the module so that it is available to be
  // used by the Jetscape framework.
  static RegisterJetScapeModule<MpiMusic> reg;

 public:
  MpiMusic();
  ~MpiMusic();

  void CalculateTime();
  void ExecTime();

  void InitializeHydro(Parameter parameter_list);
  int InitializeHydroEnergyProfile();

  void EvolveHydro();
  void EvolveHydroUpto(const double tauEnd);

  void GetHydroInfo(Jetscape::real t, Jetscape::real x, Jetscape::real y,
                    Jetscape::real z,
                    std::unique_ptr<FluidCellInfo> &fluid_cell_info_ptr);

  void GetHydroInfo_JETSCAPE(
      Jetscape::real t, Jetscape::real x, Jetscape::real y, Jetscape::real z,
      std::unique_ptr<FluidCellInfo> &fluid_cell_info_ptr);
  void GetHydroInfo_MUSIC(Jetscape::real t, Jetscape::real x, Jetscape::real y,
                          Jetscape::real z,
                          std::unique_ptr<FluidCellInfo> &fluid_cell_info_ptr);

  void SetPreEqGridInfo();
  //! with_history false: MUSIC's own tau axis only, no combined
  //! pre-equilibrium + hydro history (a leg that keeps its native store)
  void SetHydroGridInfo(bool with_history = true);

  void PassPreEqEvolutionHistoryToFramework();
  void PassHydroEvolutionHistoryToFramework();
  //! per event (JSINFO): the energy loss's start time and where the stored medium begins
  void LogEnergyLossStartTime();
  void PassHydroSurfaceToFramework();

  void add_a_liquefier(std::shared_ptr<LiquefierBase> new_liquefier) {
    liquefier_ptr = new_liquefier;
    hydro_source_terms_ptr->add_a_liquefier(liquefier_ptr.lock());
  }

  void add_a_hadronic_liquefier(
      std::shared_ptr<HadronicLiquefier> new_liquefier) {
    hadronic_liquefier_ptr = new_liquefier;
    hydro_source_terms_ptr->add_a_hadronic_liquefier(
        hadronic_liquefier_ptr.lock());
  }

  void GetHyperSurface(Jetscape::real T_cut,
                       SurfaceCellInfo *surface_list_ptr){};
  void collect_freeze_out_surface();
  void PassSlimEvolutionHistoryToFramework(int number_of_cells);

  // ── Python-interop: preserve bulk_info across ClearTasks() ─────────────────
  // When set to true, Clear() skips clear_up_evolution_data() so that
  // bulk_info.data survives the end-of-event cleanup and can be inspected from
  // Python after Exec() returns.
  void set_preserve_bulk_info(bool v) { preserve_bulk_info_ = v; }
  bool get_preserve_bulk_info() const { return preserve_bulk_info_; }

  // ── Fast hydro-only ROOT dump support (used by FastRootBulkWriter)
  // ────────── When dump_hydro_only is set, EvolveHydro keeps MUSIC's native
  // in-memory evolution store and skips building the framework AoS
  // (bulk_info.data).
  bool get_dump_hydro_only() const { return dump_hydro_only_; }
  void set_dump_hydro_only(bool v) { dump_hydro_only_ = v; }

  // Skip exporting MUSIC's freeze-out surface to the framework (and the
  // surface*.dat file collection). MUSIC still finds the surface internally —
  // it is the hydro stop condition — but in a hydro-only dump nothing consumes
  // the exported surface, so the hand-off is wasted work. See <skip_surface>.
  bool get_skip_surface() const { return skip_surface_; }
  void set_skip_surface(bool v) { skip_surface_ = v; }

  // Hand the evolution to the framework as a slim copy: only the fields jet
  // energy loss and the liquefier read (EvolutionHistory::SlimDataInfo(): e, s,
  // T, vx, vy, vz; 24 instead of 112 bytes per cell). P, pi^{mu nu}, Pi, the
  // mu's and qgp_fraction then read back as zero. See <slim_bulk_info>.
  bool get_slim_bulk_info() const { return slim_bulk_info_; }
  void set_slim_bulk_info(bool v) { slim_bulk_info_ = v; }

  // Build MUSIC's freeze-out surface (1) or not (0). Without a surface MUSIC
  // stops on the equivalent max(e) < e_fo test (same stop step; music4gpu
  // only, CPU MUSIC ignores the setting and always builds it). Read from the
  // first <Hydro><MUSIC> block for every instance and overridden by the same
  // tag in the instance's own block; the setter overrides both and applies
  // from the next evolution on. See <freeze_out_surface>.
  bool get_freeze_out_surface() const { return freeze_out_surface_ != 0; }
  void set_freeze_out_surface(bool v) { freeze_out_surface_ = v ? 1 : 0; }

  // Store the evolution frames in MUSIC's in-memory store (default) or not.
  // false: music4gpu keeps the store's grid and tau bookkeeping (get_ntau,
  // bulk_info's grid) but packs and stores no cells, for an instance whose
  // evolution nobody reads (the jet leg of a particlize-only two-stage run).
  // Applies from the next evolution on; only with output_evolution_to_memory,
  // and CPU MUSIC ignores it. Read from <store_evolution> like
  // <dump_hydro_only> and <skip_surface>: the first <Hydro><MUSIC> block for
  // every instance, overridden by the same tag in the instance's own block.
  bool get_store_evolution() const { return store_evolution_; }
  void set_store_evolution(bool v) { store_evolution_ = v; }

  // The jet leg starting from the background's state (music4gpu; js-contrib
  // docs/Plans/PLAN_music2_restart.md).  set_checkpoint_tau: every evolution
  // of this instance keeps a checkpoint of its state at the last freeze-out
  // step whose RK step ends by tau [fm/c] (0: off).  set_restart_from: every
  // evolution of this instance starts from that instance's latest checkpoint
  // when it fits -- same parameters, initial arena and initial-state source,
  // and no droplet before its step -- and from tau0 otherwise; the output is
  // the same either way.  MUSIC_RESTART_VERIFY=1 runs from tau0 and compares
  // the state with the checkpoint at its step.  CPU MUSIC: no effect.
  // From XML: <restart_from> (an instance id) in the jet leg's own block; the
  // instance named there keeps a checkpoint at <checkpoint_tau> of its own
  // block, by default at <Liquefier><CausalLiquefier><tau_delay>.  The
  // setters override the XML.  A time at tau_delay, or less than the jet
  // source's deposit half width before it, is moved that half width before
  // tau_delay (CheckpointTauForMusic), where a droplet made at the hard
  // vertex does not refuse the checkpoint.
  void set_checkpoint_tau(double tau) { checkpoint_tau_ = tau; }
  double get_checkpoint_tau() const { return checkpoint_tau_; }
  void set_restart_from(MpiMusic *bg) {
    restart_from_ = bg;
    restart_from_id_.clear();
  }
  MpiMusic *get_restart_from() const { return restart_from_; }

  // The 2+1D moment legs: this instance's jet source weights each droplet by
  // a power of eta_d - eta_c (DropletWeight::parse: "1", "eta+", "eta-",
  // "eta2", ...); eta_c "event" (the energy-weighted mean rapidity of the
  // event's droplets) or a number.  From XML: <droplet_weight> and
  // <droplet_weight_eta_c> in the instance's own <Hydro><MUSIC> block.
  // Returns false (and changes nothing) for a name parse() does not know.
  bool set_droplet_weight(const std::string &name,
                          const std::string &eta_c = "event",
                          bool kernel_moments = true);
  std::string get_droplet_weight() const {
    return hydro_source_terms_ptr->get_droplet_weight().name();
  }
  //! the eta_c of the last step ("event": the droplets' mean then)
  double get_droplet_weight_eta_c() const {
    return hydro_source_terms_ptr->get_droplet_weight().eta_c;
  }
  //! the droplets' energy-weighted rapidity statistics at this instance's
  //! last step: (n, sum E, mean eta_d, var eta_d)
  //! The second-moment solver (2+1D moment leg C): leg A's and the
  //! background's ids ("" for none); per evolution it reads their stored
  //! evolution (leg A needs store_evolution 1).  Its status after the run:
  //! (steps, max |Q|, sum Q dx dy).
  void set_eta_moment_solver(const std::string &leg_a,
                             const std::string &background) {
    eta_moment_leg_id_ = leg_a;
    eta_moment_bg_id_ = background;
  }
  std::array<double, 3> get_eta_moment_status() const {
    auto s = hydro_source_terms_ptr->get_eta_moment_solver();
    if (!s)
      return {0.0, 0.0, 0.0};
    return {static_cast<double>(s->steps()), s->q_max(), s->q_total()};
  }
  std::array<double, 4> get_droplet_eta_stats() const {
    const auto &st = hydro_source_terms_ptr->get_droplet_eta_stats();
    return {static_cast<double>(st.n), st.sum_e, st.eta_mean, st.eta_var};
  }
  // what the last evolution did with set_restart_from ("" if not set)
  const std::string &get_restart_status() const { return restart_status_; }

  // True if the last evolution stopped because the freeze-out surface
  // reached the transverse grid boundary (MUSIC's reRunHydro): the stored
  // evolution is then truncated. Reset at the start of every evolution.
  bool get_hit_grid_boundary() const { return hit_grid_boundary_; }
  //! The combined (pre-equilibrium + hydro) history of the last run, when the
  //! pre-equilibrium evolution is kept in memory: tau_min, dtau, ntau, tau_last
  //! (its last frame), pre_eq_frames, music_tau0, music_dtau, music_last (MUSIC's
  //! last stored frame) and consistent (1: the history ends at MUSIC's last
  //! frame).  Empty for a hydro-only history.
  std::map<std::string, double> get_history_info() const { return history_info_; }

  // Thin pass-throughs to MUSIC's native in-memory store (music_hydro_ptr is
  // private, so the writer reaches it through these). music_hydro_ptr is only
  // created in InitializeHydro(), so guard against calls before that (Python).
  int get_number_of_fluid_cells() {
    return music_hydro_ptr ? music_hydro_ptr->get_number_of_fluid_cells() : 0;
  }
  void clear_hydro_info_from_memory() {
    if (music_hydro_ptr)
      music_hydro_ptr->clear_hydro_info_from_memory();
  }

  // Fill a caller-owned FluidCellInfo straight from MUSIC's native store at
  // flat index idx (tau-major x,y,eta order, same as
  // EvolutionHistory::CellIndex). Reuses MUSIC's u^mu->v conversion + hbarc
  // scaling so values match the ordinary framework path exactly.
  void get_native_fluid_cell(int idx, Jetscape::FluidCellInfo &out) {
    fluidCell fc;
    music_hydro_ptr->get_fluid_cell_with_index(idx, &fc);
    out.energy_density = fc.ed;
    out.entropy_density = fc.sd;
    out.temperature = fc.temperature;
    out.pressure = fc.pressure;
    out.vx = fc.vx;
    out.vy = fc.vy;
    out.vz = fc.vz;
    out.mu_B = 0.0;
    out.mu_C = 0.0;
    out.mu_S = 0.0;
    out.qgp_fraction = 0.0;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++)
        out.pi[i][j] = fc.pi[i][j];
    out.bulk_Pi = fc.bulkPi;
  }

  //! Overrides FluidDynamics::Clear() to honour preserve_bulk_info_.
  void Clear();

  bool update_music_input_parameter(const std::string &filename,
                                    const std::string &key, int new_value);

  // Override the SetHydroStartTime function to set the initial time for MUSIC
  void SetHydroStartTime(double tau0) {
    VERBOSE(3) << "Setting hydro start time in MpiMusic to " << tau0;
    FluidDynamics::SetHydroStartTime(tau0);
    if (music_hydro_ptr) {
      VERBOSE(3) << "Setting Initial_time_tau_0 in MUSIC to " << tau0;
      music_hydro_ptr->set_parameter("Initial_time_tau_0", tau0);
    }
  }

 private:
  bool preserve_bulk_info_ = false;
  // Fast hydro-only ROOT dump (see set_dump_hydro_only); read from
  // <Hydro><MUSIC><dump_hydro_only> in MpiMusic::InitializeHydro.
  bool dump_hydro_only_ = false;
  // Skip the freeze-out surface hand-off / file collection (see
  // set_skip_surface); read from <Hydro><MUSIC><skip_surface>.
  bool skip_surface_ = false;
  bool slim_bulk_info_ = false;
  bool hit_grid_boundary_ = false;
  int freeze_out_surface_ = 1;
  int reported_freeze_out_surface_ = -1;
  bool store_evolution_ = true;
  double checkpoint_tau_ = 0.;
  // <Liquefier><CausalLiquefier>'s <tau_delay> and <dtau> (0 without one),
  // and the checkpoint time last handed to MUSIC (reported when it changes)
  double liquefier_tau_delay_ = 0.;
  double liquefier_dtau_ = 0.;
  double reported_checkpoint_tau_ = -1.;
  MpiMusic *restart_from_ = nullptr;
  // <restart_from> until it is resolved at the first evolution
  std::string restart_from_id_;
  std::string restart_status_;
  tinyxml2::XMLElement *OwnMusicBlockElement(const char *tag) const;
  int ReadOwnMusicBlockInt(const char *tag) const;
  void ReadRestartSettings();
  void ReadDropletWeight();
  // <eta_moment_leg> / <eta_moment_background>: the second-moment solver's
  // leg A and background ("" none), set up per evolution
  std::string eta_moment_leg_id_, eta_moment_bg_id_;
  void SetUpEtaMomentSolver();
  double CheckpointTauForMusic();
  void ResolveRestartFrom();
  void ApplyFreezeOutSurface();
  void WarnIfGridBoundaryHit();
};

#endif  // MUSICWRAPPER_H
