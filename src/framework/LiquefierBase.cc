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
#include "LiquefierBase.h"
#include "JetScapeXML.h"
#include <math.h>
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace Jetscape {

LiquefierBase::LiquefierBase()
    : hydro_source_abs_err(1e-10),
      e_mom_rel_tol(5e-2),
      drop_stat(-11),
      miss_stat(-13),
      neg_stat(-17) {
  GetHydroCellSignalConnected = false;
}

// Whether (tau, x, y, eta) is in the future light cone of the droplet; the
// same check get_source() makes before calling smearing_kernel().
bool LiquefierBase::in_light_cone(Jetscape::real tau, Jetscape::real x,
                                  Jetscape::real y, Jetscape::real eta,
                                  const Droplet &drop_i) const {
  const auto x_drop = drop_i.get_xmu();
  // 2D (boost invariant): the cell stands for every eta_s, the droplet's own
  // included, where its light cone is widest
  const double ch = hydro_grid_.boost_invariant ? 1.0 : cosh(eta - x_drop[3]);
  double ds2 = tau * tau + x_drop[0] * x_drop[0] - 2.0 * tau * x_drop[0] * ch -
               (x - x_drop[1]) * (x - x_drop[1]) -
               (y - x_drop[2]) * (y - x_drop[2]);
  return tau >= x_drop[0] && ds2 >= 0.0;
}

bool LiquefierBase::point_deposit_cell(const PointDeposit &pd, Jetscape::real x,
                                       Jetscape::real y,
                                       Jetscape::real eta) const {
  const auto &g = hydro_grid_;
  return std::abs(x - pd.x) < 0.5 * g.dx && std::abs(y - pd.y) < 0.5 * g.dy &&
         (g.boost_invariant || std::abs(eta - pd.eta) < 0.5 * g.deta);
}

void LiquefierBase::point_deposit_source(const PointDeposit &pd, double w_drop,
                                         double out[4]) const {
  // p in tau-eta components, per unit tau dtau dx dy deta: the hydro adds
  // tau dtau dV J^mu at this query time, i.e. exactly the droplet's p^mu.  In
  // 2D pd.eta is the droplet's rapidity, deta = 1 (per unit eta_s), J^eta 0.
  const auto &g = hydro_grid_;
  const auto p = dropletlist[pd.idx].get_pmu();
  const double ch = cosh(pd.eta), sh = sinh(pd.eta);
  double w = 1.0 / (pd.tau_q * pd.dtau * g.dx * g.dy * g.deta);
  if (w_drop != 1.0)
    w *= w_drop;
  out[0] = w * (p[0] * ch - p[3] * sh);
  out[1] = w * p[1];
  out[2] = w * p[2];
  out[3] = g.boost_invariant ? 0.0 : w * (p[3] * ch - p[0] * sh);
}

DropletEtaStats LiquefierBase::droplet_eta_stats() const {
  DropletEtaStats st;
  double se = 0., sez = 0., sez2 = 0.;
  for (const auto &d : dropletlist) {
    const double e = d.get_pmu()[0];
    if (!(e > 0.0))
      continue;
    double eta = d.get_xmu()[3];
    if (!std::isfinite(eta))
      eta = 0.0;
    st.n++;
    se += e;
    sez += e * eta;
    sez2 += e * eta * eta;
  }
  st.sum_e = se;
  if (se > 0.0) {
    st.eta_mean = sez / se;
    st.eta_var = std::max(0.0, sez2 / se - st.eta_mean * st.eta_mean);
  }
  return st;
}

void LiquefierBase::get_source(Jetscape::real tau, Jetscape::real x,
                               Jetscape::real y, Jetscape::real eta,
                               std::array<Jetscape::real, 4> &jmu,
                               const DropletWeight *weight) const {
  jmu = {0.0, 0.0, 0.0, 0.0};
  const bool weighted = weight != nullptr && !weight->trivial();
  // the exact moments: the weight enters the kernel (no factor w(eta_d) here)
  const bool by_kernel = weighted && weight->needs_kernel();
  // Inside a prepared window only the droplets that can contribute there are
  // visited, in their original order; the others would add exactly zero.
  const bool pruned = (tau >= active_tau_lo_ && tau <= active_tau_hi_);
  const std::size_t n_loop =
      pruned ? active_droplets_.size() : dropletlist.size();
  for (std::size_t k = 0; k < n_loop; k++) {
    const std::size_t idx = pruned ? active_droplets_[k] : k;
    const auto &drop_i = dropletlist[idx];
    double norm = droplet_norm_[idx];
    if (norm == 0.0)
      continue;  // deposited as a point (below) or lost off the grid
    if (weighted && !by_kernel) {
      const double w = (*weight)(drop_i.get_xmu()[3]);
      if (w == 0.0)
        continue;
      norm *= w;
    }
    if (in_light_cone(tau, x, y, eta, drop_i)) {
      std::array<Jetscape::real, 4> jmu_i = {0.0, 0.0, 0.0, 0.0};
      if (by_kernel)
        smearing_kernel_weighted(tau, x, y, eta, drop_i, *weight, jmu_i);
      else
        smearing_kernel(tau, x, y, eta, drop_i, jmu_i);
      if (norm == 1.0) {  // not normalized: bit-identical to before
        for (int i = 0; i < 4; i++)
          jmu[i] += jmu_i[i];
      } else {
        for (int i = 0; i < 4; i++)
          jmu[i] += static_cast<Jetscape::real>(norm * jmu_i[i]);
      }
    }
  }
  if (point_deposits_.empty())
    return;
  for (const auto &pd : point_deposits_) {
    if (std::abs(tau - pd.tau_q) < 0.5 * pd.dtau &&
        point_deposit_cell(pd, x, y, eta)) {
      // a point has no width: the weight alone (no J^eta moment)
      const double w = !weighted ? 1.0
                       : weight->eta_current
                           ? 0.0
                           : (*weight)(dropletlist[pd.idx].get_xmu()[3]);
      if (w == 0.0)
        continue;
      double o[4];
      point_deposit_source(pd, w, o);
      for (int i = 0; i < 4; i++)
        jmu[i] += static_cast<Jetscape::real>(o[i]);
    }
  }
}

//! If vertex does not conserve energy and momentum,
//! a p_missing will be added to the pOut list
void LiquefierBase::check_energy_momentum_conservation(
    const std::vector<Parton> &pIn, std::vector<Parton> &pOut) {
  FourVector p_init(0., 0., 0., 0.);
  for (const auto &iparton : pIn) {
    auto temp = iparton.p_in();
    if (iparton.pstat() == -1) {
      p_init -= temp;
    } else {
      p_init += temp;
    }
  }

  FourVector p_final(0., 0., 0., 0.);
  FourVector x_final(0., 0., 0., 0.);
  for (const auto &iparton : pOut) {
    auto temp = iparton.p_in();
    if (iparton.pstat() == -1) {
      p_final -= temp;
    } else {
      p_final += temp;
    }
    x_final = iparton.x_in();
  }

  FourVector p_missing = p_init;
  p_missing -= p_final;
  if (std::abs(p_missing.t()) > hydro_source_abs_err ||
      std::abs(p_missing.x()) > hydro_source_abs_err ||
      std::abs(p_missing.y()) > hydro_source_abs_err ||
      std::abs(p_missing.z()) > hydro_source_abs_err) {
    // Energy-loss kinematics (on-shell E recomputed from p, soft partons cut)
    // miss by far more than 1e-10 GeV, so warn only above e_mom_rel_tol.
    const double dmax =
        std::max({std::abs(p_missing.t()), std::abs(p_missing.x()),
                  std::abs(p_missing.y()), std::abs(p_missing.z())});
    if (dmax > e_mom_rel_tol * std::abs(p_init.t())) {
      JSWARN << "A vertex does not conserve energy momentum!";
      JSWARN << "E = " << p_missing.t() << " GeV, px = " << p_missing.x()
             << " GeV, py = " << p_missing.y() << " GeV, pz = " << p_missing.z()
             << " GeV (E_in = " << p_init.t() << " GeV).";
    }
    Parton parton_miss(0, 21, miss_stat, p_missing, x_final);
    pOut.push_back(parton_miss);
  }
}

void LiquefierBase::filter_partons(std::vector<Parton> &pOut) {
  // threshold_energy_switch = 1, use e_threshold
  // threshold_energy_switch = 0, use |e_threshold|*T
  // locals, not the members: showers running in parallel call this at once
  const int threshold_energy_switch = JetScapeXML::Instance()->GetElementInt(
      {"Liquefier", "threshold_energy_switch"});
  if (threshold_energy_switch != 0 && threshold_energy_switch != 1) {
    JSWARN << "threshold_energy_switch should be 0 or 1, but it is "
           << threshold_energy_switch;
    exit(1);
  }
  const double e_threshold = JetScapeXML::Instance()->GetElementDouble(
      {"Liquefier", "e_threshold"});  // GeV

  for (auto &iparton : pOut) {
    if (iparton.pstat() == miss_stat)
      continue;

    // ignore photons and leptons
    if (iparton.isNonParton(iparton.pid()))
      continue;

    // ignore heavy quarks
    if (std::abs(iparton.pid()) == 4 || std::abs(iparton.pid()) == 5)
      continue;

    if (iparton.pstat() == -1) {
      // remove negative particles from parton list
      // iparton.set_stat(drop_stat);
      iparton.set_stat(neg_stat);
      continue;
    }

    // for positive particles, including jet partons and recoil partons
    auto tLoc = iparton.x_in().t();
    auto xLoc = iparton.x_in().x();
    auto yLoc = iparton.x_in().y();
    auto zLoc = iparton.x_in().z();
    std::unique_ptr<FluidCellInfo> check_fluid_info_ptr;
    GetHydroCellSignal(tLoc, xLoc, yLoc, zLoc, check_fluid_info_ptr);
    auto vxLoc = check_fluid_info_ptr->vx;
    auto vyLoc = check_fluid_info_ptr->vy;
    auto vzLoc = check_fluid_info_ptr->vz;
    auto beta2 = vxLoc * vxLoc + vyLoc * vyLoc + vzLoc * vzLoc;
    auto gamma = 1.0 / sqrt(1.0 - beta2);
    auto E_boosted = gamma * (iparton.e() - iparton.p(1) * vxLoc -
                              iparton.p(2) * vyLoc - iparton.p(3) * vzLoc);
    if (threshold_energy_switch) {
      // drop partons with energy smaller than e_threshold
      // (in the local rest frame) from parton list
      if (E_boosted < e_threshold) {
        iparton.set_stat(drop_stat);
        continue;
      }
    } else {
      // drop partons with energy smaller than |e_threshold|*T
      // (in the local rest frame) from parton list
      auto tempLoc = check_fluid_info_ptr->temperature;
      if (E_boosted < std::abs(e_threshold) * tempLoc) {
        iparton.set_stat(drop_stat);
        continue;
      }
    }
  }
}

void LiquefierBase::add_hydro_sources(std::vector<Parton> &pIn,
                                      std::vector<Parton> &pOut,
                                      std::vector<Droplet> *sink) {
  if (pOut.size() == 0) {
    // the process is freestreaming, ignore
    filter_partons(pIn);
    return;
  }
  check_energy_momentum_conservation(pIn, pOut);
  filter_partons(pOut);

  FourVector p_final;
  FourVector p_init;
  FourVector x_final;
  FourVector x_init;
  // cout << "debug, mid ......." << pOut.size() << endl;
  //  use energy conservation to deterime the source term
  const auto weight_init = 1.0;
  for (const auto &iparton : pIn) {
    auto temp = iparton.p_in();
    p_init += temp;
    x_init = iparton.x_in();
  }

  auto weight_final = 0.0;
  for (const auto &iparton : pOut) {
    if (iparton.pstat() == drop_stat)
      continue;
    if (iparton.pstat() == miss_stat)
      continue;
    if (iparton.pstat() == neg_stat)
      continue;
    auto temp = iparton.p_in();
    p_final += temp;
    x_final = iparton.x_in();
    weight_final = 1.0;
  }

  if (std::abs(p_init.t() - p_final.t()) / p_init.t() > hydro_source_abs_err ||
      std::abs(p_init.x() - p_final.x()) / p_init.t() > hydro_source_abs_err ||
      std::abs(p_init.y() - p_final.y()) / p_init.t() > hydro_source_abs_err ||
      std::abs(p_init.z() - p_final.z()) / p_init.t() > hydro_source_abs_err) {
    auto droplet_t = ((x_final.t() * weight_final + x_init.t() * weight_init) /
                      (weight_final + weight_init));
    auto droplet_x = ((x_final.x() * weight_final + x_init.x() * weight_init) /
                      (weight_final + weight_init));
    auto droplet_y = ((x_final.y() * weight_final + x_init.y() * weight_init) /
                      (weight_final + weight_init));
    auto droplet_z = ((x_final.z() * weight_final + x_init.z() * weight_init) /
                      (weight_final + weight_init));

    auto droplet_tau = sqrt(droplet_t * droplet_t - droplet_z * droplet_z);
    auto droplet_eta =
        (0.5 * log((droplet_t + droplet_z) / (droplet_t - droplet_z)));
    // A droplet at the hard vertex (t = z = 0) has eta = 0/0: NaN, which makes
    // every kernel value NaN, so the droplet never deposits.  At tau = 0 any
    // finite eta is the same point; use 0.
    if (!(droplet_tau > 0.0)) {
      droplet_tau = 0.0;
      droplet_eta = 0.0;
    }
    auto droplet_E = p_init.t() - p_final.t();
    auto droplet_px = p_init.x() - p_final.x();
    auto droplet_py = p_init.y() - p_final.y();
    auto droplet_pz = p_init.z() - p_final.z();

    std::array<Jetscape::real, 4> droplet_xmu = {
        static_cast<Jetscape::real>(droplet_tau),
        static_cast<Jetscape::real>(droplet_x),
        static_cast<Jetscape::real>(droplet_y),
        static_cast<Jetscape::real>(droplet_eta)};
    std::array<Jetscape::real, 4> droplet_pmu = {
        static_cast<Jetscape::real>(droplet_E),
        static_cast<Jetscape::real>(droplet_px),
        static_cast<Jetscape::real>(droplet_py),
        static_cast<Jetscape::real>(droplet_pz)};
    Droplet drop_i(droplet_xmu, droplet_pmu);
    // The background fluid where the droplet is made (the medium Matter and
    // LBT see): CausalLiquefier's <frame>fluid</frame> diffuses the droplet in
    // its rest frame.  Outside the stored evolution (before the hydro starts,
    // off its grid) the lookup returns an empty cell (e = 0).
    if (GetHydroCellSignalConnected) {
      std::unique_ptr<FluidCellInfo> cell;
      GetHydroCellSignal(droplet_t, droplet_x, droplet_y, droplet_z, cell);
      if (cell)
        drop_i.set_fluid({static_cast<Jetscape::real>(cell->vx),
                          static_cast<Jetscape::real>(cell->vy),
                          static_cast<Jetscape::real>(cell->vz)},
                         static_cast<Jetscape::real>(cell->energy_density));
    }
    if (sink)
      sink->push_back(drop_i);
    else
      add_a_droplet(drop_i);
  }
}

void LiquefierBase::ClearTask() {
  dropletlist.clear();
  droplet_norm_.clear();
  droplet_flux_.clear();
  reset_normalization();
  invalidate_active_droplets();
}

// ── normalization on the hydro grid ───────────────────────────────────────
void LiquefierBase::reset_normalization() {
  droplet_norm_.assign(dropletlist.size(), 1.0);
  droplet_flux_.assign(dropletlist.size(), -1.0);
  point_deposits_.clear();
  n_normalized_ = n_point_ = n_lost_ = 0;
  E_droplets_ = E_sampled_ = 0.;
  flux_min_ = 1e300;
  flux_max_ = 0.;
}

// get_source() for a whole grid.  A droplet can only be non-zero at a cell
// that in_light_cone() accepts, i.e. within the transverse radius R,
//   R^2 = tau^2 + tau_d^2 - 2 tau tau_d cosh(eta - eta_d),
// of the droplet in that eta slice.  Only the cells of that disc's bounding
// box are visited, and each of them goes through the very same
// in_light_cone() and smearing_kernel() calls as in get_source(), so the
// box only has to be large enough (it is padded for the float arithmetic of
// in_light_cone()).  Slices run in parallel; within a slice the droplets are
// visited in list order, so every cell sums them in the order of
// get_source().  Contributions that are exactly zero are left out: adding
// +0 changes no sum.
void LiquefierBase::get_source_on_grid(Jetscape::real tau,
                                       const std::vector<double> &x,
                                       const std::vector<double> &y,
                                       const std::vector<double> &eta,
                                       std::vector<int> &cells,
                                       std::vector<Jetscape::real> &jmu,
                                       const DropletWeight *weight) const {
  cells.clear();
  jmu.clear();
  const bool weighted = weight != nullptr && !weight->trivial();
  const bool by_kernel = weighted && weight->needs_kernel();
  const int nx = static_cast<int>(x.size());
  const int ny = static_cast<int>(y.size());
  const int neta = static_cast<int>(eta.size());
  if (nx == 0 || ny == 0 || neta == 0)
    return;

  // the droplets get_source() visits at this time, in its order
  const bool pruned = (tau >= active_tau_lo_ && tau <= active_tau_hi_);
  const std::size_t n_loop =
      pruned ? active_droplets_.size() : dropletlist.size();
  std::vector<std::size_t> drops;
  std::vector<double> drop_norm;  // per entry of drops: norm x weight
  for (std::size_t k = 0; k < n_loop; k++) {
    const std::size_t idx = pruned ? active_droplets_[k] : k;
    double norm = droplet_norm_[idx];
    if (norm == 0.0)
      continue;  // deposited as a point (below) or lost off the grid
    if (!(tau >= dropletlist[idx].get_xmu()[0]))
      continue;  // in_light_cone() is false at every cell
    if (weighted && !by_kernel) {
      const double w = (*weight)(dropletlist[idx].get_xmu()[3]);
      if (w == 0.0)
        continue;
      norm *= w;
    }
    drops.push_back(idx);
    drop_norm.push_back(norm);
  }
  // the point deposits due at this time (the time test of get_source())
  std::vector<const PointDeposit *> points;
  std::vector<double> point_w;
  for (const auto &pd : point_deposits_) {
    if (std::abs(tau - pd.tau_q) < 0.5 * pd.dtau) {
      const double w = !weighted ? 1.0
                       : weight->eta_current
                           ? 0.0
                           : (*weight)(dropletlist[pd.idx].get_xmu()[3]);
      if (w == 0.0)
        continue;
      points.push_back(&pd);
      point_w.push_back(w);
    }
  }
  if (drops.empty() && points.empty())
    return;

  // Padding of the boxes: the cell coordinates reach the tests as floats.
  const double span = std::max({std::abs(x.front()), std::abs(x.back()),
                                std::abs(y.front()), std::abs(y.back()), 1.0});
  const double pad = 1e-5 * span;
  // [first, last] index of the coordinates within [lo, hi]
  auto index_range = [](const std::vector<double> &v, double lo, double hi,
                        int &i0, int &i1) {
    i0 = static_cast<int>(std::lower_bound(v.begin(), v.end(), lo) - v.begin());
    i1 =
        static_cast<int>(std::upper_bound(v.begin(), v.end(), hi) - v.begin()) -
        1;
  };

  const auto &g = hydro_grid_;
  const double tau_d = static_cast<double>(tau);
  std::vector<std::vector<int>> slice_cells(neta);
  std::vector<std::vector<Jetscape::real>> slice_jmu(neta);

#pragma omp parallel
  {
    // this thread's (x, y) plane: the sums, and which cells have one
    std::vector<Jetscape::real> acc;
    std::vector<char> hit;
    std::vector<int> touched;

#pragma omp for schedule(dynamic)
    for (int ie = 0; ie < neta; ie++) {
      const Jetscape::real eta_r = static_cast<Jetscape::real>(eta[ie]);
      touched.clear();
      auto touch = [&](int ix, int iy) {
        if (acc.empty()) {
          acc.assign(static_cast<std::size_t>(4) * nx * ny, 0.0);
          hit.assign(static_cast<std::size_t>(nx) * ny, 0);
        }
        const int c = ix * ny + iy;
        if (!hit[c]) {
          hit[c] = 1;
          touched.push_back(c);
        }
        return c;
      };

      for (std::size_t kd = 0; kd < drops.size(); kd++) {
        const std::size_t idx = drops[kd];
        const auto &drop_i = dropletlist[idx];
        const auto xd = drop_i.get_xmu();
        const double t0 = xd[0];
        // 2D: the light cone at the droplet's own eta (see in_light_cone())
        const double ch =
            g.boost_invariant ? 1.0 : cosh(static_cast<double>(eta_r) - xd[3]);
        const double R2 = tau_d * tau_d + t0 * t0 - 2.0 * tau_d * t0 * ch;
        // in_light_cone() evaluates this in float: allow for its rounding
        const double tol = 1e-4 * (tau_d * tau_d + t0 * t0 + 1.0);
        if (!(R2 >= -tol))
          continue;
        const double R = std::sqrt(std::max(R2, 0.0) + tol) + pad;
        int ix0, ix1, iy0, iy1;
        index_range(x, xd[1] - R, xd[1] + R, ix0, ix1);
        index_range(y, xd[2] - R, xd[2] + R, iy0, iy1);
        const double norm = drop_norm[kd];
        for (int ix = ix0; ix <= ix1; ix++) {
          const Jetscape::real x_r = static_cast<Jetscape::real>(x[ix]);
          for (int iy = iy0; iy <= iy1; iy++) {
            const Jetscape::real y_r = static_cast<Jetscape::real>(y[iy]);
            if (!in_light_cone(tau, x_r, y_r, eta_r, drop_i))
              continue;
            std::array<Jetscape::real, 4> jmu_i = {0.0, 0.0, 0.0, 0.0};
            if (by_kernel)
              smearing_kernel_weighted(tau, x_r, y_r, eta_r, drop_i, *weight,
                                       jmu_i);
            else
              smearing_kernel(tau, x_r, y_r, eta_r, drop_i, jmu_i);
            if (jmu_i[0] == 0.0 && jmu_i[1] == 0.0 && jmu_i[2] == 0.0 &&
                jmu_i[3] == 0.0)
              continue;
            Jetscape::real *a =
                &acc[4 * static_cast<std::size_t>(touch(ix, iy))];
            if (norm == 1.0) {  // not normalized: as get_source()
              for (int i = 0; i < 4; i++)
                a[i] += jmu_i[i];
            } else {
              for (int i = 0; i < 4; i++)
                a[i] += static_cast<Jetscape::real>(norm * jmu_i[i]);
            }
          }
        }
      }

      for (std::size_t kp = 0; kp < points.size(); kp++) {
        const PointDeposit *pd = points[kp];
        if (!g.boost_invariant && !(std::abs(eta_r - pd->eta) < 0.5 * g.deta))
          continue;
        int ix0, ix1, iy0, iy1;
        index_range(x, pd->x - 0.5 * g.dx - pad, pd->x + 0.5 * g.dx + pad, ix0,
                    ix1);
        index_range(y, pd->y - 0.5 * g.dy - pad, pd->y + 0.5 * g.dy + pad, iy0,
                    iy1);
        double o[4];
        point_deposit_source(*pd, point_w[kp], o);
        for (int ix = ix0; ix <= ix1; ix++) {
          const Jetscape::real x_r = static_cast<Jetscape::real>(x[ix]);
          if (!(std::abs(x_r - pd->x) < 0.5 * g.dx))
            continue;
          for (int iy = iy0; iy <= iy1; iy++) {
            const Jetscape::real y_r = static_cast<Jetscape::real>(y[iy]);
            if (!(std::abs(y_r - pd->y) < 0.5 * g.dy))
              continue;
            Jetscape::real *a =
                &acc[4 * static_cast<std::size_t>(touch(ix, iy))];
            for (int i = 0; i < 4; i++)
              a[i] += static_cast<Jetscape::real>(o[i]);
          }
        }
      }

      // hand over this slice's cells (in a fixed order) and clear the plane
      std::sort(touched.begin(), touched.end());
      auto &out_c = slice_cells[ie];
      auto &out_j = slice_jmu[ie];
      for (const int c : touched) {
        Jetscape::real *a = &acc[4 * static_cast<std::size_t>(c)];
        if (a[0] != 0.0 || a[1] != 0.0 || a[2] != 0.0 || a[3] != 0.0) {
          out_c.push_back(c / ny);
          out_c.push_back(c % ny);
          out_c.push_back(ie);
          out_j.insert(out_j.end(), a, a + 4);
        }
        a[0] = a[1] = a[2] = a[3] = 0.0;
        hit[c] = 0;
      }
    }
  }

  for (int ie = 0; ie < neta; ie++) {
    cells.insert(cells.end(), slice_cells[ie].begin(), slice_cells[ie].end());
    jmu.insert(jmu.end(), slice_jmu[ie].begin(), slice_jmu[ie].end());
  }
}

void LiquefierBase::set_hydro_grid(const HydroGrid &grid) {
  if (grid == hydro_grid_)
    return;
  hydro_grid_ = grid;
  reset_normalization();
  on_hydro_grid();
}

double LiquefierBase::sampled_flux(const Droplet &drop_i, double tau,
                                   double dtau, double *tau_q_out) const {
  if (hydro_grid_.boost_invariant)
    return sampled_flux_2d(drop_i, tau, dtau, tau_q_out);
  const auto &g = hydro_grid_;
  const double t_dep = deposit_time(drop_i);
  const auto xd = drop_i.get_xmu();
  // unit energy at rest in the lab: smearing_kernel() then returns
  // (n.j) (cosh eta, 0, 0, -sinh eta), whose lab energy is n.j
  const Droplet unit = drop_i.with_pmu({1.0, 0.0, 0.0, 0.0});
  const double dV = g.dx * g.dy * g.deta;
  // The hydro's query times near here are tau + k dtau (both Runge-Kutta
  // stages; each gets weight dtau in total).  The kernel deposits at those
  // within deposit_half_width() of the deposit time: all of them are summed
  // (smearing_kernel() makes the exact cut).  tau_q_out is the nearest one.
  const double hw = deposit_half_width() + 1e-6;
  const double reach = std::max(hw, 0.5 * dtau + 1e-6);
  double flux = 0.0, best = -1.0, best_d = 1e300;
  for (int k = -3; k <= 6; k++) {
    const double tq = query_time(tau, dtau, k);
    if (tq <= 0.0)
      continue;
    const double d = std::abs(tq - t_dep);
    if (d <= reach && d < best_d) {
      best_d = d;
      best = tq;
    }
    if (d > hw)
      continue;
    const Jetscape::real tq_r = static_cast<Jetscape::real>(tq);
    double s = 0.0;
#pragma omp parallel for reduction(+ : s) schedule(dynamic)
    for (int ie = 0; ie < g.neta; ie++) {
      const Jetscape::real eta_r =
          static_cast<Jetscape::real>(g.eta_min + ie * g.deta);
      // transverse radius of the droplet's future light cone in this slice
      const double R2 = tq_r * tq_r + xd[0] * xd[0] -
                        2.0 * tq_r * xd[0] * cosh(eta_r - xd[3]);
      if (!(R2 >= 0.0))
        continue;
      const double R = std::sqrt(R2);
      const int ix0 =
          std::max(0, (int)std::floor((xd[1] - R - g.x_min) / g.dx) - 1);
      const int ix1 =
          std::min(g.nx - 1, (int)std::ceil((xd[1] + R - g.x_min) / g.dx) + 1);
      const int iy0 =
          std::max(0, (int)std::floor((xd[2] - R - g.y_min) / g.dy) - 1);
      const int iy1 =
          std::min(g.ny - 1, (int)std::ceil((xd[2] + R - g.y_min) / g.dy) + 1);
      const double ch = cosh(eta_r), sh = sinh(eta_r);
      for (int ix = ix0; ix <= ix1; ix++) {
        const Jetscape::real x =
            static_cast<Jetscape::real>(g.x_min + ix * g.dx);
        for (int iy = iy0; iy <= iy1; iy++) {
          const Jetscape::real y =
              static_cast<Jetscape::real>(g.y_min + iy * g.dy);
          if (!in_light_cone(tq_r, x, y, eta_r, drop_i))
            continue;
          std::array<Jetscape::real, 4> j = {0.0, 0.0, 0.0, 0.0};
          smearing_kernel(tq_r, x, y, eta_r, unit, j);
          s += ch * j[0] + sh * j[3];
        }
      }
    }
    flux += s * tq * dtau * dV;
  }
  if (tau_q_out)
    *tau_q_out = best;
  return flux;
}

// sampled_flux() for a 2+1D hydro: the query times as there, each summing
// tau_q dtau dx dy flux_density_2d() over the (x, y) cells inside the
// droplet's light cone at its own eta (radius tau_q - tau_d).
double LiquefierBase::sampled_flux_2d(const Droplet &drop_i, double tau,
                                      double dtau, double *tau_q_out) const {
  const auto &g = hydro_grid_;
  const double t_dep = deposit_time(drop_i);
  const auto xd = drop_i.get_xmu();
  const Droplet unit = drop_i.with_pmu({1.0, 0.0, 0.0, 0.0});
  const double dA = g.dx * g.dy;
  const double hw = deposit_half_width() + 1e-6;
  const double reach = std::max(hw, 0.5 * dtau + 1e-6);
  double flux = 0.0, best = -1.0, best_d = 1e300;
  for (int k = -3; k <= 6; k++) {
    const double tq = query_time(tau, dtau, k);
    if (tq <= 0.0)
      continue;
    const double d = std::abs(tq - t_dep);
    if (d <= reach && d < best_d) {
      best_d = d;
      best = tq;
    }
    if (d > hw)
      continue;
    const Jetscape::real tq_r = static_cast<Jetscape::real>(tq);
    const double R = tq_r - xd[0];
    if (!(R >= 0.0))
      continue;
    const int ix0 =
        std::max(0, (int)std::floor((xd[1] - R - g.x_min) / g.dx) - 1);
    const int ix1 =
        std::min(g.nx - 1, (int)std::ceil((xd[1] + R - g.x_min) / g.dx) + 1);
    const int iy0 =
        std::max(0, (int)std::floor((xd[2] - R - g.y_min) / g.dy) - 1);
    const int iy1 =
        std::min(g.ny - 1, (int)std::ceil((xd[2] + R - g.y_min) / g.dy) + 1);
    double s = 0.0;
#pragma omp parallel for reduction(+ : s) schedule(dynamic)
    for (int ix = ix0; ix <= ix1; ix++) {
      const Jetscape::real x = static_cast<Jetscape::real>(g.x_min + ix * g.dx);
      for (int iy = iy0; iy <= iy1; iy++) {
        const Jetscape::real y =
            static_cast<Jetscape::real>(g.y_min + iy * g.dy);
        if (!in_light_cone(tq_r, x, y, 0.0, drop_i))
          continue;
        s += flux_density_2d(tq_r, x, y, unit);
      }
    }
    flux += s * tq * dtau * dA;
  }
  if (tau_q_out)
    *tau_q_out = best;
  return flux;
}

void LiquefierBase::normalize_active_droplets(double tau, double dtau) {
  if (!normalize_on_grid_ || !hydro_grid_.valid() || !normalizable_on_grid() ||
      dtau <= 0.0)
    return;
  const auto &g = hydro_grid_;
  auto visit = [&](std::size_t idx) {
    if (droplet_flux_[idx] >= 0.0)
      return;  // already normalized
    const Droplet &d = dropletlist[idx];
    double tq = -1.0;
    const double flux = sampled_flux(d, tau, dtau, &tq);
    if (tq < 0.0)
      return;  // its query time is not within reach of this step yet
    droplet_flux_[idx] = flux;
    const auto p = d.get_pmu();
    if (flux > 1e-6) {
      droplet_norm_[idx] = 1.0 / flux;
      n_normalized_++;
      E_droplets_ += p[0];
      E_sampled_ += flux * p[0];
      flux_min_ = std::min(flux_min_, flux);
      flux_max_ = std::max(flux_max_, flux);
      return;
    }
    // the kernel misses every cell centre: deposit it whole into the nearest
    // cell at its rapidity (a droplet at tau_d = 0 has eta = 0/0: use 0)
    droplet_norm_[idx] = 0.0;
    const auto xd = d.get_xmu();
    const double eta_d = std::isfinite(xd[3]) ? xd[3] : 0.0;
    const long ix = std::lround((xd[1] - g.x_min) / g.dx);
    const long iy = std::lround((xd[2] - g.y_min) / g.dy);
    // 2D: every eta_s is the droplet's; the deposit keeps its rapidity
    const long ie =
        g.boost_invariant ? 0 : std::lround((eta_d - g.eta_min) / g.deta);
    if (ix < 0 || ix >= g.nx || iy < 0 || iy >= g.ny || ie < 0 ||
        ie >= g.neta) {
      n_lost_++;
      return;
    }
    point_deposits_.push_back(
        {static_cast<int>(idx), tq, dtau, g.x_min + ix * g.dx,
         g.y_min + iy * g.dy,
         g.boost_invariant ? eta_d : g.eta_min + ie * g.deta});
    n_point_++;
  };
  if (active_droplets_prepared()) {
    for (int idx : active_droplets_)
      visit(static_cast<std::size_t>(idx));
  } else {
    for (std::size_t idx = 0; idx < dropletlist.size(); idx++)
      visit(idx);
  }
}

std::string LiquefierBase::normalization_summary() const {
  if (!normalize_on_grid_)
    return "normalization on the hydro grid: off";
  if (!hydro_grid_.valid())
    return "normalization on the hydro grid: no grid set (not normalized)";
  char buf[400];
  snprintf(buf, sizeof(buf),
           "normalized %d droplets on the hydro grid (sampled flux %.3g .. "
           "%.3g; their sampled energy %.4g GeV -> %.4g GeV), %d deposited "
           "into one cell (flux 0), %d lost off the grid",
           n_normalized_, n_normalized_ ? flux_min_ : 0.0,
           n_normalized_ ? flux_max_ : 0.0, E_sampled_, E_droplets_, n_point_,
           n_lost_);
  return buf;
}

void LiquefierBase::prepare_active_droplets(double tau_lo, double tau_hi) {
  active_droplets_.clear();
  for (std::size_t i = 0; i < dropletlist.size(); i++) {
    if (droplet_may_contribute(dropletlist[i], tau_lo, tau_hi)) {
      active_droplets_.push_back(static_cast<int>(i));
    }
  }
  active_tau_lo_ = tau_lo;
  active_tau_hi_ = tau_hi;
}

Jetscape::real LiquefierBase::get_dropletlist_total_energy() const {
  Jetscape::real total_E = 0.0;
  for (const auto &drop_i : dropletlist) {
    total_E += drop_i.get_pmu()[0];
  }
  return (total_E);
}

};  // namespace Jetscape
