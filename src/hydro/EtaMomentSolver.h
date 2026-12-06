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

#ifndef ETAMOMENTSOLVER_H
#define ETAMOMENTSOLVER_H

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <string>
#include <vector>

/// Defined since a 2+1D jet leg can carry the second-moment solver.
#define XSCAPE_ETA_MOMENT_SOLVER 1

/**
 * @brief The second eta_s moment of the 2+1D wake without a calibrated
 * response width: the eta-momentum moment of the linearized hydro.
 *
 * On a boost-invariant background the eta_s moments about eta_c of the
 * linearized equations close order by order (the eta-divergence of a moment n
 * is -n times moment n - 1 of the eta flux).  With tau J^eta even moments 0,
 * the moment-0 fields are the 2+1D jet leg A minus the background, moment 1
 * of the transverse fields is B+ - B-, and the second moment of the energy
 * and transverse momentum (leg C) gets, beyond the droplets' own second
 * moment, the source
 *     J^tau = 2 Q / tau^3,  J^i = 2 Q v^i / tau^3,
 * with Q = tau^2 int (eta_s - eta_c) tau T^{tau eta} d eta_s (the first moment
 * of the eta momentum, MUSIC's tau-scaled eta components), which obeys
 *     d_tau Q + div(Q v) = tau (dP)_0 + tau^2 (tau J^eta)_1,
 * v the background's transverse velocity, (dP)_0 the eta-integrated pressure
 * perturbation = P(leg A) - P(background) of the 2+1D legs, (tau J^eta)_1 the
 * source's eta-current moment (the kernel's own, from the liquefier).  Ideal
 * hydro: the viscous parts of T^{eta eta}, T^{i eta} are not included (MUSIC
 * stores no pi^{mu nu}); the 3D comparison measures what they add.
 *
 * Q lives on the hydro's (x, y) cells; it is advanced once per hydro step
 * (advance(tau), from the jet source's per-step hook) by a conservative
 * MUSCL upwind scheme (minmod slopes, Heun in time), Q = 0 at the edges.
 * The fields come per stored frame of leg A (spacing frame_dtau, linear in
 * tau between frames) through the callbacks.
 */
class EtaMomentSolver {
 public:
  struct Grid {
    int nx = 0, ny = 0;
    double x_min = 0., y_min = 0., dx = 0., dy = 0.;
  };
  /// background at (tau, x, y): pressure [GeV/fm^3], vx, vy; false: no fluid
  using BgFn =
      std::function<bool(double, double, double, double &, double &, double &)>;
  /// leg A's pressure at (tau, x, y); false: outside its stored evolution
  using LegFn = std::function<bool(double, double, double, double &)>;
  /// the eta-current moment (tau J^eta)_1 [GeV/fm^4] on the grid at query time
  /// tau (n = nx * ny, zeros where none)
  using CurrentFn = std::function<void(double, std::vector<double> &)>;

  void configure(const Grid &g, double frame_tau0, double frame_dtau,
                 double frame_tau_max, BgFn bg, LegFn leg, CurrentFn current) {
    grid_ = g;
    frame_tau0_ = frame_tau0;
    frame_dtau_ = frame_dtau;
    frame_tau_max_ = frame_tau_max;
    bg_ = std::move(bg);
    leg_ = std::move(leg);
    current_ = std::move(current);
    reset();
  }
  bool configured() const { return grid_.nx > 0 && bool(bg_) && bool(leg_); }

  void reset() {
    const std::size_t n = static_cast<std::size_t>(grid_.nx) * grid_.ny;
    q_.assign(n, 0.0);
    tau_ = -1.0;
    frames_.clear();
    q_max_ = 0.0;
    n_steps_ = 0;
  }

  /// Advance Q to tau (one hydro step from the last call; a tau before the
  /// last one starts a new event).
  void advance(double tau) {
    if (!configured())
      return;
    if (tau_ < 0.0 || tau < tau_ - 1e-9) {
      reset();
      tau_ = tau;
      return;
    }
    const double dt = tau - tau_;
    if (!(dt > 0.0))
      return;
    const std::size_t n = q_.size();
    // the impulsive eta-current source deposited in the step of tau_
    std::vector<double> jc(n, 0.0);
    if (current_)
      current_(tau_, jc);
    std::vector<double> s0, vx0, vy0, s1, vx1, vy1;
    fields(tau_, s0, vx0, vy0);
    fields(tau, s1, vx1, vy1);
    std::vector<double> k1(n), qp(n), k2(n);
    rhs(q_, vx0, vy0, k1);
    for (std::size_t i = 0; i < n; i++)
      qp[i] = q_[i] + dt * (k1[i] + tau_ * s0[i]);
    rhs(qp, vx1, vy1, k2);
    for (std::size_t i = 0; i < n; i++) {
      q_[i] += 0.5 * dt * (k1[i] + k2[i] + tau_ * s0[i] + tau * s1[i]) +
               dt * tau_ * tau_ * jc[i];
      q_max_ = std::max(q_max_, std::abs(q_[i]));
    }
    vx_ = vx1;
    vy_ = vy1;
    tau_ = tau;
    n_steps_++;
  }

  /// leg C's extra source at the current step, J^tau, J^x, J^y [GeV/fm^4] of
  /// cell (ix, iy); false where Q is 0
  bool source(int ix, int iy, double &jt, double &jx, double &jy) const {
    if (tau_ <= 0.0 || q_.empty())
      return false;
    const std::size_t c = static_cast<std::size_t>(ix) * grid_.ny + iy;
    const double q = q_[c];
    if (q == 0.0)
      return false;
    const double f = 2.0 * q / (tau_ * tau_ * tau_);
    jt = f;
    jx = vx_.empty() ? 0.0 : f * vx_[c];
    jy = vy_.empty() ? 0.0 : f * vy_[c];
    return true;
  }
  const Grid &grid() const { return grid_; }
  double tau() const { return tau_; }
  double q_max() const { return q_max_; }
  int steps() const { return n_steps_; }
  /// sum of Q over the cells times dx dy
  double q_total() const {
    double s = 0.0;
    for (double v : q_)
      s += v;
    return s * grid_.dx * grid_.dy;
  }

 private:
  struct Frame {
    int k = -1;
    std::vector<double> s, vx, vy;  // (dP)_0, background velocity
  };
  Grid grid_;
  double frame_tau0_ = 0., frame_dtau_ = 0.1, frame_tau_max_ = 0.;
  BgFn bg_;
  LegFn leg_;
  CurrentFn current_;
  std::vector<double> q_, vx_, vy_;
  double tau_ = -1.0, q_max_ = 0.0;
  int n_steps_ = 0;
  std::map<int, Frame> frames_;  // the frames in use (older ones dropped)

  const Frame &frame(int k) {
    auto it = frames_.find(k);
    if (it != frames_.end())
      return it->second;
    while (!frames_.empty() && frames_.begin()->first < k - 2)
      frames_.erase(frames_.begin());
    Frame f;
    f.k = k;
    const std::size_t n = q_.size();
    f.s.assign(n, 0.0);
    f.vx.assign(n, 0.0);
    f.vy.assign(n, 0.0);
    const double t = frame_tau0_ + k * frame_dtau_;
#pragma omp parallel for schedule(static)
    for (int ix = 0; ix < grid_.nx; ix++) {
      const double x = grid_.x_min + ix * grid_.dx;
      for (int iy = 0; iy < grid_.ny; iy++) {
        const double y = grid_.y_min + iy * grid_.dy;
        const std::size_t c = static_cast<std::size_t>(ix) * grid_.ny + iy;
        double p0 = 0., vx = 0., vy = 0., p1 = 0.;
        if (!bg_(t, x, y, p0, vx, vy))
          continue;
        f.vx[c] = vx;
        f.vy[c] = vy;
        if (leg_(t, x, y, p1))
          f.s[c] = p1 - p0;
      }
    }
    return frames_.emplace(k, std::move(f)).first->second;
  }

  /// (dP)_0 and the background velocity at tau, linear between frames
  void fields(double tau, std::vector<double> &s, std::vector<double> &vx,
              std::vector<double> &vy) {
    const std::size_t n = q_.size();
    s.assign(n, 0.0);
    vx.assign(n, 0.0);
    vy.assign(n, 0.0);
    if (tau < frame_tau0_ - 1e-9 || tau > frame_tau_max_ + 1e-9)
      return;
    const double u = (tau - frame_tau0_) / frame_dtau_;
    int k = static_cast<int>(std::floor(u));
    const int k_max = static_cast<int>(
        std::floor((frame_tau_max_ - frame_tau0_) / frame_dtau_ + 1e-6));
    k = std::max(0, std::min(k, std::max(k_max - 1, 0)));
    const double f = std::min(1.0, std::max(0.0, u - k));
    const Frame &a = frame(k);
    const Frame &b = frame(std::min(k + 1, k_max));
    for (std::size_t i = 0; i < n; i++) {
      s[i] = (1.0 - f) * a.s[i] + f * b.s[i];
      vx[i] = (1.0 - f) * a.vx[i] + f * b.vx[i];
      vy[i] = (1.0 - f) * a.vy[i] + f * b.vy[i];
    }
  }

  static double minmod(double a, double b) {
    if (a * b <= 0.0)
      return 0.0;
    return std::abs(a) < std::abs(b) ? a : b;
  }

  /// -div(Q v) by MUSCL upwind fluxes, Q = 0 outside the grid
  void rhs(const std::vector<double> &q, const std::vector<double> &vx,
           const std::vector<double> &vy, std::vector<double> &out) const {
    const int nx = grid_.nx, ny = grid_.ny;
    auto at = [&](int ix, int iy) -> double {
      if (ix < 0 || ix >= nx || iy < 0 || iy >= ny)
        return 0.0;
      return q[static_cast<std::size_t>(ix) * ny + iy];
    };
    auto vel = [&](const std::vector<double> &v, int ix, int iy) -> double {
      ix = std::max(0, std::min(nx - 1, ix));
      iy = std::max(0, std::min(ny - 1, iy));
      return v[static_cast<std::size_t>(ix) * ny + iy];
    };
    // the flux through the face between (ix, iy) and its +1 neighbour
    auto flux = [&](int ix, int iy, int dx, int dy,
                    const std::vector<double> &v) {
      const double vf = 0.5 * (vel(v, ix, iy) + vel(v, ix + dx, iy + dy));
      if (vf >= 0.0) {
        const double qc = at(ix, iy);
        const double slope =
            minmod(qc - at(ix - dx, iy - dy), at(ix + dx, iy + dy) - qc);
        return vf * (qc + 0.5 * slope);
      }
      const double qc = at(ix + dx, iy + dy);
      const double slope =
          minmod(qc - at(ix, iy), at(ix + 2 * dx, iy + 2 * dy) - qc);
      return vf * (qc - 0.5 * slope);
    };
    out.assign(q.size(), 0.0);
#pragma omp parallel for schedule(static)
    for (int ix = 0; ix < nx; ix++) {
      for (int iy = 0; iy < ny; iy++) {
        const double fx = flux(ix, iy, 1, 0, vx) - flux(ix - 1, iy, 1, 0, vx);
        const double fy = flux(ix, iy, 0, 1, vy) - flux(ix, iy - 1, 0, 1, vy);
        out[static_cast<std::size_t>(ix) * ny + iy] =
            -fx / grid_.dx - fy / grid_.dy;
      }
    }
  }
};

#endif  // ETAMOMENTSOLVER_H
