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
// -----------------------------------------
// This is a causal liquefier with the JETSCAPE framework
// -----------------------------------------

#include "CausalLiquefier.h"
#include "JetScapeLogger.h"
#include "JetScapeXML.h"
#include <cfloat>
#include <cmath>
#include <string>

namespace Jetscape {

CausalLiquefier::CausalLiquefier() {
  VERBOSE(8);
  dtau = 0.6;
  dx = 0.3;
  dy = 0.3;
  deta = 0.3;
  tau_delay = 2.0;
  time_relax = 0.1;
  d_diff = 0.08;
  width_delta = 0.1;
  InitializeParameters();  // Get values of parameters from XML
  c_diff = sqrt(d_diff / time_relax);
  gamma_relax = 0.5 / time_relax;
  if (c_diff > 1.0) {
    JSWARN << "Bad Signal Velocity in CausalLiquefier";
  }
}

CausalLiquefier::CausalLiquefier(double dtau_in, double dx_in, double dy_in,
                                 double deta_in) {
  VERBOSE(8);
  JSINFO << "Initialize CausalLiquefier (for Unit Test) ...";
  dtau = dtau_in;
  dtau0_ = dtau_in;
  dx = dx_in;
  dy = dy_in;
  deta = deta_in;
  tau_delay = 2.0;
  time_relax = 0.1;
  d_diff = 0.08;
  width_delta = 0.1;

  c_diff = sqrt(d_diff / time_relax);
  gamma_relax = 0.5 / time_relax;

  JSINFO << "<CausalLiquefier> Fluid Time Step and Cell Size: dtau=" << dtau
         << " fm, dx=" << dx << " fm, dy=" << dy << " fm, deta=" << deta;
  JSINFO << "<CausalLiquefier> Parameters: tau_delay=" << tau_delay
         << " fm, time_relax=" << time_relax << " fm, d_diff=" << d_diff
         << " fm, width_delta=" << width_delta << " fm";
}

void CausalLiquefier::InitializeParameters() {
  // Initialize parameter with values in XML
  JSINFO << "Initialize CausalLiquefier ...";

  dtau = JetScapeXML::Instance()->GetElementDouble(
      {"Liquefier", "CausalLiquefier", "dtau"});
  dtau0_ = dtau;
  dx = JetScapeXML::Instance()->GetElementDouble(
      {"Liquefier", "CausalLiquefier", "dx"});
  dy = JetScapeXML::Instance()->GetElementDouble(
      {"Liquefier", "CausalLiquefier", "dy"});
  deta = JetScapeXML::Instance()->GetElementDouble(
      {"Liquefier", "CausalLiquefier", "deta"});
  tau_delay = JetScapeXML::Instance()->GetElementDouble(
      {"Liquefier", "CausalLiquefier", "tau_delay"});  // in [fm]
  time_relax = JetScapeXML::Instance()->GetElementDouble(
      {"Liquefier", "CausalLiquefier", "time_relax"});  // in [fm]
  d_diff = JetScapeXML::Instance()->GetElementDouble(
      {"Liquefier", "CausalLiquefier", "d_diff"});  // in [fm]
  width_delta = JetScapeXML::Instance()->GetElementDouble(
      {"Liquefier", "CausalLiquefier", "width_delta"});  // in [fm]

  // The kernel is point-sampled at the hydro's cell centres; unless switched
  // off, each droplet is normalized on that grid so that it deposits exactly
  // its four-momentum (LiquefierBase::normalize_active_droplets()).
  const std::string norm = JetScapeXML::Instance()->GetElementText(
      {"Liquefier", "normalize_on_hydro_grid"}, false);
  set_normalize_on_hydro_grid(norm.find('0') == std::string::npos);
  JSINFO << "<CausalLiquefier> normalize_on_hydro_grid = "
         << get_normalize_on_hydro_grid();

  // The frame of the causal diffusion: bjorken (the default; empty: an older
  // main XML without the tag), lab (the paper's, and X-SCAPE's before 2026-11)
  // or fluid (the background fluid's rest frame at the droplet).
  std::string frame = JetScapeXML::Instance()->GetElementText(
      {"Liquefier", "CausalLiquefier", "frame"}, false);
  frame.erase(0, frame.find_first_not_of(" \t\n\r"));
  frame.erase(frame.find_last_not_of(" \t\n\r") + 1);
  set_frame(frame.empty() ? "bjorken" : frame);
  // fluid: below this energy density [GeV/fm^3] at the droplet (also: no
  // fluid there, e = 0) the Bjorken frame; the fluid's speed is capped
  auto optional_double = [](const char *tag, double fallback) {
    const std::string v = JetScapeXML::Instance()->GetElementText(
        {"Liquefier", "CausalLiquefier", tag}, false);
    return v.find_first_not_of(" \t\n\r") == std::string::npos ? fallback
                                                               : std::stod(v);
  };
  fluid_e_min_ = optional_double("fluid_e_min", fluid_e_min_);
  fluid_v_max_ = optional_double("fluid_v_max", fluid_v_max_);
  if (!(fluid_v_max_ > 0.0 && fluid_v_max_ < 1.0)) {
    JSWARN << "<CausalLiquefier><fluid_v_max> must be in (0, 1), is "
           << fluid_v_max_;
    exit(1);
  }
  JSINFO << "<CausalLiquefier> frame = " << get_frame();
  if (frame_ == Frame::FLUID)
    JSINFO << "<CausalLiquefier> fluid frame: fluid_e_min = " << fluid_e_min_
           << " GeV/fm^3, fluid_v_max = " << fluid_v_max_;

  // for debug
  //    JSINFO
  //    << "<CausalLiquefier> Fluid Time Step and Cell Size: dtau="
  //    << dtau << " fm, dx="
  //    << dx << " fm, dy="
  //    << dy << " fm, deta="
  //    << deta;
  //    JSINFO
  //    << "<CausalLiquefier> Parameters: tau_delay="
  //    << tau_delay << " fm, time_relax="
  //    << time_relax << " fm, d_diff="
  //    << d_diff << " fm, width_delta="
  //    << width_delta <<" fm";
}

void CausalLiquefier::smearing_kernel(
    Jetscape::real tau, Jetscape::real x, Jetscape::real y, Jetscape::real eta,
    const Droplet drop_i, std::array<Jetscape::real, 4> &jmu) const {
  jmu = {0., 0, 0, 0};  // source in tau-eta coordinates

  const auto p_drop = drop_i.get_pmu();
  auto x_drop =
      drop_i.get_xmu();  // position of the droplet in the Cartesian coordinates
  double tau_drop = x_drop[0];
  double eta_drop = x_drop[3];
  // The diffusion is solved in Cartesian coordinates, in one of three frames:
  //  - lab: no boost;
  //  - bjorken (the default): the frame of the Bjorken flow at the droplet's
  //    eta_s, reached by a longitudinal boost by eta_drop.  That boost shifts
  //    eta_s and leaves tau, x and y alone: the droplet sits at
  //    (t, z) = (tau_drop, 0) and a cell at
  //    (tau cosh(eta - eta_drop), tau sinh(eta - eta_drop));
  //  - fluid: the rest frame of the background fluid where the droplet was
  //    made, reached from the Bjorken frame by a further boost with the
  //    fluid's velocity relative to the Bjorken flow, v (mostly transverse):
  //    the separation of cell and droplet is boosted by v, the kernel's
  //    density and radial current are evaluated at that rest-frame age and
  //    distance, and the current is boosted back.
  // The flux through the tau = const slice is n.J with n the slice's normal,
  // (cosh, sinh) of eta - eta_drop in the Bjorken frame.  The droplet's
  // four-momentum below keeps its Milne components in the lab.  For lab and
  // bjorken (v = 0) the arithmetic is the one of before, bit for bit.
  const double eta_kernel_shift =
      (frame_ != Frame::LAB && std::isfinite(eta_drop)) ? eta_drop : 0.0;
  x_drop[0] = get_t(tau_drop, eta_drop - eta_kernel_shift);
  x_drop[3] = get_z(tau_drop, eta_drop - eta_kernel_shift);
  const std::array<double, 3> v = kernel_frame_velocity(drop_i);

  double win_lo, win_hi;
  deposit_window(tau, win_lo, win_hi);
  if (boost_invariant()) {
    // 2D: the kernel integrated over eta_s (see kernel_2d()); the Bjorken
    // frame only (on_hydro_grid() checks it)
    if (!(win_lo <= tau_drop + tau_delay && win_hi > tau_drop + tau_delay))
      return;
    const double ddx = x - x_drop[1], ddy = y - x_drop[2];
    const Kernel2D k = lookup_2d(*kernel_2d_table(tau, tau_drop),
                                 std::sqrt(ddx * ddx + ddy * ddy));
    const double a = k.a, c = k.c;
    if (a == 0.0 && c == 0.0)
      return;
    const double eta_d = std::isfinite(eta_drop) ? eta_drop : 0.0;
    jmu[0] = c * get_ptau(p_drop[0], p_drop[3], eta_d);
    jmu[1] = a * p_drop[1];
    jmu[2] = a * p_drop[2];
    jmu[3] = 0.0;
    return;
  }
  if (win_lo <= tau_drop + tau_delay && win_hi > tau_drop + tau_delay) {
    const double eta_k = eta - eta_kernel_shift;  // eta in the Bjorken frame
    double t = get_t(
        tau, eta_k);  // position in the fluid in the Cartesian coordinates
    double z = get_z(tau, eta_k);
    const double dt = t - x_drop[0];
    // x - x_drop[1] and y - x_drop[2] are Jetscape::real (float), and so are
    // their squares in delta_r below, as before the fluid frame: lab and
    // bjorken stay bit-identical to the older builds
    const auto dxr = x - x_drop[1];
    const auto dyr = y - x_drop[2];
    const double d3[3] = {dxr, dyr, z - x_drop[3]};

    // the separation boosted by v into the kernel's frame (v = 0: unchanged)
    const double v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    const double g = 1.0 / sqrt(1.0 - v2);
    const double gg = g * g / (1.0 + g);  // (g - 1) / v^2, also at v = 0
    const double vd = v[0] * d3[0] + v[1] * d3[1] + v[2] * d3[2];
    double delta_t = dt, dr[3] = {d3[0], d3[1], d3[2]};
    if (v2 > 0.0) {
      delta_t = g * (dt - vd);
      for (int k = 0; k < 3; k++)
        dr[k] = d3[k] + (gg * vd - g * dt) * v[k];
    }
    double delta_r = v2 > 0.0
                         ? sqrt(dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2])
                         : sqrt(dxr * dxr + dyr * dyr + d3[2] * d3[2]);

    // get solutions of the diffusion equation in the kernel's frame
    double jt = kernel_rho(delta_t, delta_r) / dtau;
    double jr[3] = {0.0, 0.0, 0.0};
    if (delta_r > DBL_MIN) {
      const double kj = kernel_j(delta_t, delta_r);
      for (int k = 0; k < 3; k++)
        jr[k] = (dr[k] / delta_r) * kj / dtau;
    }
    double jz = jr[2];
    // the current boosted back by -v (into the Bjorken frame)
    if (v2 > 0.0) {
      const double vj = v[0] * jr[0] + v[1] * jr[1] + v[2] * jr[2];
      const double rho = jt;
      jt = g * (rho + vj);
      jz = jr[2] + (gg * vj + g * rho) * v[2];
    }
    // get flux for the constant-tau surface
    double jtau = get_ptau(jt, jz, eta_k);

    // get source in tau-eta coordinates
    jmu[0] = jtau * get_ptau(p_drop[0], p_drop[3], eta);
    jmu[1] = jtau * p_drop[1];
    jmu[2] = jtau * p_drop[2];
    jmu[3] = jtau * get_peta(p_drop[0], p_drop[3], eta);
  }
}

std::string CausalLiquefier::get_frame() const {
  switch (frame_) {
    case Frame::LAB:
      return "lab";
    case Frame::FLUID:
      return "fluid";
    default:
      return "bjorken";
  }
}

void CausalLiquefier::set_frame(const std::string &name) {
  if (name == "bjorken") {
    frame_ = Frame::BJORKEN;
  } else if (name == "lab") {
    frame_ = Frame::LAB;
  } else if (name == "fluid") {
    frame_ = Frame::FLUID;
  } else {
    JSWARN << "<CausalLiquefier><frame> is '" << name
           << "': must be bjorken, lab or fluid";
    exit(1);
  }
}

bool CausalLiquefier::uses_fluid_velocity(const Droplet &drop_i) const {
  const double e = drop_i.get_efluid();
  return frame_ == Frame::FLUID && e >= 0.0 && e >= fluid_e_min_ &&
         std::isfinite(drop_i.get_xmu()[3]);
}

// The fluid's velocity relative to the Bjorken flow at the droplet: its lab
// four-velocity boosted longitudinally by -eta_drop, the speed capped at
// fluid_v_max_.  Zero for lab and bjorken, and for fluid without a usable
// cell (the Bjorken frame).
std::array<double, 3> CausalLiquefier::kernel_frame_velocity(
    const Droplet &drop_i) const {
  std::array<double, 3> v = {0.0, 0.0, 0.0};
  if (!uses_fluid_velocity(drop_i))
    return v;
  const auto vl = drop_i.get_vfluid();
  const double eta_d = drop_i.get_xmu()[3];
  // u ~ (1, vx, vy, vz) up to gamma, which cancels in u / u^t
  const double ut = cosh(eta_d) - vl[2] * sinh(eta_d);
  const double uz = vl[2] * cosh(eta_d) - sinh(eta_d);
  if (!(ut > 0.0))
    return v;
  v = {vl[0] / ut, vl[1] / ut, uz / ut};
  const double s = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
  if (s > fluid_v_max_)
    for (auto &c : v)
      c *= fluid_v_max_ / s;
  return v;
}

// Charge density rho in causal diffusion
double CausalLiquefier::kernel_rho(double t, double r) const {
  return dumping(t) * (rho_smooth(t, r) + rho_delta(t, r));
}

// Radial component of current j in causal diffusion
double CausalLiquefier::kernel_j(double t, double r) const {
  return dumping(t) * (j_smooth(t, r) + j_delta(t, r));
}

// Dumping factor in solutions of rho and j
double CausalLiquefier::dumping(double t) const {
  return exp(-gamma_relax * t) / (4.0 * M_PI);
}

// Smooth component of rho
double CausalLiquefier::rho_smooth(double t, double r) const {
  if (r < c_diff * t) {
    double u = sqrt(c_diff * c_diff * t * t - r * r);
    double x = gamma_relax * u / c_diff;  // unitless

    double i1 = gsl_sf_bessel_I1(x) / (c_diff * u);
    double i2 = gsl_sf_bessel_In(2, x) * t / u / u;
    double f = gamma_relax * gamma_relax / c_diff;

    return f * (i1 + i2);
  } else {
    return 0.0;
  }
}

// Smooth component of j
double CausalLiquefier::j_smooth(double t, double r) const {
  if (r < c_diff * t) {
    double u = sqrt(c_diff * c_diff * t * t - r * r);
    double x = gamma_relax * u / c_diff;  // unitless

    double i2 = gsl_sf_bessel_In(2, x) * r / u / u;
    double f = gamma_relax * gamma_relax / c_diff;

    return f * i2;

  } else {
    return 0.0;
  }
}

// Wave front component of rho
double CausalLiquefier::rho_delta(double t, double r) const {
  double r_w = width_delta;
  if (c_diff * t <= width_delta) {
    r_w = c_diff * t;
  }

  if (r >= c_diff * t - r_w && r < c_diff * t) {
    double x = gamma_relax * t;
    return (1.0 + x + x * x / 2.0) / r_w / r / r;
  } else {
    return 0.0;
  }
}

// Wave front component of j
double CausalLiquefier::j_delta(double t, double r) const {
  return c_diff * rho_delta(t, r);
}

// Get Cartesian time t from tau and eta
double CausalLiquefier::get_t(double tau, double eta) const {
  return tau * cosh(eta);
}

// Get Cartesian coordinate z from tau and eta
double CausalLiquefier::get_z(double tau, double eta) const {
  return tau * sinh(eta);
}

// Lorentz Transformation to get tau component of four vector
double CausalLiquefier::get_ptau(double p0, double p3, double eta) const {
  return p0 * cosh(eta) - p3 * sinh(eta);
}

// Lorentz Transformation to get eta component of four vector
double CausalLiquefier::get_peta(double p0, double p3, double eta) const {
  return p3 * cosh(eta) - p0 * sinh(eta);
}

// smearing_kernel() deposits a droplet only in the step that contains
// tau_drop + tau_delay: tau - dtau/2 <= tau_drop + tau_delay < tau + dtau/2.
// The extra 1e-3 fm covers tau reaching get_source() as a float.
bool CausalLiquefier::droplet_may_contribute(const Droplet &drop_i,
                                             double tau_lo,
                                             double tau_hi) const {
  const double tau_deposit = drop_i.get_xmu()[0] + tau_delay;
  const double margin = deposit_half_width();
  return tau_deposit >= tau_lo - margin && tau_deposit <= tau_hi + margin;
}

// The step schedule.  A step ending at tau is the late one when tau lies
// after the switch; a step starting at tau when tau lies at or after it.
double CausalLiquefier::step_before(double tau) const {
  if (dtau_late_ > 0. && tau_switch_ > 0. && tau > tau_switch_ + 1e-9)
    return dtau_late_;
  return dtau0_;
}

double CausalLiquefier::step_from(double tau) const {
  if (dtau_late_ > 0. && tau_switch_ > 0. && tau >= tau_switch_ - 1e-9)
    return dtau_late_;
  return dtau0_;
}

// [lo, hi) of the query at tau: half the step before it on the left, half
// the step from it on the right.  With a constant step this is
// [tau - dtau/2, tau + dtau/2), as before.
void CausalLiquefier::deposit_window(double tau, double &lo, double &hi) const {
  lo = tau - 0.5 * step_before(tau);
  hi = tau + 0.5 * step_from(tau);
}

// The hydro's query times along the schedule, for the normalization
// (LiquefierBase::sampled_flux): a constant step without one.
double CausalLiquefier::query_time(double tau, double dtau_in, int k) const {
  if (dtau_late_ <= 0. || tau_switch_ <= 0.)
    return tau + k * dtau_in;
  double t = tau;
  for (int i = 0; i < k; i++)
    t += step_from(t);
  for (int i = 0; i > k; i--)
    t -= step_before(t);
  return t;
}

// For debug, Change tau_delay
void CausalLiquefier::set_t_delay(double new_tau_delay) {
  tau_delay = new_tau_delay;
  std::lock_guard<std::mutex> lock(tables_mutex_);
  tables_2d_.clear();
}

// ── 2D mode ────────────────────────────────────────────────────────────────
namespace {
// Gauss-Legendre nodes and weights on [-1, 1]
struct GaussLegendre {
  std::vector<double> x, w;
  explicit GaussLegendre(int n) : x(n), w(n) {
    for (int i = 0; i < n; i++) {
      double z = cos(M_PI * (i + 0.75) / (n + 0.5)), dp = 1.0;
      for (int it = 0; it < 100; it++) {
        double p0 = 1.0, p1 = z;
        for (int k = 2; k <= n; k++) {
          const double p2 = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
          p0 = p1;
          p1 = p2;
        }
        dp = n * (z * p1 - p0) / (z * z - 1.0);
        const double dz = p1 / dp;
        z -= dz;
        if (std::abs(dz) < 1e-15)
          break;
      }
      x[i] = z;
      w[i] = 2.0 / ((1.0 - z * z) * dp * dp);
    }
  }
};
const GaussLegendre &gl_smooth() {
  static const GaussLegendre g(64);
  return g;
}
const GaussLegendre &gl_front() {
  static const GaussLegendre g(32);
  return g;
}
}  // namespace

void CausalLiquefier::kernel_2d(double tau, double tau_d, double rho, double &a,
                                double &c) const {
  const Kernel2D k = kernel_2d_moments(tau, tau_d, rho);
  a = k.a;
  c = k.c;
}

CausalLiquefier::Kernel2D CausalLiquefier::kernel_2d_moments(double tau,
                                                             double tau_d,
                                                             double rho) const {
  Kernel2D out;
  if (!(tau > tau_d) || !(tau_d >= 0.0))
    return out;
  // f > 0 inside the causal cone r < c_diff dt, at eta' (even, decreasing in
  // |eta'| where it is positive since rho < tau)
  auto f = [&](double e) {
    const double sh = sinh(e);
    return c_diff * (tau * cosh(e) - tau_d) -
           sqrt(rho * rho + tau * tau * sh * sh);
  };
  if (!(f(0.0) > 0.0))
    return out;
  auto bisect = [](auto &&g, double lo, double hi) {
    for (int it = 0; it < 80; it++) {
      const double mid = 0.5 * (lo + hi);
      if (g(mid) > 0.0)
        lo = mid;
      else
        hi = mid;
    }
    return 0.5 * (lo + hi);
  };
  double hi = 0.05;
  while (f(hi) > 0.0 && hi < 30.0)
    hi *= 2.0;
  const double e1 = bisect(f, 0.0, hi);
  // the wave front's shell: c_diff dt - r_w <= r < c_diff dt
  auto h = [&](double e) {
    const double dt = tau * cosh(e) - tau_d;
    return f(e) - std::min(width_delta, c_diff * dt);
  };
  const double e0 = h(0.0) > 0.0 ? bisect(h, 0.0, e1) : 0.0;

  // n.j at eta' (per unit Cartesian volume and time, / dtau as in 3D), from
  // the smooth part or the wave front
  auto jtau = [&](double e, bool front) {
    const double ch = cosh(e), sh = sinh(e);
    const double dt = tau * ch - tau_d;
    const double z = tau * sh;
    const double r = sqrt(rho * rho + z * z);
    const double damp = dumping(dt);
    const double rh = damp * (front ? rho_delta(dt, r) : rho_smooth(dt, r));
    const double jr = damp * (front ? j_delta(dt, r) : j_smooth(dt, r));
    const double jz = r > DBL_MIN ? (z / r) * jr : 0.0;
    return (rh * ch - jz * sh) / dtau;
  };
  double sa = 0.0, sc = 0.0, sb = 0.0, sbc = 0.0, ss = 0.0;
  auto add = [&](double e, double v) {
    const double ch = cosh(e);
    sa += v;
    sc += v * ch;
    sb += v * e * e;
    sbc += v * e * e * ch;
    ss += v * e * sinh(e);
  };
  {
    const auto &g = gl_smooth();
    const double half = 0.5 * e1;
    for (std::size_t i = 0; i < g.x.size(); i++) {
      const double e = half * (g.x[i] + 1.0);
      add(e, g.w[i] * half * jtau(e, false));
    }
  }
  if (e1 > e0) {
    const auto &g = gl_front();
    const double half = 0.5 * (e1 - e0);
    for (std::size_t i = 0; i < g.x.size(); i++) {
      const double e = e0 + half * (g.x[i] + 1.0);
      add(e, g.w[i] * half * jtau(e, true));
    }
  }
  // eta' < 0 alike (every integrand here is even in eta')
  out.a = 2.0 * sa;
  out.c = 2.0 * sc;
  out.b = 2.0 * sb;
  out.bc = 2.0 * sbc;
  out.s1 = 2.0 * ss;
  return out;
}

std::shared_ptr<const CausalLiquefier::Table2D>
CausalLiquefier::kernel_2d_table(double tau, double tau_d) const {
  const auto key =
      std::make_pair(std::llround(tau * 1e6), std::llround(tau_d * 1e6));
  {
    std::lock_guard<std::mutex> lock(tables_mutex_);
    auto it = tables_2d_.find(key);
    if (it != tables_2d_.end())
      return it->second;
  }
  auto t = std::make_shared<Table2D>();
  t->tau = tau;
  t->tau_d = tau_d;
  t->rho_max = (tau > tau_d) ? c_diff * (tau - tau_d) : 0.0;
  const int n = n_rho_2d_;
  t->drho = t->rho_max / n;
  t->k.assign(n, Kernel2D());
  if (t->rho_max > 0.0) {
    for (int i = 0; i < n; i++)
      t->k[i] = kernel_2d_moments(tau, tau_d, (i + 0.5) * t->drho);
  }
  std::lock_guard<std::mutex> lock(tables_mutex_);
  auto res = tables_2d_.emplace(key, t);
  return res.first->second;
}

void CausalLiquefier::lookup_2d(const Table2D &t, double rho, double &a,
                                double &c) {
  const Kernel2D k = lookup_2d(t, rho);
  a = k.a;
  c = k.c;
}

CausalLiquefier::Kernel2D CausalLiquefier::lookup_2d(const Table2D &t,
                                                     double rho) {
  Kernel2D out;
  const int n = static_cast<int>(t.k.size());
  if (n == 0 || !(rho < t.rho_max))
    return out;
  auto mix = [](const Kernel2D &p, const Kernel2D &q, double f, double g) {
    Kernel2D r;
    r.a = f * p.a + g * q.a;
    r.c = f * p.c + g * q.c;
    r.b = f * p.b + g * q.b;
    r.bc = f * p.bc + g * q.bc;
    r.s1 = f * p.s1 + g * q.s1;
    return r;
  };
  const double u = rho / t.drho - 0.5;  // in units of the nodes
  if (u <= 0.0)
    return t.k[0];
  const int i = static_cast<int>(u);
  const double f = u - i;
  if (i >= n - 1) {
    // between the last node (u = n - 1) and rho_max (u = n - 1/2), where the
    // kernel's eta' range closes: linearly to 0
    const double s = std::max(0.0, 1.0 - 2.0 * (u - (n - 1)));
    return mix(t.k[n - 1], Kernel2D(), s, 0.0);
  }
  return mix(t.k[i], t.k[i + 1], 1.0 - f, f);
}

void CausalLiquefier::smearing_kernel_weighted(
    Jetscape::real tau, Jetscape::real x, Jetscape::real y, Jetscape::real eta,
    const Droplet &drop_i, const DropletWeight &w,
    std::array<Jetscape::real, 4> &jmu) const {
  if (!boost_invariant() || !w.needs_kernel()) {
    LiquefierBase::smearing_kernel_weighted(tau, x, y, eta, drop_i, w, jmu);
    return;
  }
  jmu = {0.0, 0.0, 0.0, 0.0};
  const auto xd = drop_i.get_xmu();
  const auto p = drop_i.get_pmu();
  double win_lo, win_hi;
  deposit_window(tau, win_lo, win_hi);
  if (!(win_lo <= xd[0] + tau_delay && win_hi > xd[0] + tau_delay))
    return;
  const double eta_d = std::isfinite(xd[3]) ? xd[3] : 0.0;
  const double ddx = x - xd[1], ddy = y - xd[2];
  const Kernel2D k =
      lookup_2d(*kernel_2d_table(tau, xd[0]), std::sqrt(ddx * ddx + ddy * ddy));
  const double ptau = get_ptau(p[0], p[3], eta_d);
  if (w.eta_current) {
    // the first moment about eta_c of tau J^eta: u int J^eta (0) + int eta'
    // tau J^eta = -p^tau(eta_d) s1
    jmu[3] = -k.s1 * ptau;
    return;
  }
  double u = eta_d - w.eta_c;
  if (w.side > 0 && !(u > 0.0))
    return;
  if (w.side < 0) {
    if (!(u < 0.0))
      return;
    u = -u;
  }
  // sum over even j of binom(p, j) u^(p - j) m_j, m_0 and m_2 (higher kernel
  // moments are not tabulated)
  const int n = w.power;
  double fa = 0.0, fb = 0.0;  // the coefficients of m_0 and m_2
  fa = std::pow(u, n);
  if (n >= 2)
    fb = 0.5 * n * (n - 1) * std::pow(u, n - 2);
  jmu[0] = (fa * k.c + fb * k.bc) * ptau;
  jmu[1] = (fa * k.a + fb * k.b) * p[1];
  jmu[2] = (fa * k.a + fb * k.b) * p[2];
  jmu[3] = 0.0;
}

int CausalLiquefier::get_n_tables_2d() const {
  std::lock_guard<std::mutex> lock(tables_mutex_);
  return static_cast<int>(tables_2d_.size());
}

void CausalLiquefier::on_hydro_grid() {
  if (boost_invariant() && frame_ != Frame::BJORKEN) {
    JSWARN << "<CausalLiquefier><frame> is " << get_frame()
           << ": a 2+1D (boost-invariant) hydro needs the Bjorken frame, in "
              "which the kernel integrated over eta_s does not depend on the "
              "droplet's rapidity.";
    exit(1);
  }
  if (boost_invariant())
    JSINFO << "<CausalLiquefier> 2D mode: each droplet deposits its kernel "
              "integrated over eta_s (per unit eta_s), J^eta = 0, "
           << n_rho_2d_ << " radial nodes per (tau, tau_d)";
}

double CausalLiquefier::flux_density_2d(Jetscape::real tau, Jetscape::real x,
                                        Jetscape::real y,
                                        const Droplet &unit) const {
  const auto xd = unit.get_xmu();
  double win_lo, win_hi;
  deposit_window(tau, win_lo, win_hi);
  if (!(win_lo <= xd[0] + tau_delay && win_hi > xd[0] + tau_delay))
    return 0.0;
  const double ddx = x - xd[1], ddy = y - xd[2];
  return lookup_2d(*kernel_2d_table(tau, xd[0]),
                   std::sqrt(ddx * ddx + ddy * ddy))
      .a;
}

void CausalLiquefier::ClearTask() {
  LiquefierBase::ClearTask();
  std::lock_guard<std::mutex> lock(tables_mutex_);
  tables_2d_.clear();
}

};  // namespace Jetscape
