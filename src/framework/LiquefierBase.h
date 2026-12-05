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

#ifndef LIQUEFIERBASE_H
#define LIQUEFIERBASE_H

#include "JetClass.h"
#include "sigslot.h"
#include "FluidCellInfo.h"

#include <array>
#include <cmath>
#include <string>
#include <vector>

/// Defined since LiquefierBase normalizes each droplet on the hydro grid
/// (set_hydro_grid(), normalize_active_droplets(), get_droplet_flux()), so
/// code built against older headers can test for it.
#define XSCAPE_LIQUEFIER_GRID_NORMALIZATION 1
/// Droplet carries the background fluid at its creation point
/// (get_vfluid()/get_efluid(), filled by LiquefierBase::add_hydro_sources).
#define XSCAPE_DROPLET_FLUID 1
#include "RealType.h"

namespace Jetscape {

/**
 * @brief Represents a localized energy-momentum contribution from a parton to
 * the fluid medium.
 *
 * In the JETSCAPE framework, a Droplet is a conceptual object used to bridge
 * the gap between discrete partonic information and continuous hydrodynamic
 * fields. Each droplet represents a localized "chunk" of energy and momentum to
 * be deposited into the hydrodynamic grid.
 */

class Droplet {
 private:
  std::array<Jetscape::real, 4> xmu;  ///< Position 4-vector
  std::array<Jetscape::real, 4> pmu;  ///< Momentum 4-vector
  /// The background fluid's velocity (lab Cartesian vx, vy, vz) where the
  /// droplet was made, and its energy density [GeV/fm^3] there; efluid < 0:
  /// not looked up (no hydro connected, or a droplet added by hand).
  std::array<Jetscape::real, 3> vfluid = {0., 0., 0.};
  Jetscape::real efluid = -1.;

 public:
  /**
   * @brief Default constructor.
   *
   * Constructs an uninitialized droplet. The position and momentum vectors will
   * contain undefined values until explicitly set.
   */
  Droplet() = default;

  /**
   * @brief Construct a droplet from given position and momentum vectors.
   *
   * @param x_in The initial position 4-vector.
   * @param p_in The initial momentum 4-vector.
   */
  Droplet(std::array<Jetscape::real, 4> x_in,
          std::array<Jetscape::real, 4> p_in) {
    xmu = x_in;
    pmu = p_in;
  }

  /**
   * @brief Destructor.
   */
  ~Droplet(){};

  /**
   * @brief Get the position 4-vector of the droplet.
   *
   * @return A copy of the position vector.
   */
  std::array<Jetscape::real, 4> get_xmu() const { return (xmu); }

  /**
   * @brief Get the momentum 4-vector of the droplet.
   *
   * @return A copy of the momentum vector.
   */
  std::array<Jetscape::real, 4> get_pmu() const { return (pmu); }

  /// The same droplet with another four-momentum (its fluid is kept).
  Droplet with_pmu(std::array<Jetscape::real, 4> p_in) const {
    Droplet d = *this;
    d.pmu = p_in;
    return d;
  }

  /// The background fluid at the droplet's creation point: lab Cartesian
  /// velocity and energy density (e < 0: unknown).
  void set_fluid(std::array<Jetscape::real, 3> v, Jetscape::real e) {
    vfluid = v;
    efluid = e;
  }
  std::array<Jetscape::real, 3> get_vfluid() const { return vfluid; }
  Jetscape::real get_efluid() const { return efluid; }
};

/**
 * @brief Base class for converting partonic energy/momentum into hydrodynamic
 * sources ("liquefying").
 */
/**
 * @brief The hydro's computational grid: cell centres x_min + i dx (i < nx),
 * the same in y and eta.  Set by the hydro that samples get_source(), so the
 * liquefier can normalize each droplet on exactly the cells it is sampled at
 * (see LiquefierBase::normalize_active_droplets()).
 */
/// boost_invariant: a 2+1D hydro (one eta cell).  Its source is per unit
/// eta_s: the liquefier then deposits each droplet's kernel integrated over
/// eta_s (CausalLiquefier's 2D mode), neta = 1, deta = 1 and eta_min = 0 by
/// convention, and the cells' eta is not looked at.
struct HydroGrid {
  int nx = 0, ny = 0, neta = 0;
  double x_min = 0., y_min = 0., eta_min = 0.;
  double dx = 0., dy = 0., deta = 0.;
  bool boost_invariant = false;
  bool valid() const {
    if (boost_invariant)
      return nx > 0 && ny > 0 && neta == 1 && dx > 0. && dy > 0.;
    return nx > 0 && ny > 0 && neta > 1 && dx > 0. && dy > 0. && deta > 0.;
  }
  bool operator==(const HydroGrid &o) const {
    return nx == o.nx && ny == o.ny && neta == o.neta && x_min == o.x_min &&
           y_min == o.y_min && eta_min == o.eta_min && dx == o.dx &&
           dy == o.dy && deta == o.deta && boost_invariant == o.boost_invariant;
  }
};

/// Defined since a hydro instance can weight the droplets it receives by a
/// power of their rapidity (DropletWeight; the 2+1D moment legs) and
/// HydroGrid has boost_invariant (the liquefier's 2D mode).
#define XSCAPE_LIQUEFIER_DROPLET_WEIGHT 1

/**
 * @brief A weight per droplet in its rapidity eta_d, for the moment legs of
 * the 2+1D wake: the hydro instance that holds it receives each droplet's
 * source times w(eta_d), with u = eta_d - eta_c,
 *   side  0: u^power                     (power 0: 1, every droplet whole)
 *   side +1: u^power where u > 0, else 0
 *   side -1: (-u)^power where u < 0, else 0
 * so that every weight is >= 0 except an odd power with side 0.
 */
struct DropletWeight {
  int power = 0;
  int side = 0;
  double eta_c = 0.0;
  //! kernel_moments: in a liquefier's 2D mode, the exact eta-moment of each
  //! droplet's 3D source about eta_c (its kernel's own eta width included)
  //! instead of w(eta_d) times its eta-integral; matters for power >= 2.
  bool kernel_moments = false;
  //! eta_current: the first moment about eta_c of the source's tau J^eta (in
  //! J's eta component; the other components 0), for the second-moment
  //! solver.
  bool eta_current = false;
  bool trivial() const { return power == 0 && side == 0 && !eta_current; }
  //! whether the weight needs the liquefier's kernel, not only w(eta_d)
  bool needs_kernel() const {
    return eta_current || (kernel_moments && power >= 2);
  }
  double operator()(double eta_d) const {
    if (!std::isfinite(eta_d))
      eta_d = 0.0;  // a droplet at the vertex (tau = 0): eta 0, as deposited
    double u = eta_d - eta_c;
    if (side > 0 && !(u > 0.0))
      return 0.0;
    if (side < 0) {
      if (!(u < 0.0))
        return 0.0;
      u = -u;
    }
    double w = 1.0;
    for (int k = 0; k < power; k++)
      w *= u;
    return w;
  }
  /// "1", "eta+", "eta-", "eta2", "eta3+", ... (see parse()).
  std::string name() const {
    if (trivial())
      return "1";
    std::string s = "eta";
    if (power != 1)
      s += std::to_string(power);
    if (side > 0)
      s += "+";
    if (side < 0)
      s += "-";
    return s;
  }
  /// From "1" (or empty), "eta" / "eta1" (u), "eta+" / "eta-" (u > 0 / u < 0
  /// only, |u|), "etaN", "etaN+", "etaN-".  false: not one of these.
  static bool parse(const std::string &text, DropletWeight &w) {
    std::string t;
    for (char c : text)
      if (c != ' ' && c != '\t' && c != '\n' && c != '\r')
        t += c;
    w = DropletWeight();
    if (t.empty() || t == "1")
      return true;
    if (t.compare(0, 3, "eta") != 0)
      return false;
    std::size_t i = 3;
    int n = 0;
    bool digits = false;
    while (i < t.size() && t[i] >= '0' && t[i] <= '9') {
      n = 10 * n + (t[i] - '0');
      digits = true;
      i++;
    }
    w.power = digits ? n : 1;
    if (i < t.size() && (t[i] == '+' || t[i] == '-')) {
      w.side = t[i] == '+' ? 1 : -1;
      i++;
    }
    if (i != t.size() || w.power < 0 || w.power > 8 ||
        (w.power == 0 && w.side != 0))
      return false;
    return true;
  }
};

/// Energy-weighted rapidity statistics of an event's droplets (those with
/// E > 0): their number and energy, the mean eta_d (the moment legs' eta_c)
/// and its variance.
struct DropletEtaStats {
  int n = 0;
  double sum_e = 0.0;
  double eta_mean = 0.0;
  double eta_var = 0.0;
};

class LiquefierBase {
 private:
  std::vector<Droplet>
      dropletlist;  ///< List of droplets representing source contributions

  // ── normalization on the hydro grid ─────────────────────────────────────
  // The hydro samples get_source() once per cell centre and step, and adds
  // tau dtau dx dy deta J^mu per cell.  For a kernel that is not resolved by
  // the grid that sum is not the droplet's four-momentum (it can be 0 or
  // several times it).  Each droplet is therefore scaled by 1/flux, flux =
  // the sampled sum of its kernel (sampled_flux()), before it deposits.
  HydroGrid hydro_grid_;
  bool normalize_on_grid_ = true;     ///< <Liquefier><normalize_on_hydro_grid>
  std::vector<double> droplet_norm_;  ///< per droplet: 1/flux (1: not yet)
  std::vector<double> droplet_flux_;  ///< per droplet: flux (-1: not yet)
  /// A droplet whose kernel misses every cell centre (flux 0) is deposited
  /// whole into the cell nearest to it, at its deposit query time.
  struct PointDeposit {
    int idx;
    double tau_q, dtau, x, y, eta;
  };
  std::vector<PointDeposit> point_deposits_;
  int n_normalized_ = 0, n_point_ = 0, n_lost_ = 0;
  double E_droplets_ = 0., E_sampled_ = 0.;  // normalized droplets only
  double flux_min_ = 1e300, flux_max_ = 0.;
  bool in_light_cone(Jetscape::real tau, Jetscape::real x, Jetscape::real y,
                     Jetscape::real eta, const Droplet &drop_i) const;
  void reset_normalization();
  /// sampled_flux() on a boost-invariant grid
  double sampled_flux_2d(const Droplet &drop_i, double tau, double dtau,
                         double *tau_q_out) const;
  /// A point deposit's source (tau-eta components, per unit tau dtau dx dy
  /// deta; in 2D per unit tau dtau dx dy with J^eta = 0) times w_drop, the
  /// droplet's weight; the caller checks that the cell is the deposit's.
  void point_deposit_source(const PointDeposit &pd, double w_drop,
                            double out[4]) const;
  /// whether a cell centre is a point deposit's cell
  bool point_deposit_cell(const PointDeposit &pd, Jetscape::real x,
                          Jetscape::real y, Jetscape::real eta) const;
  /// Indices into dropletlist of the droplets that can contribute to a query
  /// time in [active_tau_lo_, active_tau_hi_]; see prepare_active_droplets().
  /// An empty window (lo > hi) means not prepared: get_source() then loops
  /// over every droplet.
  std::vector<int> active_droplets_;
  double active_tau_lo_ = 1.;
  double active_tau_hi_ = 0.;
  bool GetHydroCellSignalConnected;  ///< Flag for whether signal connection to
                                     ///< hydro exists
  const int drop_stat;               ///< Droplet statistics
  const int miss_stat;               ///< Missed parton statistics
  const int neg_stat;                ///< Negative energy statistics
  const Jetscape::real
      hydro_source_abs_err;  ///< Error tolerance for hydro sources
  /// A vertex whose 4-momentum mismatch exceeds this fraction of its incoming
  /// energy is reported; smaller ones only get the p_missing parton.
  const double e_mom_rel_tol;
  bool
      threshold_energy_switch;  ///< Whether to apply energy threshold filtering
  double e_threshold;           ///< Energy threshold value

 public:
  /**
   * @brief Constructor.
   */
  LiquefierBase();

  /**
   * @brief Destructor that clears droplet list.
   */
  ~LiquefierBase() { ClearTask(); }

  /**
   * @brief Add a droplet to the internal list.
   * @param droplet_in Droplet to add
   */
  void add_a_droplet(Droplet droplet_in) {
    dropletlist.push_back(droplet_in);
    droplet_norm_.push_back(1.0);
    droplet_flux_.push_back(-1.0);
    invalidate_active_droplets();
  }

  /// The grid the hydro samples get_source() on; a different grid discards
  /// the normalizations computed so far.  A boost-invariant grid switches the
  /// liquefier to its 2D mode (on_hydro_grid() lets a liquefier check that it
  /// has one).
  void set_hydro_grid(const HydroGrid &grid);
  const HydroGrid &get_hydro_grid() const { return hydro_grid_; }
  /// Whether the hydro is 2+1D (its grid is boost invariant): the source is
  /// then per unit eta_s, the droplets' kernels integrated over eta_s.
  bool boost_invariant() const { return hydro_grid_.boost_invariant; }
  /// Called by set_hydro_grid() when the grid changes.
  virtual void on_hydro_grid() {}

  /// Energy-weighted rapidity statistics of the droplets in the list now (E >
  /// 0 only), e.g. the moment legs' eta_c once the energy loss is done.
  DropletEtaStats droplet_eta_stats() const;

  /// Switch the normalization on the hydro grid on or off (off: every
  /// droplet deposits what its point-sampled kernel sums to, as before).
  void set_normalize_on_hydro_grid(bool on) { normalize_on_grid_ = on; }
  bool get_normalize_on_hydro_grid() const { return normalize_on_grid_; }

  /// Whether this liquefier's source is kernel x p^mu, so that the sampled
  /// sum of the kernel is what a droplet deposits (CausalLiquefier: true).
  virtual bool normalizable_on_grid() const { return false; }

  /// The time a droplet deposits at (CausalLiquefier: tau_d + tau_delay).
  virtual double deposit_time(const Droplet &drop_i) const {
    return drop_i.get_xmu()[0];
  }
  /// smearing_kernel() is non-zero at a query time tau only for |tau -
  /// deposit_time()| within this (CausalLiquefier: its dtau / 2).
  virtual double deposit_half_width() const { return 0.0; }

  //! The hydro's time step: the one in effect (MUSIC can change it during a
  //! run, late_delta_tau) and the schedule of that change, for liquefiers
  //! whose deposition window depends on the step.  The defaults ignore it.
  virtual void set_hydro_step(double dtau) {}
  virtual void set_late_hydro_step(double dtau_late, double tau_switch) {}
  //! The hydro's query time k steps from tau (k may be negative) along the
  //! step schedule; the default is a constant step.
  virtual double query_time(double tau, double dtau, int k) const {
    return tau + k * dtau;
  }

  /**
   * @brief What the hydro receives from a droplet, as a fraction of its
   * four-momentum: sum over the query times tau_q = tau + k dtau near its
   * deposit time and over the cells of hydro_grid_ of tau_q dtau dx dy deta
   * (n . j), n . j from smearing_kernel() with a unit-energy droplet.
   * @param tau_q_out the query time nearest to the deposit (-1 if no query
   * time of this step reaches it yet).
   */
  double sampled_flux(const Droplet &drop_i, double tau, double dtau,
                      double *tau_q_out = nullptr) const;

  /// The 2D (boost-invariant) density sampled_flux() sums for a unit-energy
  /// droplet at rest in the lab: what the hydro receives per unit
  /// tau dtau dx dy (per unit eta_s) as a fraction of the droplet's lab
  /// energy.  The default takes the tau component of smearing_kernel() at
  /// eta 0; CausalLiquefier returns its eta-integrated kernel.
  virtual double flux_density_2d(Jetscape::real tau, Jetscape::real x,
                                 Jetscape::real y, const Droplet &unit) const {
    std::array<Jetscape::real, 4> j = {0.0, 0.0, 0.0, 0.0};
    smearing_kernel(tau, x, y, 0.0, unit, j);
    return j[0];
  }

  /**
   * @brief Normalize the droplets that deposit within reach of this step.
   *
   * Called once per hydro step, after prepare_active_droplets(), with the
   * step's tau and dtau (the query times are tau and tau + dtau).  Each
   * droplet is normalized once, before its first query: flux > 0 -> its
   * source is scaled by 1/flux; flux = 0 -> it is deposited whole into its
   * nearest cell; outside the grid -> it is lost (counted).
   */
  void normalize_active_droplets(double tau, double dtau);

  /// Sampled flux of droplet idx (-1 if not normalized yet).
  double get_droplet_flux(int idx) const { return droplet_flux_[idx]; }
  /// One-line summary of the normalization of this event's droplets.
  std::string normalization_summary() const;

  /**
   * @brief Restrict get_source() to the droplets that can contribute to a
   * query time in [tau_lo, tau_hi], e.g. one hydro time step with its
   * Runge-Kutta substeps.
   *
   * Uses droplet_may_contribute(). Queries outside the window, and any query
   * before the first call, still loop over every droplet, so a caller that
   * never prepares gets the unpruned result. Adding a droplet or clearing
   * the list drops the window.
   */
  void prepare_active_droplets(double tau_lo, double tau_hi);

  /// Drop the prepared window: get_source() loops over every droplet again.
  void invalidate_active_droplets() {
    active_droplets_.clear();
    active_tau_lo_ = 1.;
    active_tau_hi_ = 0.;
  }

  /// Droplets kept by the last prepare_active_droplets() call.
  int get_number_of_active_droplets() const {
    return static_cast<int>(active_droplets_.size());
  }

  /// Whether a window is prepared, i.e. get_source() at a query time inside
  /// [tau_lo, tau_hi] loops over the kept droplets only.  false after
  /// add_a_droplet() or ClearTask(), until the next prepare_active_droplets().
  bool active_droplets_prepared() const {
    return active_tau_lo_ <= active_tau_hi_;
  }

  /**
   * @brief Whether drop_i can give a non-zero smearing_kernel() for some
   * query time in [tau_lo, tau_hi]. Must never return false for a droplet
   * that contributes. The default keeps every droplet (no pruning).
   */
  virtual bool droplet_may_contribute(const Droplet &drop_i, double tau_lo,
                                      double tau_hi) const {
    return true;
  }

  /**
   * @brief Get number of droplet conversions performed.
   * @return Droplet statistic count
   */
  int get_drop_stat() const { return (drop_stat); }

  /**
   * @brief Get number of partons missed in processing.
   * @return Missed statistic count
   */
  int get_miss_stat() const { return (miss_stat); }

  /**
   * @brief Get number of partons with negative energy.
   * @return Negative statistic count
   */
  int get_neg_stat() const { return (neg_stat); }

  /**
   * @brief Get a specific droplet by index.
   * @param idx Index of the droplet
   * @return Droplet at that index
   */
  Droplet get_a_droplet(const int idx) const { return (dropletlist[idx]); }

  /**
   * @brief Check energy-momentum conservation between partons.
   * @param pIn Input partons
   * @param pOut Output partons
   */
  void check_energy_momentum_conservation(const std::vector<Parton> &pIn,
                                          std::vector<Parton> &pOut);

  /**
   * @brief Apply filtering to remove partons based on criteria.
   * @param pOut Partons to be filtered in-place
   */
  void filter_partons(std::vector<Parton> &pOut);

  /**
   * @brief Add hydrodynamic sources based on input/output partons.
   * @param pIn Input partons
   * @param pOut Output partons
   * @param sink If given, the droplet goes there instead of into the list
   * (parallel showers: JetEnergyLoss collects its own and hands them over with
   * add_a_droplet after all showers are done, in the order of the showers).
   * Nothing else of the liquefier is written then, so showers may call it
   * concurrently.
   */
  void add_hydro_sources(std::vector<Parton> &pIn, std::vector<Parton> &pOut,
                         std::vector<Droplet> *sink = nullptr);

  // add hydro sources for hadrons is overriden in derived HadronicLiquefier
  // class
  /**
   * @brief Add hydrodynamic sources based on hadrons.
   * @note add hydro sources for hadrons is overriden in derived
   * HadronicLiquefier class
   * @param hIn Input hadrons
   */
  void add_hydro_sources_hadrons(std::vector<Hadron> &hIn){};

  /**
   * @brief Signal used to query hydro cell information.
   */
  sigslot::signal5<double, double, double, double,
                   std::unique_ptr<FluidCellInfo> &,
                   sigslot::multi_threaded_local>
      GetHydroCellSignal;

  /**
   * @brief Check if hydro cell signal is connected.
   * @return True if signal is connected
   */
  const bool get_GetHydroCellSignalConnected() {
    return GetHydroCellSignalConnected;
  }

  /**
   * @brief Set the signal connection flag.
   * @param connected Connection status
   */
  void set_GetHydroCellSignalConnected(bool m_GetHydroCellSignalConnected) {
    GetHydroCellSignalConnected = m_GetHydroCellSignalConnected;
  }

  /**
   * @brief Get number of droplets in the internal list.
   * @return Number of droplets
   */
  int get_dropletlist_size() const { return (dropletlist.size()); }

  /**
   * @brief Compute total energy from all droplets.
   * @return Total energy
   */
  Jetscape::real get_dropletlist_total_energy() const;

  /**
   * @brief Apply smearing kernel to a single droplet.
   * @param tau Proper time
   * @param x Transverse x
   * @param y Transverse y
   * @param eta Space-time rapidity
   * @param drop_i Droplet to smear
   * @param jmu Output source current 4-vector
   */
  virtual void smearing_kernel(Jetscape::real tau, Jetscape::real x,
                               Jetscape::real y, Jetscape::real eta,
                               const Droplet drop_i,
                               std::array<Jetscape::real, 4> &jmu) const {
    jmu = {0, 0, 0, 0};
  }

  /// smearing_kernel() for a weighted hydro instance whose weight
  /// needs_kernel() (see DropletWeight): the default is w(eta_d) times
  /// smearing_kernel() (and 0 for eta_current); CausalLiquefier's 2D mode
  /// gives the exact moments.
  virtual void smearing_kernel_weighted(
      Jetscape::real tau, Jetscape::real x, Jetscape::real y,
      Jetscape::real eta, const Droplet &drop_i, const DropletWeight &w,
      std::array<Jetscape::real, 4> &jmu) const {
    jmu = {0, 0, 0, 0};
    if (w.eta_current)
      return;
    smearing_kernel(tau, x, y, eta, drop_i, jmu);
    const double f = w(drop_i.get_xmu()[3]);
    for (auto &v : jmu)
      v = static_cast<Jetscape::real>(f * v);
  }

  /**
   * @brief Accumulate source term at a given space-time point.
   * @param tau Proper time
   * @param x Transverse x
   * @param y Transverse y
   * @param eta Space-time rapidity
   * @param jmu Output source current 4-vector
   */
  /// The source at one cell centre: every droplet's smearing_kernel(), each
  /// scaled by its normalization (see normalize_active_droplets()), plus the
  /// point deposits of droplets whose kernel misses every cell centre.
  void get_source(Jetscape::real tau, Jetscape::real x, Jetscape::real y,
                  Jetscape::real eta,
                  std::array<Jetscape::real, 4> &jmu) const {
    get_source(tau, x, y, eta, jmu, nullptr);
  }
  /// get_source() with each droplet weighted by weight(eta_d) (a moment leg;
  /// nullptr or a trivial weight: unweighted, bit for bit).
  void get_source(Jetscape::real tau, Jetscape::real x, Jetscape::real y,
                  Jetscape::real eta, std::array<Jetscape::real, 4> &jmu,
                  const DropletWeight *weight) const;

  /**
   * @brief get_source() for every cell of a grid at one query time.
   *
   * For a hydro that fills its whole grid at a time: instead of asking every
   * cell about every droplet, each droplet is evaluated only on the cells
   * inside its future light cone (a few hundred, where the grid has
   * millions).  The values are those of get_source(tau, x[ix], y[iy],
   * eta[ieta], .), bit for bit: the same tests and kernel calls with the
   * same arguments, each cell adding its droplets in the same order.
   *
   * @param tau Query time
   * @param x, y, eta Cell centres as the hydro computes them, ascending
   * @param cells Out: (ix, iy, ieta) of each cell with a non-zero source,
   * three entries per cell, each cell once; every other cell is exactly zero
   * @param jmu Out: the source of these cells, four entries per cell
   */
  void get_source_on_grid(Jetscape::real tau, const std::vector<double> &x,
                          const std::vector<double> &y,
                          const std::vector<double> &eta,
                          std::vector<int> &cells,
                          std::vector<Jetscape::real> &jmu) const {
    get_source_on_grid(tau, x, y, eta, cells, jmu, nullptr);
  }
  /// get_source_on_grid() with the droplets weighted (see get_source()).
  void get_source_on_grid(Jetscape::real tau, const std::vector<double> &x,
                          const std::vector<double> &y,
                          const std::vector<double> &eta,
                          std::vector<int> &cells,
                          std::vector<Jetscape::real> &jmu,
                          const DropletWeight *weight) const;

  /**
   * @brief Get hadronic source term at a given space-time point.
   * @note Functions for the hadronic droplet sources, overriden in derived
   * HadronicLiquefier class.
   * @param tau Proper time
   * @param x Transverse x
   * @param y Transverse y
   * @param eta Space-time rapidity
   * @param jmu Output source current 4-vector
   */
  void get_source_energy(const double tau, const double x, const double y,
                         const double eta, std::array<double, 4> &jmu) const {
    jmu = {0.0, 0.0, 0.0, 0.0};
  };

  /**
   * @brief Get baryon source term at a given space-time point.
   * @param tau Proper time
   * @param x Transverse x
   * @param y Transverse y
   * @param eta Space-time rapidity
   * @return Baryon source term
   */
  double get_source_rhob(const double tau, const double x, const double y,
                         const double eta) const {
    return 0.0;
  };

  /**
   * @brief Get charge source term at a given space-time point.
   * @param tau Proper time
   * @param x Transverse x
   * @param y Transverse y
   * @param eta Space-time rapidity
   * @return Charge source term
   */
  double get_source_rhoq(const double tau, const double x, const double y,
                         const double eta) const {
    return 0.0;
  };

  /**
   * @brief Get strangeness source term at a given space-time point.
   * @param tau Proper time
   * @param x Transverse x
   * @param y Transverse y
   * @param eta Space-time rapidity
   * @return Strangeness source term
   */
  double get_source_rhos(const double tau, const double x, const double y,
                         const double eta) const {
    return 0.0;
  };

  /**
   * @brief Clear all droplets from internal list.
   */
  virtual void ClearTask();
};

};  // namespace Jetscape

#endif  // LIQUEFIERBASE_H
