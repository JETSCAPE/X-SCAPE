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

#ifndef JETSCAPEHEPMCCONVENTIONS_H
#define JETSCAPEHEPMCCONVENTIONS_H

/**
 * @file JetScapeHepMCConventions.h
 * @brief Status codes and units shared by the HepMC3 writers.
 *
 * Statuses follow the HepMC3 convention (arXiv:1912.08005, appendix A):
 * 1 final, 2 decayed, 3 documentation, 4 beam, 11-200 generator specific.
 *
 * - Every hadron a module hands over counts as final (status 1), whatever
 *   status the module gave it; the module's own code is kept as the particle
 *   attribute "js_status" (optional, <Writer><HepMC><module_status>).
 * - Holes (negative pstat) are never status 1 or 2: a hole hadron is
 *   kHoleHadron (a decayed one kHoleHadronDecayed), on its own vertex, so
 *   standard Rivet projections (FinalState: status 1; UnstableParticles:
 *   status 2) ignore them and a hole-aware analysis selects them by status.
 * - A hole parton that ends a shower is kHoleParton (3) when the event holds
 *   no hole hadrons, i.e. its hole was not hadronized (iColored, a parton-
 *   level run, take_recoil off). This is JEWEL's convention for the thermal
 *   momenta of its scattering centres, which its Rivet projections
 *   (SubtractedJewelEvent) subtract. When the holes were hadronized, the hole
 *   partons are intermediate (status 11) and the hole hadrons carry them.
 * - Positions: X-SCAPE works in fm; HepMC3 offers only mm or cm, so the
 *   writers declare mm and scale every position by kFmToMm.
 */

#include <memory>
#include <utility>
#include <vector>

#include "HepMC3/Attribute.h"
#include "HepMC3/GenEvent.h"
#include "HepMC3/GenParticle.h"
#include "HepMC3/GenVertex.h"

namespace Jetscape {
namespace HepMCConventions {

constexpr int kFinal = 1;
constexpr int kHoleParton = 3;
constexpr int kHoleHadron = 120;
constexpr int kHoleHadronDecayed = 121;

/// 1 fm = 1e-12 mm
constexpr double kFmToMm = 1e-12;

/// A hole hadron: hadronizers mark negative hadrons with a negative status
/// (Colorless -1, Hybrid -811 ... -822; Afterburner.cc uses the same rule).
inline bool IsHole(int pstat) { return pstat < 0; }

/// A hole parton: status -1 exactly. Other negative parton statuses are not
/// holes, e.g. the liquefier's absorbed partons (-13) and absorbed holes (-17).
inline bool IsHoleParton(int pstat) { return pstat == -1; }

/// HepMC3 status of a hadron a module handed over (all of them are final).
inline int HadronStatus(int pstat) {
  return IsHole(pstat) ? kHoleHadron : kFinal;
}

/**
 * @brief The per-event hadron and hole bookkeeping both HepMC3 writers share.
 *
 * Hadrons hang from one hadronization vertex, hole hadrons from a second one
 * (each with a dummy incoming particle: hadrons have no unique parton
 * mother). Hole partons that end a shower are collected and get their status
 * in Finish(), once the event shows whether its holes were hadronized.
 * Attributes need the particles inside the event, so they are set in Finish()
 * too, after the writer has added its vertices.
 */
class HadronRecord {
 public:
  /// Keep each hadron's module status as the "js_status" attribute.
  bool write_module_status = true;

  /// Attach one hadron; returns its HepMC3 status.
  int AddHadron(int pstat, const HepMC3::GenParticlePtr &hepmc,
                std::vector<HepMC3::GenVertexPtr> &vertices) {
    const int status = HadronStatus(pstat);
    hepmc->set_status(status);
    HepMC3::GenVertexPtr &v =
        (status == kHoleHadron) ? hole_vertex_ : hadron_vertex_;
    if (!v) {
      // dummy position at a late time (100 fm), dummy mother
      v = std::make_shared<HepMC3::GenVertex>(
          HepMC3::FourVector(0, 0, 0, 100. * kFmToMm));
      v->add_particle_in(std::make_shared<HepMC3::GenParticle>(
          HepMC3::FourVector(0, 0, 0, 0), 0, 0));
      vertices.push_back(v);
    }
    v->add_particle_out(hepmc);
    if (write_module_status && pstat != 0 && pstat != status)
      module_status_.emplace_back(hepmc, pstat);
    return status;
  }

  /// A hole parton that ends a shower; its status is set in Finish().
  void AddFinalHoleParton(const HepMC3::GenParticlePtr &hepmc) {
    final_hole_partons_.push_back(hepmc);
  }

  bool HasHadrons() const { return hadron_vertex_ || hole_vertex_; }
  bool HasHoleHadrons() const { return static_cast<bool>(hole_vertex_); }

  /// After the writer added its vertices to evt, before it promotes final
  /// partons: hole-parton statuses and the module-status attributes.
  void Finish() {
    const int hole_parton_status = HasHoleHadrons() ? 11 : kHoleParton;
    for (auto &p : final_hole_partons_)
      p->set_status(hole_parton_status);
    for (auto &ps : module_status_)
      ps.first->add_attribute(
          "js_status", std::make_shared<HepMC3::IntAttribute>(ps.second));
  }

  void Clear() {
    hadron_vertex_ = nullptr;
    hole_vertex_ = nullptr;
    final_hole_partons_.clear();
    module_status_.clear();
  }

 private:
  HepMC3::GenVertexPtr hadron_vertex_, hole_vertex_;
  std::vector<HepMC3::GenParticlePtr> final_hole_partons_;
  std::vector<std::pair<HepMC3::GenParticlePtr, int>> module_status_;
};

}  // namespace HepMCConventions
}  // namespace Jetscape

#endif
