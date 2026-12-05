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
// Back-to-back gun: a dijet, or a photon / Z and its recoil parton

#ifndef PGUNDIJET_H
#define PGUNDIJET_H

#include "PGun.h"

#include <array>
#include <string>
#include <utility>
#include <vector>

//! Set when X-SCAPE has the PGunDiJet module.
#define PGUN_HAS_DIJET 1

/** Two objects per event, back to back in phi, from the origin: a dijet, or a
    photon / Z and its recoil parton (a "boson + jet" toy without ISR).

    <Hard><PGunDiJet> takes PGun's settings for the first object (the trigger):
    <pT>, <parID>, <rapidity>, <phi> (a number or "random", as in PGun), and
    the second object (the recoil) in <recoil>:

      <parID>  "auto" (default): the trigger's antiquark for a quark trigger
               (a colour singlet), a gluon for a gluon; for a photon or Z
               trigger the recoil's parID must be given.  Else 1..5, -1..-5
               or 21.
      <pT>     the recoil's pT [GeV] (default: the trigger's), or
      <xJ>     pT_recoil = xJ * pT_trigger (not with <pT>)
      <dy>     y_recoil = y_trigger + dy (default 0); the same as a
               pseudorapidity gap for massless partons
      phi_recoil = phi_trigger + pi (mod 2 pi).

    <points> "pT1 y1 pT2 dy ...": several (trigger pT, trigger y, recoil pT,
    dy) points, event i uses point i mod K (as PGun's <points>, with the same
    nReuseHydro rule); it overrides <pT>, <rapidity> and <recoil><pT|xJ|dy>.

    Trigger <parID>: 1..5, -1..-5, 21 (a dijet), 22 (a photon: handed over
    as a non-parton, which passes the energy loss and the liquefier untouched
    and the hadronization as a final particle) or 23 (a Z of the PDG mass,
    decayed isotropically in its rest frame to mu+ mu-, the two muons handed
    over like the photon; the decay's angles come from a generator seeded
    with the run's seed and the event number only).

    <fire> both (default) | first | second: hand over both objects, or only
    one, with exactly the kinematics of "both" (same seed, same events): the
    wakes of the two jets alone against the dijet's, a linearity test.

    Colour tags: a quark + antiquark pair and a gluon pair form a colour
    singlet; a lone parton gets PGun's tags, so that <fire>first reproduces
    PGun event by event; other pairs (q g, q q) cannot form a singlet with two
    partons and get separate tags (ColorlessHadronization, which the
    productions use for the fragments, does not use the tags).

    Like PGun, the vertex is the origin (a binary-collision point is drawn,
    for the same random numbers as PGun, and then not used), and pT2 != pT1
    leaves the event's pT unbalanced (a toy x_J; nothing compensates it).
*/
class PGunDiJet : public PGun {
 public:
  enum Fire { kFireBoth = 0, kFireFirst = 1, kFireSecond = 2 };

  //! One object of the current event: PDG id, pT, rapidity, phi.
  struct Object {
    int id = 0;
    double pt = 0.0, y = 0.0, phi = 0.0;
  };

  PGunDiJet();
  ~PGunDiJet();

  void InitTask();
  void ExecuteTask();

  // the settings
  int GetTriggerId() const { return trigger_id_; }
  //! 0 with <recoil><parID>auto (the current event's id: GetEventRecoil().id)
  int GetRecoilIdSetting() const { return recoil_id_; }
  bool IsBosonTrigger() const { return trigger_id_ == 22 || trigger_id_ == 23; }
  int GetFire() const { return fire_; }
  std::string GetFireName() const;
  //! <recoil><xJ> (<= 0: not given)
  double GetRecoilXJ() const { return recoil_xj_; }
  //! the recoil's (pT, dy) of point k
  double GetPointRecoilPt(int k) const { return recoil_points_.at(k).first; }
  double GetPointDy(int k) const { return recoil_points_.at(k).second; }

  // the current event
  const Object &GetEventTrigger() const { return trigger_; }
  const Object &GetEventRecoil() const { return recoil_; }
  //! the Z's muons (pid, px, py, pz, E), the mu- first; empty otherwise
  const std::vector<std::array<double, 5>> &GetEventLeptons() const {
    return leptons_;
  }

  //! the recoil id <recoil><parID>auto gives for trigger id `trigger`
  static int AutoRecoilId(int trigger);

 private:
  int trigger_id_ = 21;
  int recoil_id_ = 0;  // 0: auto
  double recoil_xj_ = -1.0;
  int fire_ = kFireBoth;
  //! (recoil pT, dy) per point, parallel to PGun's points_ (trigger pT, y)
  std::vector<std::pair<double, double>> recoil_points_;

  Object trigger_, recoil_;
  std::vector<std::array<double, 5>> leptons_;

  //! a parton (or photon, lepton) with PGun's kinematics: mass from Pythia's
  //! table, E = mT cosh(y), pz = mT sinh(y), at the origin
  std::shared_ptr<Parton> MakeParton(int id, double pt, double y, double phi,
                                     double *xLoc) const;
  //! the Z's decay to mu+ mu- (isotropic in its rest frame) -> leptons_
  void DecayZ(double pt, double y, double phi, int event);

  static RegisterJetScapeModule<PGunDiJet> reg;
};

#endif  // PGUNDIJET_H
