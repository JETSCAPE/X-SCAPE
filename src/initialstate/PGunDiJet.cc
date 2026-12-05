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
// Back-to-back gun: a dijet, or a photon / Z and its recoil parton (PGunDiJet.h)

#include "PGunDiJet.h"
#include "JetScapeParticles.h"
#include "JetScapeTaskSupport.h"
#include "Pythia8/Pythia.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>

using namespace Jetscape;

RegisterJetScapeModule<PGunDiJet> PGunDiJet::reg("PGunDiJet");

namespace {

const char *kBlock = "PGunDiJet";

bool IsQuark(int id) { return id >= 1 && id <= 5; }
bool IsAntiquark(int id) { return id <= -1 && id >= -5; }
bool IsColoured(int id) { return IsQuark(id) || IsAntiquark(id) || id == 21; }

std::string Lower(std::string s) {
  s.erase(std::remove_if(s.begin(), s.end(),
                         [](unsigned char c) { return std::isspace(c); }),
          s.end());
  std::transform(s.begin(), s.end(), s.begin(),
                 [](unsigned char c) { return std::tolower(c); });
  return s;
}

double ToDouble(std::string s, const std::string &what) {
  s.erase(std::remove_if(s.begin(), s.end(),
                         [](unsigned char c) { return std::isspace(c); }),
          s.end());
  try {
    size_t used = 0;
    double v = std::stod(s, &used);
    if (used != s.size())
      throw std::invalid_argument(s);
    return v;
  } catch (const std::exception &) {
    throw std::runtime_error("PGunDiJet: " + what + " takes a number, got '" + s + "'");
  }
}

int ToId(const std::string &s, const std::string &what) {
  double v = ToDouble(s, what);
  if (v != std::floor(v))
    throw std::runtime_error("PGunDiJet: " + what + " takes a PDG id, got '" + s + "'");
  return static_cast<int>(v);
}

//! PGun's colour tags for a lone parton (PGun.cc), so <fire>first or second
//! reproduces a PGun event
void SetPGunColours(Parton &p) {
  const int id = p.pid();
  p.set_color(id > 0 ? 100 : 0);
  p.set_anti_color((id > 0 || id == 21) ? 0 : 101);
  p.set_max_color(102);
}

}  // namespace

PGunDiJet::PGunDiJet() : PGun() { SetId("PGunDiJet"); }

PGunDiJet::~PGunDiJet() {}

std::string PGunDiJet::GetFireName() const {
  return fire_ == kFireFirst ? "first" : (fire_ == kFireSecond ? "second" : "both");
}

int PGunDiJet::AutoRecoilId(int trigger) {
  if (IsQuark(trigger) || IsAntiquark(trigger))
    return -trigger;  // q -> qbar, qbar -> q: a colour singlet
  if (trigger == 21)
    return 21;
  return 0;  // a photon or Z: no automatic choice
}

void PGunDiJet::InitTask() {
  auto text = [this](std::initializer_list<const char *> path) {
    return GetXMLElementText(path, false);
  };

  // the trigger (first object)
  fixed_pT = GetXMLElementDouble({"Hard", kBlock, "pT"});
  trigger_id_ = ToId(text({"Hard", kBlock, "parID"}), "<parID>");
  if (!(IsColoured(trigger_id_) || trigger_id_ == 22 || trigger_id_ == 23))
    throw std::runtime_error("PGunDiJet: <parID> is 1..5, -1..-5, 21, 22 (photon) or 23 (Z), "
                             "got " + std::to_string(trigger_id_));
  parID = trigger_id_;
  std::string y_text = text({"Hard", kBlock, "rapidity"});
  rapidity_ = y_text.empty() ? 0.0 : ToDouble(Lower(y_text), "<rapidity>");
  std::string phi_text = Lower(text({"Hard", kBlock, "phi"}));
  random_phi_ = (phi_text == "random");
  phi_ = (phi_text.empty() || random_phi_) ? 0.0 : ToDouble(phi_text, "<phi>");

  // the recoil (second object)
  std::string rid = Lower(text({"Hard", kBlock, "recoil", "parID"}));
  recoil_id_ = (rid.empty() || rid == "auto") ? 0 : ToId(rid, "<recoil><parID>");
  if (recoil_id_ != 0 && !IsColoured(recoil_id_))
    throw std::runtime_error("PGunDiJet: <recoil><parID> is auto, 1..5, -1..-5 or 21, got " +
                             std::to_string(recoil_id_));
  if (recoil_id_ == 0 && AutoRecoilId(trigger_id_) == 0)
    throw std::runtime_error("PGunDiJet: a photon or Z trigger needs <recoil><parID> "
                             "(1..5, -1..-5 or 21: the quark or gluon it recoils against)");
  std::string pt2_text = Lower(text({"Hard", kBlock, "recoil", "pT"}));
  std::string xj_text = Lower(text({"Hard", kBlock, "recoil", "xJ"}));
  std::string dy_text = Lower(text({"Hard", kBlock, "recoil", "dy"}));
  if (!pt2_text.empty() && !xj_text.empty())
    throw std::runtime_error("PGunDiJet: give <recoil><pT> or <recoil><xJ>, not both");
  const double pt2 = pt2_text.empty() ? -1.0 : ToDouble(pt2_text, "<recoil><pT>");
  recoil_xj_ = xj_text.empty() ? -1.0 : ToDouble(xj_text, "<recoil><xJ>");
  const double dy = dy_text.empty() ? 0.0 : ToDouble(dy_text, "<recoil><dy>");
  if (!pt2_text.empty() && !(pt2 > 0))
    throw std::runtime_error("PGunDiJet: <recoil><pT> must be > 0");
  if (!xj_text.empty() && !(recoil_xj_ > 0))
    throw std::runtime_error("PGunDiJet: <recoil><xJ> must be > 0");

  std::string fire = Lower(text({"Hard", kBlock, "fire"}));
  if (fire.empty() || fire == "both")
    fire_ = kFireBoth;
  else if (fire == "first")
    fire_ = kFireFirst;
  else if (fire == "second")
    fire_ = kFireSecond;
  else
    throw std::runtime_error("PGunDiJet: <fire> is both, first or second, got '" + fire + "'");

  // the points: "pT1 y1 pT2 dy ..." (else the one of <pT>, <rapidity>, <recoil>)
  points_.clear();
  recoil_points_.clear();
  std::istringstream in(text({"Hard", kBlock, "points"}));
  std::vector<double> v;
  std::string tok;
  while (in >> tok)
    v.push_back(ToDouble(tok, "<points> ('pT1 y1 pT2 dy ...')"));
  if (v.size() % 4)
    throw std::runtime_error("PGunDiJet: <points> needs quadruples 'pT1 y1 pT2 dy', got " +
                             std::to_string(v.size()) + " numbers");
  for (size_t j = 0; j < v.size(); j += 4) {
    if (!(v[j] > 0) || !(v[j + 2] > 0))
      throw std::runtime_error("PGunDiJet: every <points> pT1 and pT2 must be > 0");
    points_.emplace_back(v[j], v[j + 1]);
    recoil_points_.emplace_back(v[j + 2], v[j + 3]);
  }
  if (points_.empty()) {
    points_.emplace_back(fixed_pT, rapidity_);
    const double p2 = pt2 > 0 ? pt2 : (recoil_xj_ > 0 ? recoil_xj_ * fixed_pT : fixed_pT);
    recoil_points_.emplace_back(p2, dy);
  } else {
    if (!pt2_text.empty() || !xj_text.empty() || !dy_text.empty())
      JSWARN << "PGunDiJet: <points> gives pT2 and dy; <recoil><pT>, <xJ>, <dy> are ignored";
    recoil_xj_ = -1.0;
    const int K = GetNPoints();
    std::string reuse = GetXMLElementText({"setReuseHydro"}, false);
    int nReuse = GetXMLElementInt({"nReuseHydro"}, false);
    if (reuse.find("true") != std::string::npos && nReuse % K != 0)
      throw std::runtime_error(
          "PGunDiJet: nReuseHydro = " + std::to_string(nReuse) + " is not a multiple of the " +
          std::to_string(K) +
          " <points>, so the hydro events would not get the same number of events per point");
  }

  std::ostringstream msg;
  for (int k = 0; k < GetNPoints(); ++k)
    msg << " (" << points_[k].first << ", " << points_[k].second << "; "
        << recoil_points_[k].first << ", " << recoil_points_[k].second << ")";
  JSINFO << "PGunDiJet: trigger parID " << trigger_id_ << ", recoil parID "
         << (recoil_id_ ? std::to_string(recoil_id_)
                        : "auto (" + std::to_string(AutoRecoilId(trigger_id_)) + ")")
         << ", fire " << GetFireName() << ", phi "
         << (random_phi_ ? "random per event (seed " +
                               std::to_string(JetScapeTaskSupport::GetRandomSeed()) +
                               " and the event number)"
                         : std::to_string(phi_))
         << ", recoil at phi + pi, from the origin; " << GetNPoints()
         << " (pT1, y1; pT2, dy) point(s), event i uses point i mod K:" << msg.str();
}

std::shared_ptr<Parton> PGunDiJet::MakeParton(int id, double pt, double y, double phi,
                                              double *xLoc) const {
  // PGun's kinematics (PGun::ExecuteTask)
  const double mass = InternalHelperPythia.particleData.m0(id);
  const double mt = std::sqrt(pt * pt + mass * mass);
  const double pz = mt * std::sinh(y);
  const double e = mt * std::cosh(y);
  const double p_abs = std::sqrt(pt * pt + pz * pz);
  double eta = 0.0;
  if (std::abs(p_abs - pz) > rounding_error)
    eta = 0.5 * std::log((p_abs + pz) / (p_abs - pz));
  else
    JSWARN << "PGunDiJet: a particle with infinite pseudorapidity";
  return make_shared<Parton>(0, id, 0, pt, eta, phi, e, xLoc);
}

void PGunDiJet::DecayZ(double pt, double y, double phi, int event) {
  const double mz = InternalHelperPythia.particleData.m0(23);
  const double mmu = InternalHelperPythia.particleData.m0(13);
  // its own generator, as PGun's random phi: the run's seed and the event number only
  std::seed_seq seq{JetScapeTaskSupport::GetRandomSeed(), static_cast<unsigned int>(event),
                    0x5A2D4D55u};
  std::mt19937 gen(seq);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const double cth = 2.0 * u(gen) - 1.0;
  const double phs = 2.0 * std::acos(-1.0) * u(gen);
  const double sth = std::sqrt(std::max(0.0, 1.0 - cth * cth));
  const double ps = std::sqrt(std::max(0.0, 0.25 * mz * mz - mmu * mmu));
  Pythia8::Vec4 l1(ps * sth * std::cos(phs), ps * sth * std::sin(phs), ps * cth, 0.5 * mz);
  Pythia8::Vec4 l2(-l1.px(), -l1.py(), -l1.pz(), 0.5 * mz);
  const double mt = std::sqrt(pt * pt + mz * mz);
  const Pythia8::Vec4 pZ(pt * std::cos(phi), pt * std::sin(phi), mt * std::sinh(y),
                         mt * std::cosh(y));
  l1.bst(pZ);
  l2.bst(pZ);
  leptons_ = {{13.0, l1.px(), l1.py(), l1.pz(), l1.e()},
              {-13.0, l2.px(), l2.py(), l2.pz(), l2.e()}};
}

void PGunDiJet::ExecuteTask() {
  VERBOSE(2) << "Run Hard Process : " << GetId() << " ...";
  const double PI = std::acos(-1.0);

  const int K = GetNPoints();
  activePoint_ = K > 1 ? GetCurrentEvent() % K : 0;
  // as PGun: one rand() per event, so the rand() sequence stays PGun's
  double phi = 2.0 * 3.1415926 * (rand() / (1.0 * RAND_MAX));
  phi = random_phi_ ? RandomPhi(JetScapeTaskSupport::GetRandomSeed(), GetCurrentEvent()) : phi_;
  event_phi_ = phi;

  trigger_ = {trigger_id_, points_[activePoint_].first, points_[activePoint_].second, phi};
  recoil_ = {recoil_id_ ? recoil_id_ : AutoRecoilId(trigger_id_),
             recoil_points_[activePoint_].first,
             points_[activePoint_].second + recoil_points_[activePoint_].second,
             std::fmod(phi + PI, 2.0 * PI)};
  leptons_.clear();

  // as PGun: draw a binary-collision point (the same random numbers) and start at the origin
  double xLoc[4] = {0.0, 0.0, 0.0, 0.0};
  if (ini) {
    double t, x, y, z;
    ini->SampleABinaryCollisionPoint(t, x, y, z);
  }

  const bool first = fire_ != kFireSecond, second = fire_ != kFireFirst;
  std::vector<std::shared_ptr<Parton>> out;
  std::shared_ptr<Parton> a, b;  // the coloured trigger and recoil, if handed over
  if (first) {
    if (trigger_id_ == 23) {
      DecayZ(trigger_.pt, trigger_.y, trigger_.phi, GetCurrentEvent());
      for (const auto &l : leptons_) {
        Pythia8::Vec4 p(l[1], l[2], l[3], l[4]);
        out.push_back(make_shared<Parton>(0, static_cast<int>(l[0]), 0, p.pT(), p.eta(),
                                          p.phi() < 0 ? p.phi() + 2.0 * PI : p.phi(), p.e(),
                                          xLoc));
      }
    } else {
      out.push_back(MakeParton(trigger_.id, trigger_.pt, trigger_.y, trigger_.phi, xLoc));
      if (IsColoured(trigger_.id))
        a = out.back();
    }
  }
  if (second) {
    out.push_back(MakeParton(recoil_.id, recoil_.pt, recoil_.y, recoil_.phi, xLoc));
    b = out.back();
  }

  // colour tags: q qbar and g g as singlets; a lone parton as PGun's
  if (a && b) {
    const int ia = a->pid(), ib = b->pid();
    if (IsQuark(ia) && IsAntiquark(ib)) {
      a->set_color(100); a->set_anti_color(0);
      b->set_color(0); b->set_anti_color(100);
    } else if (IsAntiquark(ia) && IsQuark(ib)) {
      a->set_color(0); a->set_anti_color(100);
      b->set_color(100); b->set_anti_color(0);
    } else if (ia == 21 && ib == 21) {
      a->set_color(100); a->set_anti_color(101);
      b->set_color(101); b->set_anti_color(100);
    } else {  // no two-parton singlet (q g, q q, ...): separate tags
      SetPGunColours(*a);
      b->set_color(ib > 0 ? 102 : 0);
      b->set_anti_color((ib > 0 && ib != 21) ? 0 : 103);
    }
    a->set_max_color(104);
    b->set_max_color(104);
  } else {
    if (a)
      SetPGunColours(*a);
    if (b)
      SetPGunColours(*b);
  }

  for (auto &p : out)
    AddParton(p);
  VERBOSE(8) << GetNHardPartons();
}
