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

#ifndef iColoredHadronization_H
#define iColoredHadronization_H

#include "HadronizationModule.h"
#include "Pythia8/Pythia.h"

#include <map>
#include <set>
#include <string>
#include <vector>

// Capability, for code built against several X-SCAPE versions (PyJetscape):
// per-event reseeding (<reseed_per_event>), the recorded Pythia input
// (<store_input>, GetLastInput) and HadronizeInput.
#define ICOLORED_HAS_INPUT_RECORD 1
// ... and the colour audit of the last event (GetLastColourAudit).
#define ICOLORED_HAS_COLOUR_AUDIT 1
// ... and <colour_closure>, HadronizePartons (ShowerParton lists).
#define ICOLORED_HAS_COLOUR_CLOSURE 1
// ... and the surface closure (HadronizeSurface; <colour_closure> surface,
// surface_bridge, reconnect_surface).
#define ICOLORED_HAS_SURFACE_CLOSURE 1

using namespace Jetscape;

class iColoredHadronization
    : public HadronizationModule<iColoredHadronization> {
 public:
  iColoredHadronization();
  virtual ~iColoredHadronization();

  void InitTask();
  void DoHadronization(vector<vector<shared_ptr<Parton>>> &shower,
                       vector<shared_ptr<Hadron>> &hOut,
                       vector<shared_ptr<Parton>> &pOut);
  void WriteTask(weak_ptr<JetScapeWriter> w);
  /// The run's colour summary in the log (what the audits added up to).
  void FinishTask();

  /// <JetHadronization><n_frag> > 1: the extra samples (k > 0) are reseeded
  /// from sample 0's seed and k (with reseed_per_event; sample 0 and the
  /// generator's draws stay as without samples), and the event's records
  /// (seed, stored input, colour audit, run totals) stay sample 0's.
  void BeginSample(int k) override;
  void EndSamples() override;

  /// One entry of the parton list handed to Pythia (status 23): the final
  /// partons, the beam remnants and the colour-balancing parton, as appended.
  struct InputParton {
    int id, col, acol;
    double px, py, pz, e, m;
  };

  /**
   * Use this seed for the next DoHadronization/HadronizeInput (one-shot): the
   * Pythia generator is reseeded with it first.
   */
  void SetNextRandomSeed(unsigned int seed) {
    next_seed_ = seed;
    has_next_seed_ = true;
  }

  /// The seed the last hadronization used; 0 if it was not reseeded.
  unsigned int GetLastRandomSeed() const { return last_seed_; }

  /// With <store_input> 1: the last DoHadronization's Pythia input (else
  /// empty).
  const std::vector<InputParton> &GetLastInput() const { return last_input_; }

  /**
   * Hadronize a stored Pythia input (GetLastInput of an earlier run) the way
   * DoHadronization does after building it: no beam remnants or hydro needed.
   * With the seed of that run (SetNextRandomSeed) and the same Pythia version
   * and settings, the hadrons are the same.
   */
  void HadronizeInput(const std::vector<InputParton> &input,
                      vector<shared_ptr<Hadron>> &hOut);

  /// A final parton as a shower hands it over (HadronizePartons).
  struct ShowerParton {
    int shower;  ///< the shower it belongs to; -1: a beam remnant (always
                 ///< handed to Pythia, whatever its pstat)
    int id, pstat, col, acol;
    double px, py, pz, e;
  };

  /**
   * Hadronize final partons (and, with shower -1, beam remnants) the way
   * DoHadronization does once it has collected them: holes and the
   * liquefier's partons left out, the duplicate check, the closure of
   * <colour_closure>, Pythia. For replays of stored partons and for tests.
   */
  void HadronizePartons(const std::vector<ShowerParton> &partons,
                        vector<shared_ptr<Hadron>> &hOut);

  /// What the last hadronization found in the colour tags of its input and
  /// how it closed the open lines (PLAN_lbt_colour_tags.md, C3).
  struct ColourAudit {
    int partons = 0;            ///< final shower partons handed to Pythia
    int remnants = 0;           ///< beam remnants handed to Pythia
    int holes = 0;              ///< pstat -1, not handed to Pythia
    double hole_energy = 0.;    ///< their energy [GeV], dropped
    int skipped = 0;            ///< other pstat < 0 (the liquefier's), skipped
    int unpaired_col = 0;       ///< open colour tags, before the closure
    int unpaired_acol = 0;      ///< open anticolour tags, before the closure
    int duplicate_tags = 0;     ///< extra uses of a tag as colour or anticolour
    int relabelled_tags = 0;    ///< duplicates relabelled (<colour_duplicates>)
    int reconnected = 0;        ///< open ends joined (B2), pairs
    int reconnected_cross = 0;  ///< joined across showers as a fallback
    int partners = 0;           ///< medium partners inserted for holes (B1)
    double partner_energy = 0.;  ///< their energy [GeV]
    int fakes = 0;               ///< soft end partons along the beam (B3)
    double fake_energy = 0.;     ///< their energy [GeV]
    int retries = 0;  ///< fragmentation failed, redone with soft end partons
    // surface closure (HadronizeSurface)
    int deposited = 0;            ///< removed partons (markers, not hadronized)
    double deposited_energy = 0.; ///< their energy [GeV]
    int medium_ends = 0;  ///< open ends whose line runs into a removed parton or a hole
    int beam_ends = 0;    ///< other open ends (no partner tag in the list)
    int bridged = 0;  ///< medium-end pairs joined (surface_bridge: through removed
                      ///< gluons; reconnect_surface: within a shower by mass)
    int bridged_cross = 0;       ///< of those, across showers
    int surface_partners = 0;    ///< thermal partners from the surface
    double surface_partner_energy = 0.;  ///< their energy [GeV]
    int medium_unclosed = 0;  ///< medium ends without a thermal partner (to the fallbacks)
  };
  const ColourAudit &GetLastColourAudit() const { return audit_; }

  /// The audits added up over the run (DoHadronization and HadronizePartons).
  struct ColourTotals {
    long events = 0;       ///< hadronized
    long failed = 0;       ///< thrown (duplicates, open lines, Pythia)
    long events_open = 0;  ///< with open colour lines before the closure
    long holes = 0, open_ends = 0, skipped = 0, duplicate_tags = 0;
    long reconnected = 0, reconnected_cross = 0, partners = 0, fakes = 0;
    long retries = 0;
    double hole_energy = 0., partner_energy = 0., fake_energy = 0.;
    long deposited = 0, medium_ends = 0, beam_ends = 0, bridged = 0;
    long bridged_cross = 0, surface_partners = 0, medium_unclosed = 0;
    double deposited_energy = 0., surface_partner_energy = 0.;
  };
  const ColourTotals &GetColourTotals() const { return totals_; }

  /// The closure of open colour lines, as <colour_closure> (reconnect,
  /// reconnect_global, thermal, fake, none); InitTask sets it from the XML.
  void SetColourClosure(const std::string &mode);
  std::string GetColourClosure() const;

  /// A thermal parton offered to the surface closure (e.g. from
  /// HybridHadronization's ThermalPartonSampler on the event's freeze-out
  /// surface): lab four-momentum and position.
  struct ThermalParton {
    int id;
    double e, px, py, pz, t, x, y, z;
  };
  /// A final parton for the surface closure: ShowerParton's fields, the point
  /// (t, x, y, z) where it leaves the fluid (its own position if it never was
  /// inside), and whether it was taken out (deposited).
  struct SurfaceParton {
    int shower;  ///< -1: a beam remnant (always handed to Pythia)
    int id, pstat, col, acol;
    double px, py, pz, e;
    double t, x, y, z;
    int removed;  ///< 1: deposited: not hadronized, its tags mark medium lines
  };
  /// A thermal parton the surface closure used (one per medium end).
  struct SurfacePartner {
    int id, col, acol;
    int thermal_index;  ///< its index in the offered list
    int carrier_pid;    ///< the surviving parton whose end it closes
    double e, px, py, pz, m, t, x, y, z;
  };

  /**
   * Hadronize final partons with the surface closure (<colour_closure>
   * surface, surface_bridge or reconnect_surface; the other modes throw).
   * Holes (pstat -1) and removed partons are not hadronized; an open colour
   * end of a hadronized parton whose tag sits on one of them is a medium end,
   * every other open end a beam end. Medium ends are closed first:
   *   surface            every medium end gets a thermal partner;
   *   surface_bridge     a line that runs through removed gluons back to a
   *                      hadronized parton is joined (the removed gluons cut
   *                      out), the rest get partners;
   *   reconnect_surface  medium ends joined within a shower, smallest
   *                      invariant mass first (as reconnect), then partners.
   * A partner is the nearest unused thermal parton of the conjugate kind (an
   * antiquark for an open colour, a quark for an open anticolour; a gluon
   * with both ends open gets one of each), nearest in dx^2+dy^2+dz^2+dt^2
   * from the carrier's exit point, with its own momentum and mass. Beam ends
   * then go through reconnect's chain (within a shower, across, soft end
   * partons) as in a vacuum event. The used partners: GetLastSurfacePartners.
   */
  void HadronizeSurface(const std::vector<SurfaceParton> &partons,
                        const std::vector<ThermalParton> &thermal,
                        vector<shared_ptr<Hadron>> &hOut);
  const std::vector<SurfacePartner> &GetLastSurfacePartners() const {
    return last_partners_;
  }

 private:
  double p_fake;

  // <JetHadronization><reseed_per_event> 1: every event draws a seed from the
  // module's generator and reseeds Pythia with it, so each event can be
  // reproduced on its own (GetLastRandomSeed). 0 (default): Pythia runs on
  // unbroken from its default seed.
  bool reseed_per_event_ = false;
  bool has_next_seed_ = false;
  unsigned int next_seed_ = 0;
  unsigned int last_seed_ = 0;
  // <JetHadronization><store_input> 1: keep the Pythia input (GetLastInput)
  bool store_input_ = false;
  std::vector<InputParton> last_input_;
  // <JetHadronization><colour_duplicates> relabel: give duplicated tags new
  // ones (a counted repair) instead of failing the event (fail, default)
  bool relabel_duplicates_ = false;
  ColourAudit audit_;
  ColourTotals totals_;
  // sample 0's records while the extra samples run (n_frag > 1)
  bool in_extra_samples_ = false;
  unsigned int sample0_seed_ = 0;
  std::vector<InputParton> sample0_input_;
  ColourAudit sample0_audit_;
  ColourTotals sample0_totals_;
  // <JetHadronization><colour_closure>: reconnect (default), reconnect_global,
  // thermal, fake, none (PLAN_lbt_colour_tags.md, B)
  enum class Closure {
    Reconnect,
    ReconnectGlobal,
    Thermal,
    Fake,
    None,
    Surface,
    SurfaceBridge,
    ReconnectSurface
  };
  bool IsSurfaceClosure() const {
    return closure_ == Closure::Surface || closure_ == Closure::SurfaceBridge ||
           closure_ == Closure::ReconnectSurface;
  }
  std::vector<SurfacePartner> last_partners_;
  // the surface closure, after the record is built
  void HadronizeSurfaceEvent(const std::vector<SurfaceParton> &partons,
                             const std::vector<ThermalParton> &thermal,
                             vector<shared_ptr<Hadron>> &hOut);
  void AddToTotals();
  Closure closure_ = Closure::Reconnect;

  void Reseed(unsigned int seed);
  void ReseedForEvent();
  // Count the colour tags of the record: returns the number of extra uses of
  // a tag (duplicates) and lists the unpaired tags, one entry per missing
  // partner.
  static int CountColourTags(const Pythia8::Event &event,
                             std::vector<int> &cols, std::vector<int> &acols);
  // Give every second, third, ... use of a tag a new tag; returns the number
  // of colour fields changed.
  static int RelabelDuplicateTags(Pythia8::Event &event);
  // everything after collecting the partons: pstat policy, duplicates,
  // closure, Pythia, the hadrons (HadronizeEvent), and the run's totals
  void HadronizeList(const std::vector<ShowerParton> &partons,
                     vector<shared_ptr<Hadron>> &hOut);
  void HadronizeEvent(const std::vector<ShowerParton> &partons,
                      vector<shared_ptr<Hadron>> &hOut);
  // with <store_input> 1: keep the record as it goes to Pythia
  void RecordInput();
  // The record entries of the open colour (anticolour) tags, by tag.
  static void OpenEnds(const Pythia8::Event &event, std::map<int, int> &col_at,
                       std::map<int, int> &acol_at);
  // B2: join open colour and anticolour ends (within a shower, or across);
  // returns the number of pairs joined
  static int Reconnect(Pythia8::Event &event, const std::vector<int> &shower_of,
                       bool within_shower,
                       const std::set<int> *only_tags = nullptr);
  // B1: the holes' medium partners for the lines still open
  void InsertPartners(Pythia8::Event &event, std::vector<int> &shower_of,
                      const std::vector<ShowerParton> &holes);
  // B3: soft end partons along the beam for every end still open
  void InsertFakes(Pythia8::Event &event, std::vector<int> &shower_of);
  void CloseColourLines(Pythia8::Event &event, std::vector<int> &shower_of,
                        const std::vector<ShowerParton> &holes, Closure mode);
  // the final hadrons of pythia.event after pythia.next()
  void CollectHadrons(vector<shared_ptr<Hadron>> &hOut);

  // Allows the registration of the module so that it is available to be used by
  // the Jetscape framework.
  static RegisterJetScapeModule<iColoredHadronization> reg;

 protected:
  static Pythia8::Pythia pythia;
};

#endif  // iColoredHadronization_H
