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

#include "Hadronization.h"
#include "JetScapeLogger.h"
#include <string>
#include <vector>
#include <functional>
#include <stdexcept>
#include <iostream>
#include "JetScapeSignalManager.h"
#include "JetScapeWriterStream.h"

using namespace std;

namespace Jetscape {

Hadronization::Hadronization() {
  SetId("Hadronization");
  TransformPartonsConnected = false;
  HydroHyperSurfaceConnected_ = false;
  GetHydroCellSignalConnected_ = false;
}

Hadronization::~Hadronization() {}

void Hadronization::ClearTask() {
  VERBOSESHOWER(8);
  outHadrons.clear();
  extra_hadrons_.clear();
}

void Hadronization::InitTask() {
  JetScapeModuleBase::InitTask();

  n_frag_ = GetXMLElementInt({"JetHadronization", "n_frag"}, false);
  if (n_frag_ < 1)
    n_frag_ = 1;
  if (n_frag_ > 1)
    JSINFO << "Hadronization: every event is hadronized " << n_frag_
           << " times (<JetHadronization><n_frag>; sample 0 is the event's "
              "hadron list, the others GetExtraHadronSamples())";

  // May need to read some configuration info from XML file here

  if (GetNumberOfTasks() < 1) {
    JSWARN << " : No valid Hadronization modules found ...";
    exit(-1);
  }

  JSINFO << "Found " << GetNumberOfTasks()
         << " Hadronization Tasks/Modules Initialize them ... ";
  VERBOSE(2) << " Module Found is " << GetTaskList()[0]->GetId();
}

// A deep copy of a parton list (the modules may change their input: tags,
// momenta, the list itself).
static vector<vector<shared_ptr<Parton>>> CopyPartons(
    const vector<vector<shared_ptr<Parton>>> &in) {
  vector<vector<shared_ptr<Parton>>> out(in.size());
  for (size_t i = 0; i < in.size(); ++i) {
    out[i].reserve(in[i].size());
    for (const auto &p : in[i])
      out[i].push_back(p ? make_shared<Parton>(*p) : p);
  }
  return out;
}

void Hadronization::DoHadronize() {
  VERBOSE(2) << "Get Recombination Partons...";

  if (n_frag_ <= 1) {  // as without samples
    if (inPartons.size() > 0) {
      VERBOSE(2) << "There are " << inPartons.size()
                 << " Partons ready for Recombination...";
      TransformPartons(inPartons, outHadrons, outPartons);
    } else {
      VERBOSE(2) << "There is no Parton ready for Recombination...";
    }
    return;
  }

  // <n_frag> N > 1: sample 0 as above, then N - 1 more from copies of the
  // same partons, each started from the hadrons that were there before
  extra_hadrons_.clear();
  const vector<shared_ptr<Hadron>> initial_hadrons = outHadrons;
  if (inPartons.empty()) {
    extra_hadrons_.assign(n_frag_ - 1, initial_hadrons);
    return;
  }
  const auto pristine = CopyPartons(inPartons);
  auto each_module = [this](const std::function<void(Hadronization &)> &f) {
    for (auto &t : GetTaskList()) {
      auto h = std::dynamic_pointer_cast<Hadronization>(t);
      if (h)
        f(*h);
    }
  };
  each_module([](Hadronization &h) { h.BeginSample(0); });
  TransformPartons(inPartons, outHadrons, outPartons);
  for (int k = 1; k < n_frag_; ++k) {
    auto partons = CopyPartons(pristine);
    vector<shared_ptr<Hadron>> hadrons = initial_hadrons;
    vector<shared_ptr<Parton>> rest;
    each_module([k](Hadronization &h) { h.BeginSample(k); });
    try {
      TransformPartons(partons, hadrons, rest);
    } catch (const std::exception &e) {
      ++failed_samples_;
      JSWARN << "Hadronization: sample " << k << " of the event failed ("
             << e.what() << "), left empty";
      hadrons = initial_hadrons;
    }
    extra_hadrons_.push_back(std::move(hadrons));
  }
  each_module([](Hadronization &h) { h.EndSamples(); });
}

void Hadronization::ExecuteTask() {
  VERBOSE(2) << "Run Hadronization Exec...";
  VERBOSE(2) << "Found " << GetNumberOfTasks()
             << " Hadronization Tasks/Modules Execute them ... ";

  // this->outHadrons = make_shared<vector<shared_ptr<Hadron>>>();
  // this->outPartons = make_shared<vector<shared_ptr<Parton>>>();

  DoHadronize();
}

void Hadronization::WriteTask(weak_ptr<JetScapeWriter> w) {
  VERBOSE(4) << "In Hadronization::WriteTask";
  auto f = w.lock();
  if (!f)
    return;

  f->WriteComment("Hadronization module: " + GetId());

  if (GetHadrons().size() > 0) {
    f->WriteComment("Final State Hadrons");
    int i = 0;
    for (auto& h : GetHadrons()) {
      // f->WriteWhiteSpace("[" + to_string(i) + "] H");
      f->Write(h);
      ++i;
    }
  } else {
    f->WriteComment("There are no Hadrons");
  }
}

void Hadronization::DeleteHadrons() { outHadrons.clear(); }

void Hadronization::DeleteRealHadrons() {
  outHadrons.erase(std::remove_if(outHadrons.begin(), outHadrons.end(),
                                  [](const std::shared_ptr<Hadron>& hadron) {
                                    return hadron->pstat() > 0;
                                  }),
                   outHadrons.end());
}

}  // namespace Jetscape
