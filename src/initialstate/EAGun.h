/*******************************************************************************
 * Copyright (c) The JETSCAPE Collaboration, 2018
 *
 * Modular, task-based framework for simulating all aspects of heavy-ion collisions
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

// Create a pythia collision at a specified point and return the two inital hard partons

#ifndef EAGUN_H
#define EAGUN_H

#include "HardProcess.h"
#include "Matter.h"
#include "JetScapeLogger.h"
// #include "Pythia8/Pythia.h"
// #include "Pythia8/Basics.h"

using namespace Jetscape;

class EAGun : public HardProcess {

private:
  // Pythia8::RndmState randState;
  // bool isFirstEvent;

  double eProton   = 920.;
  double eElectron = 27.5;
  double vir_factor;
  double softMomentumCutoff;
  bool FSR_on = false;
  int use_positron = 0;
  int photoproduction = 0;
  int usesetQ2 = 0;
  int usesetnu = 0;
  int initial_virtuality_pT = 1;
  bool breitVir = false;
  double Q2pow = 1.0;
  double Q2factor = 0.00469765;

  //cut variables
  double Q2min     = 0.;
  double Q2max    = 1000000.;
  double W2min     = 0.;
  double W2max     = 1000000.;
  double xmin     = 0.;
  double xmax     = 1.;
  double ymin     = 0.;
  double ymax     = 1.;

  double Q2 = 10.;
  double nu = 12.;

  double numin = 10.-0.01;
  double numax = 10.+0.01;

  int targZ;
  int targA;

  double tmpQ2 = -1.; // for passing the event Q2 to ematter
  Pythia8::Vec4 eOutRest; // scattered electron in the target rest frame (not passed to SMASH)
  
  // per-instance bookkeeping (index 0 = proton, 1 = neutron)
  long nTried[2] = {0, 0};  // successful pythia.next() calls
  long nKin[2]   = {0, 0};  // passed the kinematic cuts
  long nAcc[2]   = {0, 0};  // passed everything (struck parton found) -> events kept
  double SigmaBin(int i);   // sigma_gen * nAcc/nTried
  double SigmaBinErr(int i);
  
  void ConfigurePythia(Pythia8::Pythia& py, int idA, unsigned int seed);
  double crossSection, weight;
  double crossSectionErr = 0.;

  std::vector<std::unique_ptr<Pythia8::Pythia>> pythia_vec;
  // std::vector<Pythia8::RotBstMatrix> cmboost_vec;
  std::vector<std::array<double, 4>> nucleonPositions = {{0.,0.,0.,0.}};

  // Allows the registration of the module so that it is available to be used by the Jetscape framework.
  static RegisterJetScapeModule<EAGun> reg;
  
protected:
  std::uniform_real_distribution<double> ZeroOneDistribution;

public:
  /** standard ctor
      @param xmlDir: Note that the environment variable PYTHIA8DATA takes precedence! So don't use it.
      @param printBanner: Suppress starting blurb. Should be set to true in production, credit where it's due
  */
  EAGun(string xmlDir = "DONTUSETHIS", bool printBanner = false)
      : HardProcess() {
    SetId("UninitializedEAGun");
  }

  ~EAGun();

  void InitTask();
  void ExecuteTask();
  void FinishTask();

  double GetEventQ2() { return tmpQ2; };
  FourVector GetScatteredElectron() { return FourVector(eOutRest.px(), eOutRest.py(), eOutRest.pz(), eOutRest.e()); };

  // Cross-section information in mb and event weight.
  // double GetSigmaGen() { return info.sigmaGen(); };
  // double GetSigmaErr() { return info.sigmaErr(); };
  // double GetEventWeight() { return info.weight(); };
  double GetSigmaGen() { return crossSection; };
  double GetSigmaErr() { return crossSectionErr; };
  double GetEventWeight() { return weight; };

  // std::shared_ptr<Hadron> PythiaToJSHadron(Pythia8::Particle &particle){

  //   std::shared_ptr<Hadron> jshadron = std::make_shared<Hadron>
  //     (Hadron(1,particle.id(),801,particle.pT(),particle.eta(),particle.phi(),particle.e(),0));
  //   return jshadron;
  // }

  Matter matterHelper;
};

#endif // EAGun_H
