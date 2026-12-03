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

#ifndef JETENERGYLOSS_H
#define JETENERGYLOSS_H

#include "JetScapeModuleBase.h"
#include "FluidDynamics.h"
#include "FluidCellInfo.h"
#include "JetClass.h"
#include "JetScapeWriter.h"
#include "PartonShowerGenerator.h"
#include "PartonShower.h"
#include "PartonPrinter.h"
#include "MakeUniqueHelper.h"
#include "LiquefierBase.h"
#include <vector>
#include <random>

namespace Jetscape {

class JetEnergyLoss : public JetScapeModuleBase,
                      public std::enable_shared_from_this<JetEnergyLoss> {
 public:
  /** Default constructor. It sets the value of qhat, deltaT and maxT to -99.99,
   * 0.0 and 0.0, respectively. Standard signal slot flags are set to false.
   */
  JetEnergyLoss();

  /** A copy constructor for Jet Energy Loss Physics Task.
      @param j A pointer of type JetEnergyLoss class.
   */
  JetEnergyLoss(const JetEnergyLoss &j);

  /** Destructor
   */
  virtual ~JetEnergyLoss();

  /** Deep copy.
      @return Null pointer.
   */
  virtual shared_ptr<JetEnergyLoss> Clone() const { return nullptr; }

  /** It reads the input parameters from a XML file under the tag <Eloss>.
      Sets the Parton class @a inP and PartonShower class @a pShower to null.
  */
  virtual void InitTask();

  /** It calls DoShower() for all shower-initiating partons.
      To avoid abuse, this can NOT be overwritten. Eloss happens on a
     parton-by-parton level, ExecuteTask() should only be executed once per
     event.
   */
  virtual void ExecuteTask()
      final;  // prevents eloss modules from overwrting and missusing

  /** Prevent from executing any subtasks as everything is done by
   * JetEnergyLoss.
   */
  virtual void ExecuteTasks() override{};

  /** Write output information for each tasks/subtasks attached to the
     JetEnergyLoss module using JetScapeWriter functionality.
      @param w A pointer of type JetScapeWriter.
  */
  virtual void WriteTask(weak_ptr<JetScapeWriter> w);

  /** Reset the parton shower information.
   */
  virtual void ClearTask();

  virtual void CalculateTime() final;

  virtual void ExecTime() final;

  virtual void InitPerEvent();

  virtual void FinishPerEvent();

  // Bypass check here since the Energloss modules are neither per event or per
  // time_step but per parton, so there is no need to check for time step
  // consistency here.
  void CheckExec(){};

  /** Default function to perform the energy loss for partons at time "time". It
     should be overridden by different energy loss tasks.
      @param deltaT Step-size.
      @param time Current time.
      @param Q2 Current virtuality of the parton.
      @param pIn Vector of current partons.
      @param pOut Vector of partons at time "time+deltaT".
   */
  virtual void DoEnergyLoss(double deltaT, double time, double Q2,
                            vector<Parton> &pIn, vector<Parton> &pOut){};

  //! Core signal to receive information from the medium
  sigslot::signal5<double, double, double, double,
                   std::unique_ptr<FluidCellInfo> &, multi_threaded_local>
      GetHydroCellSignal;

  sigslot::signal1<double &, multi_threaded_local> GetHydroTau0Signal;

  /** The start of the medium interaction (proper time, fm/c) for this call:
      <Eloss><tStart>, or with <Eloss><tStartFromHydro> 1 the hydro's start time
      (FluidDynamics::GetHydroStartTime via GetHydroTau0Signal, MUSIC: its tau0 of
      the run; X-SCAPE's rule up to js-contrib v1.6). Without a hydro connected
      it is <Eloss><tStart> either way. Read the settings first with
      ReadEnergyLossStartTime (in the module's Init). */
  double EnergyLossStartTime() {
    double t = tstart_xml_;
    if (tstart_from_hydro_)
      GetHydroTau0Signal(t);
    return t;
  }

  /** Reads <Eloss><tStart> and <Eloss><tStartFromHydro> (default 0) and prints,
      once per module name, which of the two starts the medium interaction.
      @return <Eloss><tStart> */
  double ReadEnergyLossStartTime(const std::string &module);

  //! <Eloss><tStartFromHydro> 1: the hydro's start time replaces <Eloss><tStart>
  bool GetTStartFromHydro() const { return tstart_from_hydro_; }

  /** For future development. A signal to connect the JetEnergyLoss object to
   * the function UpdateEnergyDeposit() of the FluidDynamics class.
   */
  sigslot::signal2<int, double, multi_threaded_local> jetSignal;

  /** For future development. A signal to connect the JetEnergyLoss object to
   * the function GetEnergyDensity() of the FluidDynamics class.
   */
  sigslot::signal2<int, double &, multi_threaded_local> edensitySignal;

  /** A signal to connect the JetEnergyLoss object to the function
     DoEnergyLoss() function. Send all a list of shower-initiating partons to
     all attached eloss modules. They in turn decide whether they are
     responsible or not.
      @TODO Rename...
   */
  sigslot::signal5<double, double, double, vector<Parton> &, vector<Parton> &,
                   multi_threaded_local>
      SentInPartons;
  /** Sets the value of qhat to "m_qhat".
      @param m_qhat Jet quenching parameter q-hat.
   */
  void SetQhat(double m_qhat) { qhat = m_qhat; }

  /** @return The current value of qhat.
   */
  const double GetQhat() const { return qhat; }

  /** It adds a initiating parton @a p to create the parton shower in an energy
     loss task.
      @param p A pointer of type parton class.
   */
  void AddShowerInitiatingParton(shared_ptr<Parton> p) { inP = p; }

  /** @return The parton which initiated the parton shower.
   */
  shared_ptr<Parton> GetShowerInitiatingParton() { return inP; }

  void PrintShowerInitiatingParton();

  /** @return The time-step "deltaT" used by energy loss task.
   */
  double GetDeltaT() { return deltaT; }
  void SetDeltaT(double m_deltaT) { deltaT = m_deltaT; }

  /** @return The maximum time limit for parton shower.
   */
  double GetMaxT() { return maxT; }
  void SetMaxT(double m_maxT) { maxT = m_maxT; }

  double GetStartT() { return startT; }
  void SetStartT(double m_startT) { startT = m_startT; }

  /** @return The current shower.
   */
  shared_ptr<PartonShower> GetShower() { return pShower; }

  // old test signals ======================
  //! TODO: Remove
  /** Set the flag m_jetSignalConnected to true, if JetEnergyLoss had sent a
     signal to the function UpdateEnergyDeposit() of the class FluidDynamics.
      @param m_jetSignalConnected A boolean flag.
   */
  void SetJetSignalConnected(bool m_jetSignalConnected) {
    jetSignalConnected = m_jetSignalConnected;
  }

  /**  @return A boolean flag. Its status indicates whether JetEnergyLoss had
   * sent a signal to the function UpdateEnergyDeposit() of the class
   * FluidDynamics.
   */
  const bool GetJetSignalConnected() const { return jetSignalConnected; }

  /** Set the flag m_edensitySignalConnected to true, if JetEnergyLoss had sent
     a signal to the function GetEnergyDensity() of the class FluidDynamics.
      @param m_edensitySignalConnected A boolean flag.
   */
  void SetEdensitySignalConnected(bool m_edensitySignalConnected) {
    edensitySignalConnected = m_edensitySignalConnected;
  }

  /**
     @return A boolean flag. Its status indicates whether JetEnergyLoss had sent
     a signal to the function GetEnergyDensity() of the class FluidDynamics.
   */
  const bool GetEdensitySignalConnected() const {
    return edensitySignalConnected;
  }

  /** Set the flag m_GetHydroCellSignalConnected to true, if JetEnergyLoss had
     sent a signal to the function GetHydroCell() of the class FluidDynamics.
      @param m_GetHydroCellSignalConnected A boolean flag.
   */
  void SetGetHydroCellSignalConnected(bool m_GetHydroCellSignalConnected) {
    GetHydroCellSignalConnected = m_GetHydroCellSignalConnected;
  }

  /**
     @return A boolean flag. Its status indicates whether JetEnergyLoss had sent
     a signal to the function GetHydroCell() of the class FluidDynamics.
   */
  const bool GetGetHydroCellSignalConnected() {
    return GetHydroCellSignalConnected;
  }

  void SetGetHydroTau0SignalConnected(bool m_GetHydroTau0SignalConnected) {
    GetHydroTau0SignalConnected = m_GetHydroTau0SignalConnected;
  }

  const bool GetGetHydroTau0SignalConnected() {
    return GetHydroTau0SignalConnected;
  }

  /** Set the flag m_SentInPartonsConnected to true, if JetEnergyLoss had sent a
     signal to the function DoEnergyLoss().
      @param m_SentInPartonsConnected A boolean flag.
   */
  void SetSentInPartonsConnected(bool m_SentInPartonsConnected) {
    SentInPartonsConnected = m_SentInPartonsConnected;
  }

  /**
      @return A boolean flag. Its status indicates whether JetEnergyLoss had
     sent a signal to the function DoEnergyLoss().
   */
  const bool GetSentInPartonsConnected() { return SentInPartonsConnected; }

  const bool GetUseIntialPartonShower() const { return useShower; }
  void SetUseIntialPartonShower(bool m_Use) { useShower = m_Use; }

  void AddInitalPartonShower(shared_ptr<PartonShower> p) { pInShower = p; }
  shared_ptr<PartonShower> GetInitialPartonShower() { return pInShower; }

  void SetShower(shared_ptr<PartonShower> mS) { pShower = mS; }

  void AddPartonShowerGenerator(shared_ptr<PartonShowerGenerator> m_psGen) {
    psGen = m_psGen;
  }
  const shared_ptr<PartonShowerGenerator> GetPartonShowerGenerator() const {
    return psGen;
  }

  /**
   * Adds a liquefier to the JetEnergyLoss module.
   * This function sets the liquefier pointer to the provided liquefier object.
   * @param new_liquefier A shared pointer to a LiquefierBase object.
   */
  void add_a_liquefier(std::shared_ptr<LiquefierBase> new_liquefier) {
    liquefier_ptr = new_liquefier;
  }

  /**
   * Retrieves the liquefier associated with the JetEnergyLoss module.
   * This function returns a weak pointer to the liquefier object.
   * @return A weak pointer to a LiquefierBase object.
   */
  std::weak_ptr<LiquefierBase> get_liquefier() { return (liquefier_ptr); }

  /**
   * @brief Parallel showers (JetEnergyLossManager, <Eloss><nThreads>): the
   * shower keeps what it would hand to objects shared with the other showers
   * (the liquefier's droplets, the PartonPrinter) until
   * FlushParallelOutput(), which the manager calls for every shower in order
   * once all of them are done.  Off by default.
   */
  void SetParallelShower(bool on) {
    parallel_shower_ = on;
    pending_droplets_.clear();
  }
  bool GetParallelShower() const { return parallel_shower_; }

  /// Hands the droplets and final partons kept by a parallel shower over
  /// (see SetParallelShower); does nothing otherwise.
  void FlushParallelOutput();

  virtual any GetHistory() { return any(pShower); }

  // REMARK JP: Quick fix to test IsrShowerPSG ... fix later!!!!
  void DoExecTime(double currentTime, double deltaT);
  vector<Parton> pIn;
  vector<node> vStartVec;
  bool foundchangedorig = false;

 protected:
  std::weak_ptr<LiquefierBase> liquefier_ptr;

 protected:
  double tstart_xml_ = 0;           ///< <Eloss><tStart>
  bool tstart_from_hydro_ = false;  ///< <Eloss><tStartFromHydro>

 private:
  bool useShower = false;

  double deltaT;
  double maxT;
  double startT = 0;

  double qhat;
  shared_ptr<Parton> inP = nullptr;
  shared_ptr<PartonShower> pInShower = nullptr;

  shared_ptr<PartonShower> pShower = nullptr;

  bool parallel_shower_ = false;  ///< see SetParallelShower
  std::vector<Droplet> pending_droplets_;

  bool GetHydroCellSignalConnected;
  bool GetHydroTau0SignalConnected;
  bool SentInPartonsConnected;

  /** This function executes the shower process for the partons produced from
   * the hard scaterring.
   */
  void DoShower();

  void DoCalculateTime(){};
  // void DoExecTime();
  void DoInitPerEvent();
  void DoFinishPerEvent();

  /** Set droplet_stat on the shower edge of parton p, the edge ending at
   * vertex v (holes also end there and are skipped).
   */
  void MarkLiquefiedEdge(node v, const Parton &p);

  shared_ptr<PartonShowerGenerator> psGen;

  node vStart;
  node vEnd;

  // vector<Parton> pIn;
  // vector<node> vStartVec;
  // bool foundchangedorig = false;

  int droplet_stat = -11;
  int miss_stat = -13;
  int neg_stat = -17;

  // old test signals
  bool jetSignalConnected;
  bool edensitySignalConnected;
};

}  // end namespace Jetscape

#endif
