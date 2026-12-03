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

#ifndef FREESTREAMMILNEWRAPPER_H
#define FREESTREAMMILNEWRAPPER_H

#include <memory>
#include <string>

#include "PreequilibriumDynamics.h"

// freestream-milne (FreestreamMilne.cpp, included by FreestreamMilneWrapper.cc
// only, so that this header can be included elsewhere, e.g. by the Python
// bindings, without compiling freestream-milne again)
class FREESTREAMMILNE;
struct FSTensorBackend;

using namespace Jetscape;

class FreestreamMilneWrapper : public PreequilibriumDynamics {
 private:
  // int mode; //!< records running mode
  FREESTREAMMILNE *fsmilne_ptr = nullptr;
  //! Streaming + stress tensor on the GPU (<FreestreamMilne><gpu> 1), or null.
  std::unique_ptr<FSTensorBackend> tensor_backend_;
  bool gpu_requested_ = false;
  // <FreestreamMilne><verbose> 1: freestream-milne's own terminal output and
  // the per-event lines; 0 (default): quiet
  bool verbose_ = false;

  // Allows the registration of the module so that it is available to be used by
  // the Jetscape framework.
  static RegisterJetScapeModule<FreestreamMilneWrapper> reg;

 public:
  FreestreamMilneWrapper();
  ~FreestreamMilneWrapper();

  void InitializePreequilibrium();
  void EvolvePreequilibrium();

  int get_number_of_fluid_cells();

  void get_fluid_cell_with_index(const int idx,
                                 std::unique_ptr<FluidCellInfo> &info_ptr);
  void clear_evolution_data();

  Jetscape::real GetPreequilibriumStartTime() const;
  Jetscape::real GetPreequilibriumEvodtau() const;
  int get_ntau() const;

  //! The number of directions phi_p of the angular integral: <dim_phip> or the
  //! input file's, raised to freestream-milne's arc-length minimum by a run.
  int GetDirections() const;
  //! The free-streaming time steps (<ntau>); the history has one frame more.
  int GetTimeSteps() const;
  //! <gpu> was 1.
  bool GetGpuRequested() const { return gpu_requested_; }
  //! What did the streaming and the stress tensor in the last run: "CPU", the
  //! GPU back-end's name (e.g. "Metal (Apple M3 Max)"), or "" before a run.
  std::string GetStreamingBackend() const;
  //! Wall time of the last run's time loop [s].
  double GetStreamingSeconds() const;
  //! This build has GPU free streaming (Metal or CUDA) and a device for it.
  static bool GpuAvailable();
  //! The GPU back-end's name, or "" without one.
  static std::string GpuBackendName();
};

#endif  // FREESTREAMMILNEWRAPPER_H
