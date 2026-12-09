#!/usr/bin/env bash

###############################################################################
# Copyright (c) The JETSCAPE Collaboration, 2018
#
# For the list of contributors see AUTHORS.
#
# Report issues at https://github.com/JETSCAPE/JETSCAPE/issues
#
# or via email to bugs.jetscape@gmail.com
#
# Distributed under the GNU General Public License 3.0 (GPLv3 or later).
# See COPYING for details.
##############################################################################

# using a commit from the iSS repository that is compatible with the current X-SCAPE version
# (glacier-hic/iSS, until 2026-12 jhputschke/iSS, sampling_omp: chunshen1987/iSS XSCAPE d242555 + the FSSW yield-loop
# speed-ups + correlated sampling (iSS_optim) + decays of the SMASH hadron list and the
# undecayed primaries (decay_smash_list, keep_primaries; branch smash_ready) + the
# correlated sampling and the surface preparation on OpenMP threads (OMP_NUM_THREADS),
# bit-identical at any thread count -- 2.4 -> 0.43 s per surface at 10 threads; the
# uncorrelated sampling is unchanged; branch deltaf_table_cache: the NEoS-BQS delta f
# tables parsed once per process, not once per sampled surface; branch wake_in_2d:
# decay_vertex_at_production, the decay products at their primary's production point, for
# the 2+1D wake's moment legs -- until they are merged upstream)
folderName="iSS"
commitHash="fdf50d39eb4d00dbc320d0f1b99e4c0aabfac2ed"

git clone https://github.com/glacier-hic/iSS -b wake_in_2d iSS
cd $folderName
git checkout $commitHash

# Additional tables needed for 4D EoS (download only if necessary, large files)
cd iSS_tables/EOS_tables
bash download_HRG4D.sh

cd ../deltaf_tables/urqmd
bash download_NEoS4D_deltafCoeffs.sh