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

folderName="3dMCGlauber"
# glacier-hic/3dMCGlauber (until 2026-12 jhputschke/3dMCGlauber), a fork of chunshen1987/3dMCGlauber: the JETSCAPE commit
# X-SCAPE used before (71116fe) plus a cap on the draws for the target's hard-quark
# position, which could loop forever with ISR (~1 in 500-1300 O+O events);
# upstream PR chunshen1987/3dMCGlauber#7
commitHash="1e7402a24fc1d3c23ec0b734607f7ec40d52ed07"
# download the code package
rm -fr $folderName
git clone https://github.com/glacier-hic/3dMCGlauber.git --branch oo_rhic_run $folderName
cd $folderName
git checkout $commitHash
./get_LHAPDF.sh
