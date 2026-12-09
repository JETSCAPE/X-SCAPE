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

# using a commit from the freestream-milne repository that is compatible with the current X-SCAPE version
# glacier-hic/freestream-milne (until 2026-12 jhputschke/freestream-milne), a fork of chunshen1987/freestream-milne: time_step_history
# (e0a21fe, pinned before) plus, on branch music_2d_gpu (12d8421): per-thread spline
# accelerators (the streaming scales with threads), the spline built once per event, and
# the tensor back-end hook that X-SCAPE's FreestreamMilneWrapper uses for <gpu>1
folderName="freestream-milne"
# (2e56ac0) PRINT_SCREEN at run time: quiet unless <FreestreamMilne><verbose> 1
commitHash="2e56ac0a2ff01d7d50d9f6b5e3816958e1a69ea2"

git clone https://github.com/glacier-hic/freestream-milne.git -b music_2d_gpu $folderName
cd $folderName
git checkout $commitHash
