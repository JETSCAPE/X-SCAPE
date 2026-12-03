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
# jhputschke/freestream-milne, a fork of chunshen1987/freestream-milne: time_step_history
# (e0a21fe, pinned before) plus, on branch music_2d_gpu (12d8421): per-thread spline
# accelerators (the streaming scales with threads), the spline built once per event, and
# the tensor back-end hook that X-SCAPE's FreestreamMilneWrapper uses for <gpu>1
folderName="freestream-milne"
commitHash="12d84215a03f102733717717a148395a5ba59f28"

git clone https://github.com/jhputschke/freestream-milne.git -b music_2d_gpu $folderName
cd $folderName
git checkout $commitHash
