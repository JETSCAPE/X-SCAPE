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
###############################################################################

# Clone js-contrib (v1.9, with PyJetscape) into external_packages/js-contrib: the branch main of
# glacier-hic/glacier-contrib, where jhputschke/js-contrib moved (GLACIER, 2026-12); the
# repository's other branch, glacier, is GLACIER's contribs without PyJetscape.
# Use with: cmake -DUSE_JS_CONTRIB=ON [-DUSE_JS_FNO_HYDRO=ON] [-DUSE_JS_PYJETSCAPE=ON]

folderName="js-contrib"

if [ -d "$folderName" ]; then
  echo "$folderName already exists — skipping clone."
  exit 0
fi

git clone -b main https://github.com/glacier-hic/glacier-contrib.git "$folderName"
