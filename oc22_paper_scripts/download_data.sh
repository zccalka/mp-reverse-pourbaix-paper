#!/bin/bash
# Download the Open Catalyst 2022 (OC22) source data into $OC22_DATA_ROOT
# (default: current directory). Re-running resumes/skips finished downloads.
#   SKIP_TRAJ=1 ./download_data.sh   # skip the 36 GB trajectories (only needed
#                                    # for upload_mpcontribs.py attachments)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="https://dl.fbaipublicfiles.com/opencatalystproject/data/oc22"
DEST="${OC22_DATA_ROOT:-.}"
mkdir -p "$DEST" && cd "$DEST"

get() { curl -L -C - --retry 5 --retry-delay 10 -o "$1" "$BASE/$1"; }

get oc22_metadata.pkl                        # 9.8 MB  per-system metadata
get is2res_total_train_val_test_lmdbs.tar.gz # 114 MB  relaxed energies, structures, tags
tar -xzf is2res_total_train_val_test_lmdbs.tar.gz

if [ "${SKIP_TRAJ:-0}" != "1" ]; then
    get oc22_trajectories.tar.gz             # 36 GB   full relaxation trajectories
    tar -xzf oc22_trajectories.tar.gz
fi

# Verify against the files used for the published dataset
sha256sum -c --ignore-missing "$HERE/SHA256SUMS"
