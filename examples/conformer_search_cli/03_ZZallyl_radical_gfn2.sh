#!/bin/bash
# Example 3 -- a radical on GFN2-xTB: the Z,Z'-OH-allyl radical of isoprene (../ZZAllyl.xyz).
#
# --level GFN2-xTB with --xtb uses Grimme's xtb; --mult 2 makes it a doublet. The allyl radical
# has two partial double bonds, C2-C3 and C2-C7 (1.38 A), and its Z,Z' configuration lives in
# them: both are frozen, every other rotor is searched. --max 20 keeps the 20 lowest; the energy
# window is widened to 15 kcal/mol. Takes a few minutes on 4 cores.
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/common.sh"

beavyr confsearch --input ../ZZAllyl.xyz --output ZZAllyl_GFN2_conformers.xyz \
    --level GFN2-xTB --xtb "$XTB" --charge 0 --mult 2 \
    --freeze-bond 2,3 --freeze-bond 2,7 \
    --thoroughness quick --window 15 --max 20 --ncore 4
