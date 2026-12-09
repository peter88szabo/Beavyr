#!/bin/bash
# Example 2 -- keeping a double bond as it is: (E)-pent-2-ene.
#
# An XYZ file has no bond orders, so the search would turn the C=C (atoms 1 and 2) like a single
# bond and Z isomers could appear among the "conformers". --freeze-bond 1,2 keeps it E; the
# C3-C4 rotor is still searched. Without the option, the program lists the bonds that look double
# and are being sampled, at start-up.
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/common.sh"

beavyr confsearch --input pent-2-ene_E.xyz --output pent-2-ene_E_conformers.xyz \
    --level DREIDING --freeze-bond 1,2 --ncore 4
