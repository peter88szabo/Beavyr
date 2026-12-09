#!/bin/bash
# Example 1 -- the simplest search: n-butane on the DREIDING force field.
# No external program is needed; it finishes in seconds. Expect two conformers: anti and gauche
# (gauche+ and gauche- are mirror images and count as one).
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/common.sh"

beavyr confsearch --input butane.xyz --output butane_conformers.xyz --level DREIDING --ncore 4
