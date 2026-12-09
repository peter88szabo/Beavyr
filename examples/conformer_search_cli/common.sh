# Sourced by the example scripts: how to call Beavyr and xtb.
#
# BEAVYR: a Beavyr executable to use. Unset, this checkout is built and run with `cargo run`,
# which also sets up the Bevy libraries the default (dynamically linked) build needs.
# XTB: Grimme's xtb, for the GFN-FF / GFN1-xTB / GFN2-xTB levels. Unset, `xtb` on PATH.
cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")"
if [ -n "${BEAVYR:-}" ]; then
    beavyr() { "$BEAVYR" "$@"; }
else
    beavyr() { cargo run --quiet --manifest-path ../../Cargo.toml -- "$@"; }
fi
XTB=${XTB:-xtb}
