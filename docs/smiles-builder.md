# SMILES → 3D

Open **Molecular Editor → SMILES…**, paste a SMILES string, and choose
**Generate 3D**. Rotate the preview by dragging; scroll to zoom. Change the seed
for another starting conformation. Editing the input or seed disables insertion
until a matching preview is generated. Closing the window never inserts anything.

**Insert molecule** (empty scene) or **Insert beside current structure** preserves
existing coordinates and adds the result as a separate molecule. Explicit H,
formal charges and single/double/triple/aromatic bond orders are retained. The
new atoms become the existing Fragment Editor's moving group. Insertion is one
Undo/Redo step, with frozen/hidden host atoms preserved. Finish pending fragment
adjustments and pause trajectory playback before insertion.

**Save to My fragments** requires a unique name. This reuses Beavyr's existing
coordinate-fragment format and list; it saves geometry, not typed chemistry.
Save a Beavyr project after insertion to retain bond orders and charges.

## Library selection and integration

We considered [chematic](https://github.com/kent-tokyo/chematic),
[sci-form](https://github.com/jigonzalez930209/sci-form) and
[COSMolKit](https://github.com/cosmol-studio/COSMolKit). Chematic was selected for
its shared graph/CIP model already used in Beavyr and its explicit pipeline
failure results and post-minimization stereo verification. This is an integration
choice, not a claim of superior conformational accuracy.

Pinned MIT/Apache-2.0 Rust crates `chematic-smiles`, `chematic-chem` and
`chematic-3d` 1.0.33 supply parsing, hydrogen completion, distance geometry,
torsion knowledge, MMFF94/UFF minimization and stereo verification. Beavyr only
adapts their output to its molecule/topology/editor state. No custom SMILES parser,
embedding engine, Python installation, external executable or runtime network
request is used.

Generation uses the library's stereo-safe v2 pipeline, strict unevaluable-stereo
rejection, declared-stereo repair/verification, and MMFF94 parameter coverage
gates with a reported UFF fallback. Failed geometry/stereo results are never
insertable. A private one-thread Rayon pool constrains internal force-field
parallel sections; the UI stays responsive. The embedding budget is 20 seconds
and overall budget 45 seconds, checked by the library at stage boundaries (not
hard preemption inside a stage). One generation runs at a time.

## Scope

This is an experimental initial-conformation builder, not a global minimum
search. Generation details report the force field, fallback, convergence,
close contacts and seed. Unspecified stereocenters produce one possible
configuration; only explicitly declared stereo is verified against the input.
Further optimization may be appropriate.

The first integration accepts one connected organic molecule, up to 150 parsed
atoms / 400 with H, 200 bonds and 4096 input bytes. Supported elements are
H/B/C/N/O/F/Si/P/S/Cl/Br/I. Disconnected salts, wildcards, atom maps, isotopic
labels, underfilled radical bracket atoms and non-tetrahedral atom stereo are
rejected explicitly rather than silently discarded. Use the ordinary atom tool
for structures with fewer than three atoms after hydrogen completion.

Tests check parsing errors, unsupported chemistry, aromatic bonds, charges,
hydrogen counts, independent R/S/E/Z perception of generated stereo, unchanged
host geometry, fragment targeting, stale previews and headless rendering.
