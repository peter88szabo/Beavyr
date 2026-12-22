# Chirality Analysis

Open **Structure → Chirality…**, then **Analyze stereochemistry**. This independent,
floating window analyzes the currently displayed geometry without modifying
atoms, coordinates, bonds, residue annotations or Fragment Editor controls.

The compact table lists atom numbers, atom names and residue identifiers when
available, and the assigned **R/S** configuration. Lowercase **r/s** denotes
pseudoasymmetry. Click an atom row to use the existing selection highlighting;
**Center view** centers the camera on that atom. **Copy report** copies a tabular
report, including the assumptions. Expand **Chemistry assumptions & scope** for
input-quality details. These are stereodescriptors, not signs of optical rotation.

Analysis runs on one background worker. Results are tied to the atom ordering,
coordinates, bond connectivity, topology and hydrogen option used for that run.
Editing, mirroring, trajectory changes or changing the option makes the old
report stale; selecting/copying it is disabled until another analysis completes.

## Chemistry

- Named peptide topology supplies explicit bond orders and known formal charges.
- Without explicit bond orders, the displayed covalent connectivity is used and
  orders are estimated from geometry. Closed short-bond cycles may be perceived
  as aromatic. Such assignments are prominently marked **provisional**: XYZ
  coordinates do not uniquely specify a chemical graph or protonation state.
- **Account for missing H** adds virtual hydrogens to the analysis graph using
  ordinary closed-shell valence. It does not add atoms to the molecule. A missing
  fourth carbon substituent is placed opposite the three bond directions only
  for the parity calculation. Named aromatic nitrogen templates supply their
  selected tautomer's H count. Other unspecified charges are treated as neutral.
- Missing residue heavy atoms and incomplete carbonyl termini are not replaced
  with invented H. Invalid/incomplete chemistry suppresses assignment in the
  affected connected component. Turning virtual H off requires complete explicit
  valence; add hydrogens first when necessary.
- Tetrahedral parity comes from normalized 3D bond vectors; nearly planar,
  coincident or degenerate geometry is reported as unresolved. Equivalent
  terminal ligands are excluded. Remaining ligand ties are reported explicitly.
- CIP assignment uses the pinned Rust `chematic-cip` **1.0.33** hierarchical
  digraph engine, including multiple-bond/ring duplication and supported
  stereogenic-ligand comparisons. Beavyr uses its low-level API to retain explicit
  skipped reasons and apply bounded work (30,000 nodes/expansions, depth 64).
  It never substitutes the less rigorous legacy labeler. Aromatic perception
  failures are reported instead of silently falling back to an incorrect graph.

The engine is still experimental. Supported scope is tetrahedral centers,
including carbon and known, explicitly four-coordinate +1 nitrogen. Lone-pair
centers (such as sulfoxides), axial/planar chirality and cumulenes are outside this
window's scope. Unsupported phosphorus cases remain unresolved. Isotope-specific
CIP assignment is unavailable because Beavyr's molecule model does not retain
isotope masses. The tool does not infer radicals or protonation equilibria and
should not be used as an unrestricted stereochemical certification engine.

## Validation and dependencies

`chematic-core` and `chematic-cip` are compiled Rust dependencies; there is no
runtime Python, network access or external executable. The fixed versions keep
stereochemical behavior reproducible. Engine documentation:
https://docs.rs/chematic-cip/1.0.33/chematic_cip/

The checked-in independent RDKit fixtures in `tests/fixtures/chirality` cover
20 structures: enantiomers, multiple bonds, deep branches, ring paths, aromatic
heterocycles, pseudoasymmetry, charged groups, silicon and equivalent ligands.
Tests also exercise the embedded amino-acid forms, mirrored geometry, rigid
rotation/translation, atom permutation, virtual H, incomplete inputs, stale
worker results and headless window rendering. RDKit is used only to regenerate
test fixtures and is not required to run the Rust tests.

```sh
taskset -c 0-3 cargo test -j4 chirality_ -- --test-threads=4
```

## E/Z, labels and reference comparison

Ordinary C=C bonds are analyzed with `chematic_cip::SubstituentRanker`, using
hierarchical ligand ranking and the displayed coordinates. Highest-priority
ligands on the same side give Z; opposite sides give E. Terminal alkenes with
two identical H are excluded. Tied/unsupported priorities, missing coordination,
invalid chemistry, on-axis ligands and strongly twisted double bonds stay
unresolved. Heteroatom lone-pair E/Z and cumulenes are not covered.

**Viewport labels** annotates centers and double-bond midpoints without changing
selection highlighting. Inferred chemistry adds a `?`; outdated labels disappear.
Hidden atoms are excluded, and labels are drawn below UI windows.

**Pin reference** keeps the current R/S and E/Z assignments and enables **Update
after changes**. Once geometry is unchanged for 750 ms, a single background
analysis refreshes the comparison. Changes include inversion, unresolved geometry,
and candidates that appear/disappear. **Copy comparison** exports the differences.
The reference remains until replaced or cleared. Connectivity, atom order,
explicit chemistry and H settings must match; otherwise comparison is refused.
This does not attempt coordinate-based atom mapping across imported structures.

Additional independent RDKit fixtures (`rdkit_ez.json`, generator
`generate_ez.py`) exercise explicit/virtual H, halogens, deep priority ties,
multiple/aromatic bonds, rings and non-stereogenic alkenes. Tests cover stale
labels, reference compatibility and mirrored configurations.
