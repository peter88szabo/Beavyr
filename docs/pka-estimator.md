# Selected-proton pKa estimator

Open **pKa Estimator** with the H/proton icon on the left toolbar, or through
**Structure → pKa Estimator…**. The window floats and resizes independently.

Click hydrogens in the viewer (Shift-click selects several), then **Add picked
atoms**. Selecting a heavy atom adds its explicitly attached hydrogens. Atom
numbers can also be entered, separated by spaces or commas. Select rows to run,
check the starting **Charge**, then **Estimate pKa**. Clicking a hydrogen row
selects it with the existing selection tool and centers the view. **Copy results**
includes atom identities, charge, and prediction methods.

Each row represents removal of one H+ from the current molecular protonation
state; the other selected protons are retained. Hydrogens on the same atom share
a site estimate. These are approximate aqueous site estimates, not a full
multi-site titration or protein-environment prediction. Values are shown to one
decimal place; this is display precision, not an accuracy guarantee.

## Methods

- **MolGpKa**: the published pretrained acidity graph model, with its upstream
  SMARTS site recognition, features and weights. No geometry optimization,
  conformer search, tautomer search, frequency calculation or xTB is run.
- **Group rule**: when a selected H is on a supported positively charged basic
  atom, remove exactly that H+ in an analysis copy and query the conjugate base
  using `chematic-chem` 1.0.33. Its reference values are rough functional-group
  estimates and do not resolve substituent effects. The MolGpKa base checkpoint
  is not used: it failed sanity checks on small aliphatic amines with the tested
  explicit-H input convention.

Neutral amine N–H acidity must not be substituted with the amine's conjugate-acid
pKa. Unmatched sites show **No estimate**, with a reason on hover. The model has
limited C–H pattern coverage; it is not a general C–H acidity predictor.

Explicit hydrogens are required. Typed bond orders and formal charges are used
when available. For XYZ/unknown chemistry, RDKit infers bond orders using the
displayed covalent connectivity and the supplied total charge; results are
marked provisional. Perception inconsistent with known charges/bonds is rejected.
Disconnected structures, radicals, unsupported elements and incomplete valence
are rejected. Structure changes invalidate previous results; calculations never
change the displayed molecule. Atom numbers refer to the original Beavyr order,
including interleaved explicit hydrogens.

## Local setup

Python runs in a separate process; molecule data stays local. In **Backend setup
& scope**, select a Python interpreter and the MolGpKa source directory. The
source tree must contain `src/` and `models/weight_acid.pth`. Setup is saved in
the local egui preferences, not embedded in portable projects.

On this machine the configured defaults are:

- Interpreter: `/home/peter/Programs/Beavyr-pka-env/bin/python`
- Source: `/home/peter/Programs/MolGpKa`

Tested source: [MolGpKa](https://github.com/Xundrug/MolGpKa) revision
`4dc835219baad18c2e705274ac54d49597703966` (MIT license). External sources and model
weights remain in Programs; no upstream source or checkpoint is copied into
Beavyr. The adapter loads the state dictionary with PyTorch `weights_only=True`.

For another installation, create an isolated environment and install CPU wheels:

```sh
taskset -c 0-3 python3 -m venv /path/to/pka-env
taskset -c 0-3 /path/to/pka-env/bin/pip install torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu
taskset -c 0-3 /path/to/pka-env/bin/pip install --only-binary=:all: numpy==1.26.4 pandas==2.2.3 rdkit==2024.9.6 torch-geometric==2.6.1
taskset -c 0-3 /path/to/pka-env/bin/pip install --only-binary=:all: torch-scatter -f https://data.pyg.org/whl/torch-2.5.0+cpu.html
```

These versions were tested with Python 3.12. Run the package commands in sequence;
the wheel commands reject source builds. Obtain the source from its repository
and select its directory in the panel. Beavyr does not install dependencies or
download models at runtime. Missing packages are reported with the interpreter
actually used. CPU defaults to 1 and is limited to 4; the adapter also caps Linux
CPU affinity, PyTorch and numerical-library threads, and disables GPU use.

## Validation

The Python suite exercises the actual model and chemical atom mapping:

```sh
taskset -c 0-3 /home/peter/Programs/Beavyr-pka-env/bin/python tests/test_pka_bridge.py
taskset -c 0-3 cargo test --locked -j4 pka::tests::local_predictor_round_trip -- --ignored --test-threads=1
```

It checks acidic functional-group ordering, charged versus neutral amines,
unsupported carbon H, typed/inferred connectivity agreement, interleaved atom
indices, missing H and charge inconsistencies. Rust tests check mapped base
rules, read-only panel behavior, stale results, request/response identity, and
compatibility with saved layouts from before this panel was added. The optional
local round-trip test launches the actual Python process from Rust and checks
both acid-model and protonated-amine rule results. These are
integration and sanity checks, not a broad experimental accuracy benchmark.
