<p align="center">
  <img src="packaging/beavyr.svg" alt="" width="132" height="132">
</p>

<h1 align="center">Beavyr</h1>

Beavyr is a molecular viewer for chemists. Load a structure or build one from
scratch, watch a trajectory or a reaction play out, and see what a
quantum-chemistry calculation actually looked like — normal modes, IR and
UV-Vis spectra, molecular orbitals, conformers — all in one fast, interactive
window.

See the tools in action: [build a molecule](#molecule-editor),
[optimize its geometry](#geometry-optimization), [animate vibrations](#vibrations),
[view orbitals](#orbital-viewer), [inspect excited states](#uv-vis),
[find conformers](#conformational-analysis), or [measure a structure](#measurements).

**Author:** Peter Szabo
**Affiliations:** KU Leuven & BIRA-IASB, Belgium
**Join Discord:** https://discord.gg/bA32eVnCQ

## Download

Get the current release from the
[Releases page](https://github.com/peter88szabo/Beavyr/releases):

| Platform | File | Install |
|---|---|---|
| Windows | `beavyr-setup.exe` | Run it |
| macOS | `beavyr-macos.dmg` | Open it, drag Beavyr to Applications |
| Debian, Ubuntu, Mint | `beavyr_amd64.deb` | `sudo apt install ./beavyr_amd64.deb` |
| Arch, Manjaro | build with `packaging/PKGBUILD` | `makepkg -si` |

No Python, no separate runtime, nothing else to install.

## What you can do

The interface is an icon rail down the side; each icon opens one window. Any
number can be open at once, and each keeps its own state.

## Molecule Editor

Build or import molecules; edit atoms, fragments, coordinates, and hydrogens. *Check contacts, charge, and spin before calculating.*

### Standard molecules and fragments

Add or replace atoms, attach fragments, edit internal coordinates, add missing hydrogens, and clean up structures with DREIDING.

<img src="Images/Molecule_Builder.png" alt="Molecule Editor with atoms, fragments, and geometry controls" width="100%">

### Coordination complexes

Build common coordination geometries, chelates, sandwich complexes, and crown ethers with editable sites and ligands.

<img src="Images/Molecule_Builder_Coordination.png" alt="Molecule Editor building a coordination complex" width="100%">

### Peptides and proteins

Build sequences and edit residues, caps, disulfides, and rotamers.

<img src="Images/Molecule_Builder_Peptide.png" alt="Peptide Builder with sequence and residue controls" width="100%">

## Quantum Chemistry

**ORCA · xTB · MRCC · PySCF · Psi4 · Behemoth · SO3LR/Tauri · Sparrow · sTDA-xTB · DREIDING**

**Jobs:** Energy · Gradients · Hessians · Opt · Freq/Opt+Freq · Scans · TS · IRC (ORCA/Psi4) · Excited states/UV-Vis · MECP/spin crossing.

### Methods

| Method family | Examples available, depending on the engine |
|---|---|
| **Force fields and fast methods** | DREIDING, GFN-FF, GFN1/GFN2-xTB, Sparrow, SO3LR/Tauri, TASI |
| **HF and DFT** | Hartree–Fock; GGA, meta-GGA, hybrid, range-separated, and double-hybrid functionals, with basis and dispersion variants |
| **MP2 and related correlation** | MP2, RI-MP2, MP2-F12, dRPA |
| **Coupled cluster** | CCSD, CCSD(T), DLPNO-CCSD(T), and F12 variants; MRCC also offers CCSDT, CCSDT(Q), and CCSDTQ |
| **Multireference** | CASSCF and NEVPT2 with active-electron and active-orbital controls |
| **Excited states** | TDHF/CIS, TD-DFT/TDA, ADC(2), SCS-ADC(2), SOS-ADC(2), sTDA/sTD-DFT |

*The selector shows the exact methods, functionals, and basis sets for each engine; unsupported job combinations are disabled. External engines are configured separately.*

<img src="Images/Quantum_Chem_panel.png" alt="Quantum Chemistry" width="100%">

## Post-processing

Normal-mode animation · IR spectra · Thermochemistry · Vibronic absorption/fluorescence/Raman · ORCA output diagnostics.

<img src="Images/Quantum_Chem_panel_and_Freq_analysis.png" alt="Frequency and thermochemistry" width="100%">

<a name="uv-vis"></a>
## UV-Vis Spectra

Excited-state energies and oscillator strengths · Absorption spectra · Orbital contributions and matching Molden surfaces.

<img src="Images/UV-Vis_spectrum.png" alt="UV-Vis spectrum" width="100%">

## Conformer Search

DREIDING/xTB conformer and ring-pucker search, energy and population ranking, xTB re-ranking, and XYZ trajectory export.

<img src="Images/Conformer_Search.png" alt="Conformer Search" width="100%">

## TS Initial Guess

RDA and Poor Man's NEB reaction-path guesses from reactant/product endpoints. **Confirm every guess with TS optimization and frequencies.**

<img src="Images/TS_intial_guess_genration.png" alt="TS Generation" width="100%">

## Surface Tools

Molden orbitals, electron/spin density, trajectory wavefunctions, atomic polarizability, and Fukui/reactivity surfaces.

<img src="Images/Surface_tool_orbitals.png" alt="Orbital surfaces" width="100%">

<img src="Images/Surface_tool_reactivity_index.png" alt="Reactivity and polarizability" width="100%">

## PES Sampling

Unimolecular, bimolecular, and reaction-path XYZ datasets from normal modes, with thermal/TS/rotor sampling, overlap filters, and diverse subsets. **Geometries only—not PES energies or MD.**

<img src="Images/PES_sampling_for_MachineLearning_PES.png" alt="PES Sampling" width="100%">

## Trajectories & Measurements

Playback, overlays, energy/RMSD plots, structure comparison, dataset filtering, and distance/angle/dihedral measurements. Save projects and fragments; export images, data, and animations.

<img src="Images/Measurment.png" alt="Measurements" width="100%">

---

[Download](https://github.com/peter88szabo/Beavyr/releases) · [Build from source](UBUNTU_BUILD_DEPENDENCIES.txt) · [Packaging](packaging/README.md) · [GPL-3.0 license](LICENSE)

*External engines and model weights are not bundled and retain their own licenses.*
