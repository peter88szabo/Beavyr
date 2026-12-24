<p align="center"><img src="packaging/beavyr.svg" alt="Beavyr" width="100" height="100"></p>

<h1 align="center">Beavyr</h1>

<p align="center"><strong>A molecular viewer for chemists</strong></p>

Load a structure or build one from scratch, watch a trajectory or reaction, and explore quantum-chemistry results—normal modes, IR and UV-Vis spectra, molecular orbitals, and conformers—in one interactive window.

<p align="center"><strong>Author:</strong> Peter Szabo<br>
<strong>Affiliations:</strong> KU Leuven & BIRA-IASB, Belgium<br>
<a href="https://discord.gg/bA32eVnCQ">Join Discord</a> ·
<a href="https://github.com/peter88szabo/Beavyr/releases"><strong>Download the current release</strong></a><br>
Windows · macOS · Debian/Ubuntu · Arch Linux</p>

## Molecule Editor

Build or import molecules; edit atoms, fragments, coordinates, and hydrogens. Includes coordination-complex templates and peptide/protein tools. *Check contacts, charge, and spin before calculating.*

<table><tr>
<td align="center" width="33%"><img src="Images/Molecule_Builder.png" alt="Molecule builder" width="100%"><br><strong>Molecules</strong></td>
<td align="center" width="33%"><img src="Images/Molecule_Builder_Coordination.png" alt="Coordination builder" width="100%"><br><strong>Coordination</strong></td>
<td align="center" width="33%"><img src="Images/Molecule_Builder_Peptide.png" alt="Peptide builder" width="100%"><br><strong>Peptides</strong></td>
</tr></table>

## Quantum Chemistry

**ORCA · xTB · MRCC · PySCF · Psi4 · Behemoth · SO3LR/Tauri · Sparrow · sTDA-xTB · DREIDING**

**Jobs:** Energy · Gradients · Hessians · Opt · Freq/Opt+Freq · Scans · TS · IRC (ORCA/Psi4) · Excited states/UV-Vis · MECP/spin crossing.

*Methods and jobs depend on the engine; unsupported combinations are disabled. External engines are configured separately.*

![Quantum Chemistry](Images/Quantum_Chem_panel.png)

## Post-processing

Normal-mode animation · IR spectra · Thermochemistry · UV-Vis · Vibronic absorption/fluorescence/Raman · ORCA output diagnostics.

![Frequency and thermochemistry](Images/Quantum_Chem_panel_and_Freq_analysis.png)

![UV-Vis spectrum](Images/UV-Vis_spectrum.png)

## Conformer Search

DREIDING/xTB conformer and ring-pucker search, energy and population ranking, xTB re-ranking, and XYZ trajectory export.

![Conformer Search](Images/Conformer_Search.png)

## TS Initial Guess

RDA and Poor Man's NEB reaction-path guesses from reactant/product endpoints. **Confirm every guess with TS optimization and frequencies.**

![TS Generation](Images/TS_intial_guess_genration.png)

## Surface Tools

Molden orbitals, electron/spin density, trajectory wavefunctions, atomic polarizability, and Fukui/reactivity surfaces.

![Orbital surfaces](Images/Surface_tool_orbitals.png)

![Reactivity and polarizability](Images/Surface_tool_reactivity_index.png)

## PES Sampling

Unimolecular, bimolecular, and reaction-path XYZ datasets from normal modes, with thermal/TS/rotor sampling, overlap filters, and diverse subsets. **Geometries only—not PES energies or MD.**

![PES Sampling](Images/PES_sampling_for_MachineLearning_PES.png)

## Trajectories & Measurements

Playback, overlays, energy/RMSD plots, structure comparison, dataset filtering, and distance/angle/dihedral measurements. Save projects and fragments; export images, data, and animations.

![Measurements](Images/Measurment.png)

---

[Download](https://github.com/peter88szabo/Beavyr/releases) · [Build from source](UBUNTU_BUILD_DEPENDENCIES.txt) · [Packaging](packaging/README.md) · [GPL-3.0 license](LICENSE)

*External engines and model weights are not bundled and retain their own licenses.*
