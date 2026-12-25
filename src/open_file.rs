//! The Structure panel's file picker. Route ambiguous outputs by content,
//! using the same recognisers as command-line opening.
use std::path::{Path, PathBuf};

use crate::cli::{self, FileKind};
use crate::orca_output_ui::{Panel, Targets};
use crate::qchem_interfaces::xtb_freq;
use crate::ui_layout::Tab;
use bevy::prelude::MessageWriter;

pub const LABEL: &str = "Open File";

const STRUCTURES: &[&str] = &["xyz", "pdb", "ent", "cif", "mmcif"];
const OUTPUTS: &[&str] = &["out", "log", "output", "txt"];
const ANALYSIS: &[&str] = &["hess", "engrad", "molden", "input", "mld"];

pub fn pick() -> Option<PathBuf> {
    let extensions = |group: &[&str]| {
        group
            .iter()
            .flat_map(|ext| [ext.to_string(), ext.to_ascii_uppercase()])
            .collect::<Vec<_>>()
    };
    let structures = extensions(STRUCTURES);
    let outputs = extensions(OUTPUTS);
    let analysis = extensions(ANALYSIS);
    let all = [&structures[..], &outputs[..], &analysis[..]].concat();
    let dialog = crate::recent_dir::open()
        .set_title("Open File")
        .add_filter("All supported files", &all)
        .add_filter("Structures and trajectories", &structures)
        .add_filter("ORCA and other calculation outputs", &outputs)
        .add_filter("Hessians, gradients and Molden orbitals", &analysis)
        .add_filter("All files", &["*"]);
    crate::recent_dir::pick_file(dialog)
}

pub fn read_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("Cannot read {}: {e}", path.display()))?;
    if bytes.contains(&0) {
        return Err(format!(
            "{} appears to be binary. Choose a text output.",
            path.display()
        ));
    }
    Ok(String::from_utf8(bytes)
        .unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned()))
}

/// Returns whether the current structure was replaced. Text-only results
/// must leave the molecule, trajectory and any draft coordinates intact.
pub fn load(
    path: &Path,
    targets: Targets<'_>,
    panel: &mut Panel,
    orbitals: &mut crate::orbitals::OrbitalState,
    changed: &mut MessageWriter<crate::events::MoleculeChanged>,
) -> Result<bool, String> {
    let text = if path.extension().is_some_and(|ext| {
        OUTPUTS
            .iter()
            .any(|suffix| ext.eq_ignore_ascii_case(suffix))
    }) {
        Some(read_text(path)?)
    } else {
        None
    };
    let kind = match text.as_deref() {
        Some(text) => cli::classify_output(text),
        None => cli::classify(path, ""),
    };
    let name = path.file_name().unwrap_or_default().to_string_lossy();
    let t = targets;
    let previous = if matches!(
        kind,
        FileKind::Xyz | FileKind::Protein | FileKind::Hessian | FileKind::Molden
    ) {
        t.history.before(t.mol, t.trajectory)
    } else {
        None
    };
    let mut replaced = false;
    match kind {
        FileKind::OrcaOutput => {
            return panel
                .load_text(path, text.unwrap(), t, changed)
                .map(|(_, replaced)| replaced);
        }
        FileKind::Xyz | FileKind::Protein => {
            let count = crate::ui::load_xyz_from_path(
                path,
                t.xyz,
                t.trajectory,
                t.mol,
                t.settings,
                t.camera,
                changed,
            )?;
            if count > 1 {
                t.layout.open[Tab::Trajectory.index()] = true;
            }
            replaced = true;
        }
        FileKind::Molden => {
            if !crate::orbitals::ui::load_molden_from_path(
                path, orbitals, t.mol, t.settings, changed,
            ) {
                return Err(orbitals
                    .warning
                    .clone()
                    .unwrap_or_else(|| format!("Cannot read {name}.")));
            }
            replaced = true;
        }
        FileKind::Hessian | FileKind::Engrad => {
            if t.task.is_running() {
                return Err(
                    "A frequency calculation is running. Open this file when it finishes.".into(),
                );
            }
            let loaded = if kind == FileKind::Engrad {
                xtb_freq::load_gradient_from_path(path, t.frequencies, t.task, t.trajectory)
            } else {
                xtb_freq::load_hessian_from_path(path, t.frequencies, t.task)
            };
            if !loaded {
                if let Some(text) = text {
                    // A Gaussian job can be perfectly readable without a frequency section.
                    panel.show_text(path, text);
                    return Ok(false);
                }
                return Err(t
                    .task
                    .last_message
                    .clone()
                    .unwrap_or_else(|| format!("Cannot read {name}.")));
            }
            if matches!(kind, FileKind::Hessian | FileKind::Engrad) {
                if let Some((atoms, pos)) = t.task.pending_geometry.take() {
                    t.mol.topology = None;
                    t.mol.atoms = atoms;
                    t.mol.pos = pos;
                    t.mol
                        .recompute_bonds(t.settings.bond_thresh_scale, t.settings.hbond_cutoff);
                    changed.write(crate::events::MoleculeChanged::parse_xyz(true));
                    replaced = true;
                }
            }
        }
        FileKind::TdDft => {
            if !crate::uvvis::ui::load_tddft_from_path(path, t.uvvis) {
                panel.show_text(path, text.unwrap());
                return Ok(false);
            }
        }
        FileKind::OutputWithNothingUsable => {}
        FileKind::Unrecognised => {
            return Err(format!("Unsupported file {name}. Choose a structure, calculation output, Hessian, gradient or Molden file."));
        }
    }
    if let Some(text) = text {
        panel.show_text(path, text);
    }
    if replaced {
        if matches!(kind, FileKind::Hessian | FileKind::Molden) {
            t.trajectory.clear_for_structure();
            t.xyz.last_dir = path.parent().map(Path::to_owned);
            t.xyz.current_file = Some(path.to_owned());
            t.xyz.text = crate::ui::format_xyz_from_molecule(t.mol);
            t.xyz.warning = None;
            t.settings.geometry_dirty = true;
            t.settings.bond_topology_dirty = true;
            if let Some(center) = crate::ui::compute_centroid(&t.mol.pos) {
                t.camera.target = center;
            }
        }
        if !matches!(kind, FileKind::Hessian | FileKind::Engrad) {
            xtb_freq::invalidate_frequency_for_new_geometry(
                t.frequencies,
                t.task,
                t.trajectory,
            );
        } else {
            t.frequencies.selected_mode = None;
        }
        t.history.replaced(previous, t.mol, t.trajectory, &name);
    }
    if let Some(tab) = kind.window() {
        t.layout.open[tab.index()] = true;
    }
    Ok(replaced)
}
