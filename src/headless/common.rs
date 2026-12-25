//! What the headless tasks share: reading the structure, choosing the level, finding the
//! programs, and writing a conformer set as a multi-frame XYZ.

use std::path::{Path, PathBuf};

use bevy::prelude::Vec3;

use crate::conformer::{ConformerSettings, SearchEngine, Thoroughness};
use crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM;
use crate::molecule::Molecule;
use crate::qchem_interfaces::program::QcProgram;
use crate::qchem_interfaces::xtb_optimize::resolve_program_executable;

use super::args::Args;

/// The options every search accepts, with their help lines.
pub const SEARCH_VALUED: &[&str] = &[
    "input",
    "output",
    "level",
    "xtb",
    "behemoth",
    "charge",
    "mult",
    "thoroughness",
    "ncore",
    "window",
    "max",
    "freeze-bond",
];
pub const SEARCH_FLAGS: &[&str] = &["random"];

pub const SEARCH_HELP: &str = "    --input FILE          starting structure, XYZ in Å (first frame is used)      [required]
    --output FILE         multi-frame XYZ to write      [default: <input>_<task>.xyz]
    --level NAME          energy model, named as in the Conformer Search panel:
                            DREIDING, GFN-FF, GFN1-xTB, GFN2-xTB, TASI   [default: DREIDING]
    --xtb PATH            Grimme's xtb executable, for GFN-FF/GFN1-xTB/GFN2-xTB
                            (absolute path, or a name found on PATH)
                            [default: $BEAVYR_XTB, else `xtb` on PATH]
    --behemoth PATH       Behemoth executable, for TASI   [default: $BEAVYR_BEHEMOTH, else `behemoth`]
    --charge N            total charge                                        [default: 0]
    --mult N              spin multiplicity, 2S+1 (2 for a radical)           [default: 1]
    --thoroughness T      quick, normal or thorough                      [default: normal]
    --ncore N             structures optimised at once                        [default: 4]
    --window KCAL         keep conformers within this window of the lowest   [default: 10]
    --max N               write at most the N lowest-ranked results found
                            (0 writes an empty file)       [default: all]
    --freeze-bond I,J     do not sample the torsion about bond I-J (repeat for several): keeps
                            a C=C (enol, alkene) or allyl configuration as given; bonds that
                            look double by length and are still sampled are listed at start
    --random              do not fix the random seed (the default is reproducible)";

/// The level, by the name the Conformer Search panel shows, case-insensitively, or by a short
/// alias (`gfn2`, `gfnff`, ...). The panel's own labels are the canonical spelling so a setting
/// read off the GUI can be typed here unchanged.
pub fn parse_level(text: &str) -> Result<SearchEngine, String> {
    let wanted = text.trim().to_ascii_lowercase();
    for engine in SearchEngine::ALL {
        if engine.label().to_ascii_lowercase() == wanted {
            return Ok(engine);
        }
    }
    match wanted.as_str() {
        "gfn2" | "gfn2xtb" | "xtb" => Ok(SearchEngine::Gfn2),
        "gfn1" | "gfn1xtb" => Ok(SearchEngine::Gfn1),
        "gfnff" | "gfn-ff" | "ff" => Ok(SearchEngine::GfnFf),
        "tasi" | "behemoth" => Ok(SearchEngine::Tasi),
        _ => Err(format!(
            "unknown level {text:?}; choose one of: {}",
            SearchEngine::ALL
                .iter()
                .map(|e| e.label())
                .collect::<Vec<_>>()
                .join(", ")
        )),
    }
}

fn parse_thoroughness(text: &str) -> Result<Thoroughness, String> {
    match text.trim().to_ascii_lowercase().as_str() {
        "quick" => Ok(Thoroughness::Quick),
        "normal" => Ok(Thoroughness::Normal),
        "thorough" => Ok(Thoroughness::Thorough),
        _ => Err(format!(
            "unknown thoroughness {text:?}; choose quick, normal or thorough"
        )),
    }
}

/// Finds an external program the way the GUI's path fields do: an absolute path is checked as
/// given, a bare name is looked up on `PATH`.
pub fn resolve_program(
    program: QcProgram,
    given: Option<&str>,
    env: &str,
    fallback: &str,
) -> Result<PathBuf, String> {
    let from_env = std::env::var(env).ok();
    let configured = given
        .map(str::to_string)
        .or(from_env)
        .unwrap_or_else(|| fallback.to_string());
    resolve_program_executable(program, &configured)
}

/// The structure named by `--input`: first frame, bonds perceived as the viewer does on load.
pub fn read_input(args: &Args) -> Result<(PathBuf, Molecule), String> {
    let path = PathBuf::from(
        args.value("input")
            .ok_or("--input FILE is required (the starting structure, XYZ)")?,
    );
    let text = std::fs::read_to_string(&path)
        .map_err(|e| format!("could not read {}: {e}", path.display()))?;
    let (atoms, coords, _more_frames) = crate::molecule::parse_xyz_first_frame_angstrom(&text);
    if atoms.is_empty() {
        return Err(format!("{} holds no atoms", path.display()));
    }
    let mut mol = Molecule::empty();
    mol.atoms = atoms;
    mol.pos = coords
        .iter()
        .map(|c| Vec3::new(c[0] as f32, c[1] as f32, c[2] as f32))
        .collect();
    // The viewer's default bond scale and H-bond cutoff, so a structure perceives the same
    // bonding here as it does when opened in the GUI.
    mol.recompute_bonds(1.2, 2.5);
    Ok((path, mol))
}

/// Builds the search settings from the shared options.
pub fn search_settings(args: &Args, natoms: usize) -> Result<ConformerSettings, String> {
    let engine = parse_level(args.value("level").unwrap_or("DREIDING"))?;
    let mut settings = ConformerSettings {
        engine,
        thoroughness: parse_thoroughness(args.value("thoroughness").unwrap_or("normal"))?,
        reproducible: !args.flag("random"),
        // Four by default: a command-line run usually shares the machine.
        ncore: args.parsed("ncore", 4usize)?.max(1),
        energy_window_kcal: args.parsed("window", 10.0f64)?,
        charge: args.parsed("charge", 0i32)?,
        multiplicity: args.parsed("mult", 1i32)?,
        frozen_bonds: frozen_bonds(args, natoms)?,
        ..ConformerSettings::default()
    };
    if settings.multiplicity < 1 {
        return Err("--mult must be at least 1".into());
    }
    if engine.needs_xtb() {
        settings.xtb_binary = Some(resolve_program(
            QcProgram::Xtb,
            args.value("xtb"),
            "BEAVYR_XTB",
            "xtb",
        )?);
    }
    if engine.needs_behemoth() {
        settings.behemoth_binary = Some(resolve_program(
            QcProgram::Behemoth,
            args.value("behemoth"),
            "BEAVYR_BEHEMOTH",
            "behemoth",
        )?);
    }
    Ok(settings)
}

/// `--freeze-bond I,J` options, as zero-based pairs.
fn frozen_bonds(args: &Args, natoms: usize) -> Result<Vec<[usize; 2]>, String> {
    args.values("freeze-bond")
        .into_iter()
        .map(|text| {
            super::args::atom_list(text, 2, natoms)
                .map(|a| [a[0], a[1]])
                .map_err(|e| format!("--freeze-bond {e}"))
        })
        .collect()
}

/// The likely double bonds that are not frozen, one line each, ready to print.
/// See [`crate::conformer::likely_double_bonds`].
pub fn unfrozen_double_bonds(mol: &Molecule, frozen: &[[usize; 2]]) -> Vec<String> {
    crate::conformer::likely_double_bonds(mol)
        .into_iter()
        .filter(|&(a, b, _)| !frozen.iter().any(|&[p, q]| (p, q) == (a, b) || (p, q) == (b, a)))
        .map(|(a, b, length)| {
            format!(
                "{}{}-{}{} is {length:.3} Å, short enough to be double; if the search samples its \
                 torsion its configuration can change (--freeze-bond {},{} keeps it)",
                mol.atoms[a],
                a + 1,
                mol.atoms[b],
                b + 1,
                a + 1,
                b + 1
            )
        })
        .collect()
}

/// One line when the search threw optimised structures away because they reacted.
pub fn report_rejected_products(outcome: &crate::conformer::ConformerOutcome) {
    if outcome.topology_changes > 0 {
        println!(
            "  rejected      {} optimised structures whose bonding changed: reaction products on \
             this level, not conformers",
            outcome.topology_changes
        );
    }
}

/// `--max N`, including zero, or everything when the option is absent.
pub fn max_kept(args: &Args) -> Result<usize, String> {
    args.parsed("max", usize::MAX)
}

/// Where to write: `--output`, or next to the input as `<stem>_<task>.xyz`.
pub fn output_path(args: &Args, input: &Path, task: &str) -> PathBuf {
    if let Some(given) = args.value("output") {
        return PathBuf::from(given);
    }
    let stem = input
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "structure".to_string());
    input.with_file_name(format!("{stem}_{task}.xyz"))
}

/// One frame of a multi-frame XYZ.
pub fn xyz_frame(atoms: &[String], positions_angstrom: &[f64], comment: &str) -> String {
    let mut out = format!("{}\n{}\n", atoms.len(), comment.replace('\n', " "));
    for (symbol, p) in atoms.iter().zip(positions_angstrom.chunks_exact(3)) {
        out.push_str(&format!(
            "{symbol:<2} {:16.10} {:16.10} {:16.10}\n",
            p[0], p[1], p[2]
        ));
    }
    out
}

/// Positions of a molecule as a flat bohr vector, the optimiser's units.
pub fn coords_bohr(mol: &Molecule) -> Vec<f64> {
    mol.pos
        .iter()
        .flat_map(|p| {
            [
                p.x as f64 / BOHR_TO_ANGSTROM,
                p.y as f64 / BOHR_TO_ANGSTROM,
                p.z as f64 / BOHR_TO_ANGSTROM,
            ]
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn levels_accept_panel_labels_and_aliases() {
        assert_eq!(parse_level("GFN2-xTB").unwrap(), SearchEngine::Gfn2);
        assert_eq!(parse_level("gfn2-xtb").unwrap(), SearchEngine::Gfn2);
        assert_eq!(parse_level("gfn2").unwrap(), SearchEngine::Gfn2);
        assert_eq!(parse_level("GFN-FF").unwrap(), SearchEngine::GfnFf);
        assert_eq!(parse_level("DREIDING").unwrap(), SearchEngine::Dreiding);
        assert_eq!(parse_level("TASI (Behemoth)").unwrap(), SearchEngine::Tasi);
        assert!(parse_level("PM7").is_err());
    }

    #[test]
    fn max_accepts_zero_and_defaults_to_the_full_ensemble() {
        let parse = |argv: &[&str]| {
            let argv: Vec<String> = argv.iter().map(|value| value.to_string()).collect();
            Args::parse(&argv, SEARCH_VALUED, SEARCH_FLAGS).unwrap()
        };
        assert_eq!(max_kept(&parse(&["--max", "0"])).unwrap(), 0);
        assert_eq!(max_kept(&parse(&["--max", "3"])).unwrap(), 3);
        assert_eq!(max_kept(&parse(&[])).unwrap(), usize::MAX);
        assert!(max_kept(&parse(&["--max", "-1"])).is_err());
    }
}
