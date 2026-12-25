#![allow(dead_code)]

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

const BOHR_TO_ANGSTROM: f64 = 0.529_177_210_903;

#[derive(Clone, Debug)]
pub struct QcInput {
    pub path: PathBuf,
    pub functional: String,
    pub charge: i32,
    pub multiplicity: i32,
    pub additional: String,
    pub wfu: bool,
}

/// Reads the total energy, in Hartree, from xTB's standard output.
///
/// xTB prints it twice and boxes both, so the number is never the last thing on its line:
///
/// ```text
///          :: total energy              -0.327368812180 Eh    ::
///           | TOTAL ENERGY               -0.327368812180 Eh   |
/// ```
///
/// Taking the last whitespace token therefore yields `::` or `|`. The number is the first token
/// on the line that parses as one, which holds for both layouts and survives whatever decoration
/// a future version puts around them.
pub fn parse_xtb_energy(output: &str) -> Result<f64, String> {
    for line in output.lines() {
        if !line.to_ascii_uppercase().contains("TOTAL ENERGY") {
            continue;
        }
        if let Some(energy) = line
            .split_whitespace()
            .find_map(|token| token.parse::<f64>().ok())
        {
            if !energy.is_finite() {
                return Err("xTB returned a non-finite energy".into());
            }
            return Ok(energy);
        }
    }
    Err("Total energy not found in XTB output".to_string())
}

/// xTB writes to the same file for every geometry, including failed attempts.
pub(super) fn clear_gradient(path: &Path) -> Result<(), String> {
    match fs::remove_file(path) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(format!(
            "Could not clear previous xTB gradient {}: {e}",
            path.display()
        )),
    }
}

pub fn parse_xtb_grad(gradfile: &Path, natom: usize) -> Result<Vec<f64>, String> {
    let data = fs::read_to_string(gradfile).map_err(|e| {
        format!(
            "Could not read the new xTB gradient {}: {e}",
            gradfile.display()
        )
    })?;
    let gradient = super::hessian_file::parse_turbomole_gradient(&data, natom)?;
    if gradient.iter().any(|g| !g.is_finite()) {
        return Err("xTB returned a non-finite gradient".into());
    }
    Ok(gradient)
}

fn validate_structure(atoms: &[String], q_bohr: &[f64]) -> Result<(), String> {
    crate::calculation_geometry::ensure_real_atoms(atoms)?;
    let expected = atoms
        .len()
        .checked_mul(3)
        .ok_or_else(|| "Too many atoms for a coordinate array".to_string())?;
    if q_bohr.len() != expected {
        return Err("Coordinate length does not match atom count".to_string());
    }
    if q_bohr.iter().any(|value| !value.is_finite()) {
        return Err("Coordinates must be finite".to_string());
    }
    Ok(())
}

pub fn print_structure(atoms: &[String], q_bohr: &[f64], filename: &Path) -> Result<(), String> {
    validate_structure(atoms, q_bohr)?;
    let atoms = crate::calculation_geometry::canonical_real_atoms(atoms)?;
    let mut file = fs::File::create(filename)
        .map_err(|e| format!("Failed to create XYZ file: {e}"))?;
    writeln!(file, "{}", atoms.len()).map_err(|e| e.to_string())?;
    writeln!(
        file,
        "Temporary structure for XTB energy/gradient"
    )
    .map_err(|e| e.to_string())?;

    for (i, atom) in atoms.iter().enumerate() {
        let jx = 3 * i;
        let jy = 3 * i + 1;
        let jz = 3 * i + 2;
        writeln!(
            file,
            "{:>3} {:>15.12} {:>15.12} {:>15.12}",
            atom,
            q_bohr[jx] * BOHR_TO_ANGSTROM,
            q_bohr[jy] * BOHR_TO_ANGSTROM,
            q_bohr[jz] * BOHR_TO_ANGSTROM
        )
        .map_err(|e| e.to_string())?;
    }

    Ok(())
}

fn build_command_args(
    inputfile: &str,
    charge: i32,
    multiplicity: i32,
    arg: &str,
    additional: &str,
    restart: bool,
) -> Vec<String> {
    let mut args = Vec::new();
    args.push(inputfile.to_string());
    args.push("-c".to_string());
    args.push(charge.to_string());
    if multiplicity > 1 {
        args.push("-u".to_string());
        args.push((multiplicity - 1).to_string());
    }
    if !arg.is_empty() {
        args.push(arg.to_string());
    }
    if !additional.trim().is_empty() {
        args.extend(additional.split_whitespace().map(|s| s.to_string()));
    }
    if restart {
        args.extend([
            "--etemp",
            "1000.0",
            "--gfnff",
            "--acc",
            "200",
        ]
        .iter()
        .map(|s| s.to_string()));
    }
    args
}

/// Runs xTB once, in `workdir`.
///
/// The directory is a parameter rather than the process's own, and has to be: xTB is given a fixed
/// input file name and writes its gradient to a fixed name beside it, so two calls sharing a
/// directory overwrite each other's files. Passing one in means a caller can give every
/// calculation its own -- which is what makes it safe to drive xTB in a loop, or from several
/// threads at once, as re-ranking a set of conformers does.
/// What one xTB call produced, and whether it is what was asked for.
#[derive(Debug, Clone, PartialEq)]
pub struct XtbCall {
    pub energy: f64,
    pub gradient: Vec<f64>,
    /// Set when the requested method failed and the retry produced this
    /// number instead.
    ///
    /// The retry is not the same calculation. It switches to the GFN-FF force
    /// field at a raised electronic temperature and loose accuracy, which is a
    /// reasonable way to get *an* answer out of a structure whose
    /// self-consistent field will not converge -- but it is a different energy
    /// surface, and its total energies are not on the same scale as GFN2's.
    /// Ranking one against the others without saying so would put a conformer
    /// somewhere meaningless and look like a result, so every caller is told.
    pub fell_back: bool,
}

/// Run xTB at aligned, real atoms. Dummy filtering belongs to panel preparation, not this
/// low-level boundary, because gradient parsing uses the same atom count as the input writer.
pub fn call_xtb_in(
    workdir: &Path,
    q_bohr: &[f64],
    atoms: &[String],
    qcinput: &QcInput,
    arg: &str,
) -> Result<XtbCall, String> {
    // Validate the complete input before creating the workdir or writing any
    // file; print_structure repeats this as defense in depth for direct users.
    validate_structure(atoms, q_bohr)?;
    if qcinput.path.as_os_str().is_empty() {
        return Err("XTB path is empty".to_string());
    }
    fs::create_dir_all(workdir)
        .map_err(|e| format!("Failed to create {}: {e}", workdir.display()))?;

    // Named relative to `workdir`, which is also the process's working directory, so xTB reads
    // and writes inside it.
    let inputfile = "xtb_geom_file_for_abinitioMD.xyz";
    let gradfile = workdir.join("gradient");

    print_structure(atoms, q_bohr, &workdir.join(inputfile))?;

    for fell_back in [false, true] {
        if arg == "--grad" {
            clear_gradient(&gradfile)?;
        }
        let args = build_command_args(
            inputfile,
            qcinput.charge,
            qcinput.multiplicity,
            arg,
            &qcinput.additional,
            fell_back,
        );
        let output = Command::new(&qcinput.path)
            .current_dir(workdir)
            .args(args)
            .output()
            .map_err(|e| format!("Failed to run xTB: {e}"))?;
        if !output.status.success() {
            continue;
        }
        let energy = parse_xtb_energy(&String::from_utf8_lossy(&output.stdout))?;
        let gradient = if arg == "--grad" {
            parse_xtb_grad(&gradfile, atoms.len())?
        } else {
            vec![0.0; atoms.len() * 3]
        };
        return Ok(XtbCall {
            energy,
            gradient,
            fell_back,
        });
    }
    Err("xTB failed on both the requested method and the GFN-FF retry".into())
}

/// Runs xTB in the process's own working directory.
///
/// Kept for the imported code that expects it. Prefer [`call_xtb_in`]: this one cannot be used
/// twice concurrently, and leaves its scratch files wherever Beavyr happens to be running.
pub fn call_xtb(
    q_bohr: &[f64],
    atoms: &[String],
    qcinput: &QcInput,
    arg: &str,
) -> Result<XtbCall, String> {
    call_xtb_in(Path::new("."), q_bohr, atoms, qcinput, arg)
}

pub fn xtb_force(q_bohr: &[f64], atoms: &[String], qcinput: &QcInput) -> Result<Vec<f64>, String> {
    let call = call_xtb(q_bohr, atoms, qcinput, "--grad")?;
    Ok(call.gradient.into_iter().map(|g| -g).collect())
}

pub fn xtb_energy(
    file_wf: &Path,
    q_bohr: &[f64],
    atoms: &[String],
    qcinput: &QcInput,
) -> Result<f64, String> {
    let arg = if qcinput.wfu { "--molden" } else { "--dipole" };
    let energy = call_xtb(q_bohr, atoms, qcinput, arg)?.energy;

    if qcinput.wfu {
        fs::copy("molden.input", file_wf)
            .map_err(|e| format!("Failed to copy molden input: {e}"))?;
    }

    Ok(energy)
}

pub fn xtb_hessian(
    q_bohr: &mut [f64],
    atoms: &[String],
    qcinput: &QcInput,
) -> Result<Vec<Vec<f64>>, String> {
    validate_structure(atoms, q_bohr)?;
    let dx = 0.002_f64;
    let ndim = q_bohr.len();
    let mut hess = vec![vec![0.0_f64; ndim]; ndim];
    // Keep the caller's geometry untouched on both success and every error
    // return. A failed finite-difference evaluation must not poison the next
    // optimization step with a displaced coordinate.
    let mut displaced = q_bohr.to_vec();

    for i in 0..ndim {
        displaced[i] += dx;
        let grad_p = xtb_force(&displaced, atoms, qcinput)?;

        displaced[i] -= 2.0 * dx;
        let grad_m = xtb_force(&displaced, atoms, qcinput)?;

        for j in 0..ndim {
            hess[i][j] = 0.5 * (grad_p[j] - grad_m[j]) / dx;
        }

        displaced[i] += dx;
    }

    Ok(hess)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Both layouts xTB prints, taken verbatim from its output. The number is never last on the
    /// line, so a parser that takes the last token reads `::` or `|` and fails.
    #[test]
    fn the_total_energy_is_read_from_either_layout() {
        let boxed = concat!(
            "         :::::::::::::::::::::::::::::::::::::::::::::::::::::\n",
            "         :: total energy              -0.327368812180 Eh    ::\n",
            "         :: gradient norm              0.017706027413 Eh/a0 ::\n"
        );
        assert_eq!(parse_xtb_energy(boxed).unwrap(), -0.327_368_812_180);

        let summary = concat!(
            "           -------------------------------------------------\n",
            "          | TOTAL ENERGY               -0.327368812180 Eh   |\n",
            "          | GRADIENT NORM               0.017706027413 Eh/a |\n"
        );
        assert_eq!(parse_xtb_energy(summary).unwrap(), -0.327_368_812_180);
    }

    #[test]
    fn structure_writer_preserves_f64_precision() {
        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(
            &std::env::temp_dir(),
        )
        .unwrap();
        let path = dir.join("geometry.xyz");
        let coordinates_bohr = [
            1.234_567_123_456_7 / BOHR_TO_ANGSTROM,
            -0.000_000_123_456_789_1 / BOHR_TO_ANGSTROM,
            2.345_678_901_234_5 / BOHR_TO_ANGSTROM,
        ];
        let expected: Vec<f64> = coordinates_bohr
            .iter()
            .map(|value| value * BOHR_TO_ANGSTROM)
            .collect();
        assert!((expected[0] - expected[0] as f32 as f64).abs() > 1.0e-8);

        print_structure(&["He".to_string()], &coordinates_bohr, &path).unwrap();
        let text = fs::read_to_string(&path).unwrap();
        let (_, _, parsed) = crate::molecule::parse_xyz_angstrom(&text);
        for (actual, expected) in parsed[0].iter().zip(expected) {
            assert!(
                (actual - expected).abs() < 6.0e-13,
                "coordinate changed: {actual:.16} versus {expected:.16}"
            );
        }
        assert!(print_structure(
            &["He".to_string()],
            &[f64::NAN, 0.0, 0.0],
            &path
        )
        .is_err());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn dummy_atoms_are_rejected_before_xtb_can_start() {
        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(
            &std::env::temp_dir(),
        )
        .unwrap();
        let atoms = vec!["He".to_string(), "X".to_string()];
        let coordinates = [0.0; 6];
        let geometry = dir.join("geometry.xyz");
        let error = print_structure(&atoms, &coordinates, &geometry).unwrap_err();
        assert!(error.contains("Dummy"), "{error}");
        assert!(!geometry.exists(), "invalid input reached the XYZ writer");

        let input = QcInput {
            path: dir.join("missing-xtb"),
            functional: String::new(),
            charge: 0,
            multiplicity: 1,
            additional: String::new(),
            wfu: false,
        };
        let error = call_xtb_in(&dir, &coordinates, &atoms, &input, "--grad").unwrap_err();
        assert!(error.contains("Dummy"), "{error}");
        assert!(!dir.join("xtb_geom_file_for_abinitioMD.xyz").exists());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn malformed_coordinates_are_rejected_before_workdir_creation() {
        let root = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(
            &std::env::temp_dir(),
        )
        .unwrap();
        let workdir = root.join("must-not-exist");
        let input = QcInput {
            path: root.join("missing-xtb"),
            functional: String::new(),
            charge: 0,
            multiplicity: 1,
            additional: String::new(),
            wfu: false,
        };
        for coordinates in [vec![0.0; 2], vec![f64::NAN, 0.0, 0.0]] {
            assert!(call_xtb_in(
                &workdir,
                &coordinates,
                &["He".to_string()],
                &input,
                "--grad"
            )
            .is_err());
            assert!(!workdir.exists());
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn structure_writer_canonicalizes_elements_before_creating_the_file() {
        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(
            &std::env::temp_dir(),
        )
        .unwrap();
        let path = dir.join("geometry.xyz");
        print_structure(&["h".to_string()], &[0.0; 3], &path).unwrap();
        let text = fs::read_to_string(&path).unwrap();
        assert!(text.lines().nth(2).unwrap().trim_start().starts_with('H'), "{text}");
        assert!(!text.contains("h "), "{text}");
        let unknown = dir.join("unknown.xyz");
        assert!(print_structure(&["Energy".to_string()], &[0.0; 3], &unknown).is_err());
        assert!(!unknown.exists());
        fs::remove_dir_all(dir).unwrap();
    }

    /// The retry is a different calculation and says so.
    ///
    /// It switches to the GFN-FF force field at a raised electronic
    /// temperature, which is a reasonable way to get a number out of a
    /// structure whose self-consistent field will not converge. What is not
    /// reasonable is returning it as though the requested method produced it:
    /// a force-field total is not on the same scale as a GFN2 one, so ranking
    /// the two together puts a conformer somewhere meaningless and looks like
    /// a result. Every caller is told, and this is what tells them.
    #[test]
    fn the_retry_switches_method_and_must_be_reported() {
        let plain = build_command_args("in.xyz", 0, 1, "--grad", "", false);
        let retry = build_command_args("in.xyz", 0, 1, "--grad", "", true);

        // The requested method is GFN2 by default, and the retry is not it.
        assert!(!plain.iter().any(|a| a == "--gfnff"), "{plain:?}");
        assert!(retry.iter().any(|a| a == "--gfnff"), "{retry:?}");
        // And it loosens the calculation besides.
        assert!(retry.iter().any(|a| a == "--etemp"), "{retry:?}");
        assert!(retry.iter().any(|a| a == "--acc"), "{retry:?}");

        // A result that did not fall back says so, so a caller can tell the
        // two apart without inspecting the arguments.
        let honest = XtbCall { energy: -1.0, gradient: vec![0.0; 3], fell_back: false };
        assert!(!honest.fell_back);
        let substituted = XtbCall { energy: -1.0, gradient: vec![0.0; 3], fell_back: true };
        assert!(substituted.fell_back);
    }

    /// Output with no energy must be an error, not a zero -- which would quietly rank a conformer
    /// far below every other and look like a discovery.
    #[test]
    fn output_without_an_energy_is_an_error() {
        assert!(parse_xtb_energy("normal termination of xtb\n").is_err());
        assert!(parse_xtb_energy("| TOTAL ENERGY  not available |\n").is_err());
        assert!(parse_xtb_energy("").is_err());
        assert!(parse_xtb_energy("TOTAL ENERGY NaN Eh").is_err());
    }

    #[test]
    fn gradient_must_be_finite_and_match_the_atom_count() {
        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(&std::env::temp_dir())
            .unwrap();
        let file = dir.join("gradient");
        for data in [
            "0 0 0 H\nNaN 0 0",
            "0 0 0 H\n1 2",
            "0 0 0 H\n0 0 1 H\n1 2 3\n4 5 6",
        ] {
            fs::write(&file, format!("$grad\ncycle 1\n{data}\n$end\n")).unwrap();
            assert!(parse_xtb_grad(&file, 1).is_err(), "{data}");
        }
        fs::remove_dir_all(dir).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn each_gradient_attempt_requires_its_own_output() {
        use std::os::unix::fs::PermissionsExt;

        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(&std::env::temp_dir())
            .unwrap();
        let binary = dir.join("xtb");
        fs::write(
            &binary,
            r#"#!/bin/sh
echo "TOTAL ENERGY -1.0"
write_gradient() {
    printf '$grad\ncycle 1\n0 0 0 He\n%s 2 3\n$end\n' "$1" > gradient
}
case "$*" in
    *--gfnff*) if test -f fresh; then write_gradient 4; fi ;;
    *--dipole*) ;;
    *) if test -f fail; then write_gradient 9; exit 1; fi
       if test ! -f missing; then write_gradient 1; fi ;;
esac
"#,
        )
        .unwrap();
        fs::set_permissions(&binary, fs::Permissions::from_mode(0o700)).unwrap();
        let input = QcInput {
            path: binary,
            functional: String::new(),
            charge: 0,
            multiplicity: 1,
            additional: String::new(),
            wfu: false,
        };
        let run = |arg| call_xtb_in(&dir, &[0.0; 3], &["He".into()], &input, arg);
        assert_eq!(run("--grad").unwrap().gradient, [1.0, 2.0, 3.0]);
        run("--dipole").unwrap();
        assert!(dir.join("gradient").is_file());
        fs::write(dir.join("missing"), "").unwrap();
        assert!(run("--grad").unwrap_err().contains("gradient"));
        fs::write(dir.join("fail"), "").unwrap();
        assert!(run("--grad").unwrap_err().contains("gradient"));
        fs::write(dir.join("fresh"), "").unwrap();
        let retry = run("--grad").unwrap();
        assert!(retry.fell_back);
        assert_eq!(retry.gradient, [4.0, 2.0, 3.0]);
        fs::remove_dir_all(dir).unwrap();
    }
}
