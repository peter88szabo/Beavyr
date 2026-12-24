//! Molden-format reader.
//!
//! Handles the sections needed for orbital plotting: `[Atoms]`, `[GTO]`,
//! the pure-function declarations `[5D]/[5D7F]/[5D10F]/[7F]/[9G]`, and `[MO]`.
//!
//! Closed versus open shell follows Molden's own rule from `rdmolf.f`: the file
//! is open shell if and only if a `Spin= Beta` block appears.  Molden
//! distinguishes the two by token length (`Alpha` is 5 characters, `Beta` is
//! 4); we compare case-insensitively instead, which accepts the same files.

use bevy::prelude::*;

use super::basis::{BasisLayout, Shell};
#[path="../molden_conventions.rs"]
mod conventions;

/// Bohr radius in Angstrom, for `[Atoms] AU` files.
const BOHR_TO_ANGSTROM: f32 = 0.529_177_210_9;

#[derive(Debug, Clone)]
pub struct MolecularOrbital {
    /// Symmetry label as written, e.g. `1a`.
    pub symmetry: String,
    /// Orbital energy in Hartree.
    pub energy: f64,
    pub occupation: f64,
    /// One coefficient per basis function, in file order.
    pub coefficients: Vec<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[derive(serde::Serialize, serde::Deserialize)]
pub enum Spin {
    Alpha,
    Beta,
}

#[derive(Debug, Clone, Default)]
pub struct OrbitalData {
    pub atoms: Vec<String>,
    /// Positions in Angstrom, converted from Bohr when the header says so.
    pub positions: Vec<Vec3>,
    pub shells: Vec<Shell>,
    pub layout: BasisLayout,
    pub alpha: Vec<MolecularOrbital>,
    /// Empty for a closed-shell file.
    pub beta: Vec<MolecularOrbital>,
}

impl OrbitalData {
    pub fn is_open_shell(&self) -> bool {
        !self.beta.is_empty()
    }

    pub fn orbitals(&self, spin: Spin) -> &[MolecularOrbital] {
        match spin {
            Spin::Alpha => &self.alpha,
            Spin::Beta => &self.beta,
        }
    }

    /// Index of the highest occupied orbital in one spin set.
    ///
    /// Computed per set rather than from a total electron count: in an
    /// open-shell system the alpha and beta HOMOs are generally different
    /// orbitals.
    pub fn homo_index(&self, spin: Spin) -> Option<usize> {
        self.orbitals(spin)
            .iter()
            .enumerate()
            .filter(|(_, o)| o.occupation > 1.0e-6)
            .map(|(i, _)| i)
            .next_back()
    }
}

#[derive(Debug, Clone)]
pub struct MoldenError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for MoldenError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "{}", self.message)
        } else {
            write!(f, "line {}: {}", self.line, self.message)
        }
    }
}

fn err(line: usize, message: impl Into<String>) -> MoldenError {
    MoldenError {
        line,
        message: message.into(),
    }
}

/// Which angular momenta the file declares as pure spherical.
#[derive(Debug, Clone, Copy, Default)]
struct PureFlags {
    d: bool,
    f: bool,
    g: bool,
}

impl PureFlags {
    fn is_spherical(&self, l: u8) -> bool {
        match l {
            0 | 1 => true, // s and p have no Cartesian/pure distinction
            2 => self.d,
            3 => self.f,
            4 => self.g,
            _ => false,
        }
    }
}

/// Parse a finite Fortran-style real, accepting `D` exponents alongside `E`.
fn parse_real(token: &str) -> Option<f64> {
    token
        .parse::<f64>()
        .ok()
        .or_else(|| token.replace(['D', 'd'], "E").parse::<f64>().ok())
        .filter(|value| value.is_finite())
}

fn section_name(line: &str) -> Option<String> {
    let t = line.trim();
    if !t.starts_with('[') {
        return None;
    }
    let end = t.find(']')?;
    Some(t[1..end].trim().to_ascii_lowercase())
}

pub fn parse_molden(text: &str) -> Result<OrbitalData, MoldenError> {
    let lines: Vec<&str> = text.lines().collect();

    // Pure-function declarations may appear anywhere before or after [GTO],
    // so scan for them first.
    let mut pure = PureFlags::default();
    for line in &lines {
        match section_name(line).as_deref() {
            Some("5d") | Some("5d7f") => {
                pure.d = true;
                pure.f = true;
            }
            Some("5d10f") => pure.d = true,
            Some("7f") => pure.f = true,
            Some("9g") => pure.g = true,
            _ => {}
        }
    }

    let mut data = OrbitalData::default();
    let mut i = 0usize;
    let mut seen_mo = false;

    while i < lines.len() {
        let Some(name) = section_name(lines[i]) else {
            i += 1;
            continue;
        };

        match name.as_str() {
            "atoms" => {
                let angstrom = {
                    let rest = lines[i].to_ascii_lowercase();
                    // "[Atoms] AU" / "[Atoms] Angs"; default is Angstrom.
                    !(rest.contains("au") && !rest.contains("angs"))
                };
                i = parse_atoms(&lines, i + 1, angstrom, &mut data)?;
            }
            "gto" => {
                i = parse_gto(&lines, i + 1, pure, &mut data)?;
            }
            "mo" => {
                seen_mo = true;
                data.layout = BasisLayout::build(&data.shells);
                i = parse_mo(&lines, i + 1, &mut data)?;
            }
            _ => i += 1,
        }
    }

    if data.shells.is_empty() {
        return Err(err(0, "no [GTO] basis section found"));
    }
    if !seen_mo {
        return Err(err(0, "no [MO] section found"));
    }
    data.layout = BasisLayout::build(&data.shells);

    validate(&data)?;
    conventions::apply(&mut data, text).map_err(|e| err(0, e))?;
    // Convention conversion rewrites shells and can change orbital phases.
    // Validate the actual returned data, not only the parser's intermediate.
    validate(&data)?;
    Ok(data)
}

fn parse_atoms(
    lines: &[&str],
    mut i: usize,
    angstrom: bool,
    data: &mut OrbitalData,
) -> Result<usize, MoldenError> {
    let scale = if angstrom { 1.0 } else { BOHR_TO_ANGSTROM };

    while i < lines.len() {
        if section_name(lines[i]).is_some() {
            break;
        }
        let parts: Vec<&str> = lines[i].split_whitespace().collect();
        if parts.is_empty() {
            i += 1;
            continue;
        }
        if parts.len() != 6 {
            return Err(err(i + 1, format!("malformed [Atoms] row: {:?}", lines[i])));
        }
        if !parts[1]
            .parse::<usize>()
            .ok()
            .is_some_and(|index| index > 0)
        {
            return Err(err(i + 1, format!("bad [Atoms] atom index {:?}", parts[1])));
        }
        if parts[2].parse::<u32>().is_err() {
            return Err(err(
                i + 1,
                format!("bad [Atoms] atomic number {:?}", parts[2]),
            ));
        }
        let coord = |k: usize| -> Result<f32, MoldenError> {
            let value = parse_real(parts[k])
                .ok_or_else(|| err(i + 1, format!("bad coordinate {:?}", parts[k])))?;
            let scaled = value as f32 * scale;
            if !scaled.is_finite() {
                return Err(err(i + 1, format!("non-finite coordinate {:?}", parts[k])));
            }
            Ok(scaled)
        };
        data.atoms.push(parts[0].to_string());
        data.positions
            .push(Vec3::new(coord(3)?, coord(4)?, coord(5)?));
        i += 1;
    }
    Ok(i)
}

fn angular_momentum(symbol: &str) -> Option<u8> {
    match symbol.to_ascii_lowercase().as_str() {
        "s" => Some(0),
        "p" => Some(1),
        "d" => Some(2),
        "f" => Some(3),
        "g" => Some(4),
        // sp shells are legal Molden but need splitting into two shells; the
        // orbital viewer refuses rather than silently mis-ordering the basis.
        _ => None,
    }
}

fn parse_gto(
    lines: &[&str],
    mut i: usize,
    pure: PureFlags,
    data: &mut OrbitalData,
) -> Result<usize, MoldenError> {
    let mut center: Option<usize> = None;

    while i < lines.len() {
        if section_name(lines[i]).is_some() {
            break;
        }
        let parts: Vec<&str> = lines[i].split_whitespace().collect();
        if parts.is_empty() {
            i += 1;
            continue;
        }

        // Only the complete "<atom index> 0" form starts an atom block. An
        // integer primitive exponent must never be reinterpreted as a centre.
        if let Ok(index) = parts[0].parse::<usize>() {
            if parts.len() != 2 || parts[1] != "0" {
                return Err(err(
                    i + 1,
                    "expected a [GTO] atom header in the form '<atom index> 0'",
                ));
            }
            if index == 0 {
                return Err(err(i + 1, "[GTO] atom indices are 1-based"));
            }
            center = Some(index - 1);
            i += 1;
            continue;
        }

        // "<shell letter> <n primitives> <scale>"
        if parts.len() != 3 {
            return Err(err(
                i + 1,
                "shell header must be '<type> <primitive count> <scale>'",
            ));
        }
        let Some(l) = angular_momentum(parts[0]) else {
            return Err(err(
                i + 1,
                format!(
                    "unsupported shell type {:?}; the viewer handles s, p, d, f and g",
                    parts[0]
                ),
            ));
        };
        let Some(center) = center else {
            return Err(err(i + 1, "shell appears before any atom index in [GTO]"));
        };
        let n_prim: usize = parts[1].parse().map_err(|_| {
            err(i + 1, format!("bad shell primitive count {:?}", parts[1]))
        })?;
        if n_prim == 0 {
            return Err(err(i + 1, "a [GTO] shell must contain a primitive"));
        }
        let scale = parse_real(parts[2])
            .ok_or_else(|| err(i + 1, format!("bad shell scale {:?}", parts[2])))?;
        if scale == 0.0 {
            return Err(err(i + 1, "a [GTO] shell scale must be nonzero"));
        }

        let mut exponents = Vec::with_capacity(n_prim);
        let mut coefficients = Vec::with_capacity(n_prim);
        for k in 0..n_prim {
            let row = i + 1 + k;
            let line = lines
                .get(row)
                .ok_or_else(|| err(row + 1, "file ends inside a [GTO] contraction"))?;
            if section_name(line).is_some() {
                return Err(err(
                    row + 1,
                    format!("[GTO] contraction ended after {k} of {n_prim} primitives"),
                ));
            }
            let p: Vec<&str> = line.split_whitespace().collect();
            if p.len() != 2 {
                return Err(err(row + 1, "expected exactly an exponent and a coefficient"));
            }
            let exponent = parse_real(p[0])
                .ok_or_else(|| err(row + 1, format!("bad exponent {:?}", p[0])))?;
            if exponent <= 0.0 {
                return Err(err(row + 1, "Gaussian exponents must be positive"));
            }
            let coefficient = parse_real(p[1])
                .ok_or_else(|| err(row + 1, format!("bad coefficient {:?}", p[1])))?
                * scale;
            if !coefficient.is_finite() {
                return Err(err(row + 1, "scaled contraction coefficient is not finite"));
            }
            exponents.push(exponent);
            coefficients.push(coefficient);
        }

        let mut shell = Shell {
            center,
            l,
            spherical: pure.is_spherical(l),
            exponents,
            raw_coefficients: coefficients,
            coefficients: Vec::new(),
        };
        let norm_squared = shell.normalize();
        if !norm_squared.is_finite() || norm_squared <= 0.0 {
            return Err(err(
                i + 1,
                "a [GTO] contraction must have a positive, finite normalization norm",
            ));
        }
        if shell.coefficients.iter().any(|value| !value.is_finite()) {
            return Err(err(i + 1, "normalized shell coefficients are not finite"));
        }
        data.shells.push(shell);

        i += 1 + n_prim;
    }
    Ok(i)
}

struct MoRecord {
    line: usize,
    symmetry: String,
    energy: f64,
    occupation: f64,
    spin: Spin,
    coefficients: Vec<f64>,
    seen: Vec<bool>,
    seen_energy: bool,
    seen_spin: bool,
    seen_occupation: bool,
}

impl MoRecord {
    fn new(n_basis: usize, line: usize) -> Self {
        Self {
            line,
            symmetry: String::new(),
            energy: 0.0,
            occupation: 0.0,
            spin: Spin::Alpha,
            coefficients: vec![0.0; n_basis],
            seen: vec![false; n_basis],
            seen_energy: false,
            seen_spin: false,
            seen_occupation: false,
        }
    }

    fn flush(self, data: &mut OrbitalData) -> Result<(), MoldenError> {
        // Defaults are storage conveniences, not scientific data. Sym= is
        // optionally omitted by some producers; the other standard metadata
        // must be present explicitly before an orbital can be returned.
        if !self.seen_energy {
            return Err(err(self.line, "incomplete MO record: missing Ene= orbital energy"));
        }
        if !self.seen_spin {
            return Err(err(self.line, "incomplete MO record: missing Spin= metadata"));
        }
        if !self.seen_occupation {
            return Err(err(
                self.line,
                "incomplete MO record: missing Occup= occupation",
            ));
        }
        // Zero-initialized random-access storage must never stand in for an
        // omitted coefficient: presence is tracked independently of the number.
        if let Some(missing) = self.seen.iter().position(|present| !present) {
            return Err(err(
                self.line,
                format!(
                    "incomplete MO record: missing coefficient {} of {}",
                    missing + 1,
                    self.seen.len()
                ),
            ));
        }
        let orbital = MolecularOrbital {
            symmetry: self.symmetry,
            energy: self.energy,
            occupation: self.occupation,
            coefficients: self.coefficients,
        };
        match self.spin {
            Spin::Alpha => data.alpha.push(orbital),
            Spin::Beta => data.beta.push(orbital),
        }
        Ok(())
    }
}

fn flush_mo_record(
    record: &mut Option<MoRecord>,
    data: &mut OrbitalData,
) -> Result<(), MoldenError> {
    if let Some(record) = record.take() {
        record.flush(data)?;
    }
    Ok(())
}

fn parse_mo(lines: &[&str], mut i: usize, data: &mut OrbitalData) -> Result<usize, MoldenError> {
    let n_basis = data.layout.n_basis;
    let mut record: Option<MoRecord> = None;

    while i < lines.len() {
        if section_name(lines[i]).is_some() {
            break;
        }
        let line = lines[i].trim();
        if line.is_empty() {
            i += 1;
            continue;
        }

        let lower = line.to_ascii_lowercase();
        if let Some(rest) = keyword_value(&lower, line, "sym=") {
            flush_mo_record(&mut record, data)?;
            if rest.trim().is_empty() {
                return Err(err(i + 1, "an MO symmetry label cannot be empty"));
            }
            let mut new_record = MoRecord::new(n_basis, i + 1);
            new_record.symmetry = rest.trim().to_string();
            record = Some(new_record);
        } else if let Some(rest) = keyword_value(&lower, line, "ene=") {
            // Some producers omit Sym=, so a fresh Ene= after a complete
            // record opens the next orbital instead of overwriting its energy.
            if record.as_ref().is_some_and(|record| record.seen_energy) {
                flush_mo_record(&mut record, data)?;
            }
            let energy = parse_real(rest.trim()).ok_or_else(|| {
                err(i + 1, format!("bad orbital energy {:?}", rest.trim()))
            })?;
            let current = record.get_or_insert_with(|| MoRecord::new(n_basis, i + 1));
            current.energy = energy;
            current.seen_energy = true;
        } else if let Some(rest) = keyword_value(&lower, line, "spin=") {
            let spin = match rest.trim().to_ascii_lowercase().as_str() {
                "alpha" => Spin::Alpha,
                "beta" => Spin::Beta,
                _ => {
                    return Err(err(
                        i + 1,
                        format!("bad MO spin {:?}; expected Alpha or Beta", rest.trim()),
                    ))
                }
            };
            let current = record.get_or_insert_with(|| MoRecord::new(n_basis, i + 1));
            if current.seen_spin {
                return Err(err(i + 1, "duplicate Spin= metadata in one MO record"));
            }
            current.spin = spin;
            current.seen_spin = true;
        } else if let Some(rest) = keyword_value(&lower, line, "occup=") {
            let occupation = parse_real(rest.trim()).ok_or_else(|| {
                err(i + 1, format!("bad occupation {:?}", rest.trim()))
            })?;
            let current = record.get_or_insert_with(|| MoRecord::new(n_basis, i + 1));
            if current.seen_occupation {
                return Err(err(
                    i + 1,
                    "duplicate Occup= metadata in one MO record",
                ));
            }
            current.occupation = occupation;
            current.seen_occupation = true;
        } else {
            // "<basis index> <coefficient>"
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() != 2 {
                return Err(err(
                    i + 1,
                    format!("malformed MO coefficient row: {line:?}"),
                ));
            }
            let index = parts[0].parse::<usize>().map_err(|_| {
                err(i + 1, format!("bad MO coefficient index {:?}", parts[0]))
            })?;
            let value = parse_real(parts[1]).ok_or_else(|| {
                err(i + 1, format!("bad MO coefficient {:?}", parts[1]))
            })?;
            if index == 0 || index > n_basis {
                return Err(err(
                    i + 1,
                    format!(
                        "MO coefficient index {index} is outside the basis \
                         (1..={n_basis}); the [GTO] section and the [MO] section disagree"
                    ),
                ));
            }
            let current = record.get_or_insert_with(|| MoRecord::new(n_basis, i + 1));
            if current.seen[index - 1] {
                return Err(err(
                    i + 1,
                    format!("duplicate MO coefficient index {index} in one record"),
                ));
            }
            current.coefficients[index - 1] = value;
            current.seen[index - 1] = true;
        }
        i += 1;
    }

    flush_mo_record(&mut record, data)?;
    Ok(i)
}

/// Match `keyword` at the start of the lowercased line and return the original
/// (non-lowercased) remainder.
fn keyword_value<'a>(lower: &str, original: &'a str, keyword: &str) -> Option<&'a str> {
    lower
        .starts_with(keyword)
        .then(|| &original[keyword.len()..])
}

fn validate(data: &OrbitalData) -> Result<(), MoldenError> {
    if data.atoms.is_empty() {
        return Err(err(0, "no [Atoms] section found"));
    }
    if data.positions.len() != data.atoms.len() {
        return Err(err(0, "[Atoms] symbols and coordinates have different lengths"));
    }
    if data.positions.iter().any(|position| !position.is_finite()) {
        return Err(err(0, "[Atoms] contains a non-finite coordinate"));
    }
    for (shell_index, shell) in data.shells.iter().enumerate() {
        if shell.center >= data.atoms.len() {
            return Err(err(
                0,
                format!(
                    "a [GTO] shell references atom {} but only {} atoms were read",
                    shell.center + 1,
                    data.atoms.len()
                ),
            ));
        }
        if shell.exponents.is_empty()
            || shell.raw_coefficients.len() != shell.exponents.len()
            || shell.coefficients.len() != shell.exponents.len()
        {
            return Err(err(
                0,
                format!("[GTO] shell {} has inconsistent primitive arrays", shell_index + 1),
            ));
        }
        if shell
            .exponents
            .iter()
            .any(|value| !value.is_finite() || *value <= 0.0)
        {
            return Err(err(
                0,
                format!("[GTO] shell {} has an invalid exponent", shell_index + 1),
            ));
        }
        if shell
            .raw_coefficients
            .iter()
            .chain(&shell.coefficients)
            .any(|value| !value.is_finite())
        {
            return Err(err(
                0,
                format!("[GTO] shell {} has a non-finite coefficient", shell_index + 1),
            ));
        }
        if shell.coefficients.iter().all(|value| *value == 0.0) {
            return Err(err(
                0,
                format!("[GTO] shell {} has zero normalized coefficients", shell_index + 1),
            ));
        }
    }
    if data.alpha.is_empty() && data.beta.is_empty() {
        return Err(err(0, "[MO] section contained no orbitals"));
    }
    // The structural check that catches a 5D-versus-6D misread: every orbital
    // must carry exactly one finite coefficient per basis function.
    for (set, label) in [(&data.alpha, "alpha"), (&data.beta, "beta")] {
        for (k, orbital) in set.iter().enumerate() {
            if orbital.coefficients.len() != data.layout.n_basis {
                return Err(err(
                    0,
                    format!(
                        "{label} orbital {} has {} coefficients but the basis has {} \
                         functions",
                        k + 1,
                        orbital.coefficients.len(),
                        data.layout.n_basis
                    ),
                ));
            }
            if !orbital.energy.is_finite() || !orbital.occupation.is_finite() {
                return Err(err(
                    0,
                    format!("{label} orbital {} has non-finite metadata", k + 1),
                ));
            }
            if orbital.coefficients.iter().any(|value| !value.is_finite()) {
                return Err(err(
                    0,
                    format!("{label} orbital {} has a non-finite coefficient", k + 1),
                ));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Minimal closed-shell fixture: H2 with one s function per atom.
    const H2_CLOSED: &str = "\
[Molden Format]
[Atoms] AU
H     1    1    0.000000    0.000000   -0.700000
H     2    1    0.000000    0.000000    0.700000
[GTO]
  1 0
s   1 1.0
      1.2000000000    1.0000000000

  2 0
s   1 1.0
      1.2000000000    1.0000000000

[MO]
 Sym= 1a
 Ene= -0.5950000000
 Spin= Alpha
 Occup= 2.000000
   1    0.5483000000
   2    0.5483000000
 Sym= 2a
 Ene=  0.1890000000
 Spin= Alpha
 Occup= 0.000000
   1    1.2124000000
   2   -1.2124000000
";

    /// Same geometry, but written as an unrestricted calculation.
    const H2_OPEN: &str = "\
[Molden Format]
[Atoms] Angs
H     1    1    0.000000    0.000000   -0.370000
H     2    1    0.000000    0.000000    0.370000
[GTO]
  1 0
s   1 1.0
      1.2000000000    1.0000000000

  2 0
s   1 1.0
      1.2000000000    1.0000000000

[MO]
 Sym= 1a
 Ene= -0.5950000000
 Spin= Alpha
 Occup= 1.000000
   1    0.5483000000
   2    0.5483000000
 Sym= 2a
 Ene=  0.1890000000
 Spin= Alpha
 Occup= 0.000000
   1    1.2124000000
   2   -1.2124000000
 Sym= 1a
 Ene= -0.5100000000
 Spin= Beta
 Occup= 1.000000
   1    0.5300000000
   2    0.5300000000
 Sym= 2a
 Ene=  0.2200000000
 Spin= Beta
 Occup= 0.000000
   1    1.1900000000
   2   -1.1900000000
";

    #[test]
    fn closed_shell_file_has_one_orbital_set() {
        let data = parse_molden(H2_CLOSED).expect("fixture should parse");
        assert_eq!(data.atoms, vec!["H", "H"]);
        assert_eq!(data.layout.n_basis, 2);
        assert_eq!(data.alpha.len(), 2);
        assert!(data.beta.is_empty());
        assert!(!data.is_open_shell());
        assert_eq!(data.alpha[0].occupation, 2.0);
    }

    #[test]
    fn open_shell_file_has_separate_alpha_and_beta_sets() {
        let data = parse_molden(H2_OPEN).expect("fixture should parse");
        assert!(data.is_open_shell());
        assert_eq!(data.alpha.len(), 2);
        assert_eq!(data.beta.len(), 2);
        // The two sets carry independent energies.
        assert!((data.alpha[0].energy - -0.595).abs() < 1e-9);
        assert!((data.beta[0].energy - -0.510).abs() < 1e-9);
        assert_eq!(data.alpha[0].occupation, 1.0);
        assert_eq!(data.beta[0].occupation, 1.0);
    }

    #[test]
    fn homo_is_found_per_spin_set() {
        let data = parse_molden(H2_OPEN).expect("fixture should parse");
        assert_eq!(data.homo_index(Spin::Alpha), Some(0));
        assert_eq!(data.homo_index(Spin::Beta), Some(0));
    }

    #[test]
    fn bohr_coordinates_are_converted_but_angstrom_are_not() {
        let au = parse_molden(H2_CLOSED).unwrap();
        let angs = parse_molden(H2_OPEN).unwrap();
        // 0.7 Bohr = 0.3704 Angstrom, matching the Angstrom fixture.
        assert!((au.positions[1].z - 0.370_4).abs() < 1e-3);
        assert!((angs.positions[1].z - 0.370).abs() < 1e-6);
    }

    #[test]
    fn a_coefficient_index_beyond_the_basis_is_an_error() {
        let bad = H2_CLOSED.replace("   2    0.5483000000", "   9    0.5483000000");
        let error = parse_molden(&bad).expect_err("index 9 exceeds a 2-function basis");
        assert!(
            error.message.contains("outside the basis"),
            "unhelpful message: {}",
            error
        );
    }

    #[test]
    fn a_missing_mo_section_is_an_error() {
        let truncated = H2_CLOSED.split("[MO]").next().unwrap().to_string();
        let error = parse_molden(&truncated).expect_err("no [MO] block");
        assert!(error.message.contains("[MO]"), "unhelpful: {error}");
    }

    #[test]
    fn pure_function_flags_are_picked_up() {
        let spherical = H2_CLOSED.replace("[GTO]", "[5D]\n[7F]\n[9G]\n[GTO]");
        let data = parse_molden(&spherical).expect("should parse");
        // s shells are unaffected, but the flags must have been seen.
        assert_eq!(data.layout.n_basis, 2);
    }

    #[test]
    fn fortran_d_exponents_are_accepted() {
        let fortran = H2_CLOSED.replace("1.2000000000    1.0000000000", "1.2D+00    1.0D+00");
        let data = parse_molden(&fortran).expect("D exponents are valid Fortran reals");
        assert_eq!(data.shells.len(), 2);
    }

    #[test]
    fn the_gto_scale_is_applied_before_normalization_and_convention_checks() {
        let scaled = H2_CLOSED.replacen("s   1 1.0", "s   1 2.0", 1);
        let data = parse_molden(&scaled).expect("a nonzero shell scale is valid");
        assert_eq!(data.shells[0].raw_coefficients, vec![2.0]);
        assert_eq!(data.shells[1].raw_coefficients, vec![1.0]);
        assert!(data.shells[0].coefficients[0].is_finite());
    }

    #[test]
    fn malformed_or_singular_gto_sections_are_rejected() {
        let cases = [
            ("missing scale", H2_CLOSED.replacen("s   1 1.0", "s   1", 1)),
            ("zero scale", H2_CLOSED.replacen("s   1 1.0", "s   1 0.0", 1)),
            ("bad atom header", H2_CLOSED.replacen("  1 0\ns", "  1 1\ns", 1)),
            (
                "negative exponent",
                H2_CLOSED.replacen("1.2000000000    1.0000000000", "-1.2 1.0", 1),
            ),
            (
                "zero normalization norm",
                H2_CLOSED.replacen("1.2000000000    1.0000000000", "1.2 0.0", 1),
            ),
        ];
        for (label, text) in cases {
            assert!(parse_molden(&text).is_err(), "accepted {label}");
        }
    }

    #[test]
    fn non_finite_molden_numbers_are_rejected() {
        let cases = [
            (
                "coordinate",
                H2_CLOSED.replacen("0.000000    0.000000   -0.700000", "NaN 0  -0.700000", 1),
            ),
            (
                "exponent",
                H2_CLOSED.replacen("1.2000000000    1.0000000000", "inf 1.0", 1),
            ),
            (
                "orbital energy",
                H2_CLOSED.replacen("Ene= -0.5950000000", "Ene= NaN", 1),
            ),
            (
                "MO coefficient",
                H2_CLOSED.replacen("   1    0.5483000000", "   1    NaN", 1),
            ),
        ];
        for (label, text) in cases {
            assert!(parse_molden(&text).is_err(), "accepted non-finite {label}");
        }
    }

    #[test]
    fn a_missing_mo_coefficient_is_not_silently_filled_with_zero() {
        let bad = H2_CLOSED.replacen("   2    0.5483000000\n", "", 1);
        let error = parse_molden(&bad).expect_err("an incomplete orbital must fail");
        assert!(error.message.contains("missing coefficient 2"), "{error}");
    }

    #[test]
    fn missing_standard_mo_metadata_is_rejected() {
        let cases = [
            (" Ene= -0.5950000000\n", "missing Ene="),
            (" Spin= Alpha\n", "missing Spin="),
            (" Occup= 2.000000\n", "missing Occup="),
        ];
        for (row, expected) in cases {
            let bad = H2_CLOSED.replacen(row, "", 1);
            assert_ne!(bad, H2_CLOSED, "test row was not removed: {row:?}");
            let error = parse_molden(&bad).expect_err("incomplete metadata must fail");
            assert!(error.message.contains(expected), "{error}");
        }
    }

    #[test]
    fn duplicate_and_malformed_mo_coefficients_are_rejected() {
        let duplicate = H2_CLOSED.replacen(
            "   2    0.5483000000",
            "   1    0.5483000000",
            1,
        );
        let error = parse_molden(&duplicate).expect_err("a duplicate index must fail");
        assert!(error.message.contains("duplicate MO coefficient"), "{error}");

        let malformed = H2_CLOSED.replacen(
            "   2    0.5483000000",
            "   2    not-a-number",
            1,
        );
        let error = parse_molden(&malformed).expect_err("a malformed value must fail");
        assert!(error.message.contains("bad MO coefficient"), "{error}");
    }

    #[test]
    fn an_explicit_zero_coefficient_is_complete_data() {
        let zero = H2_CLOSED.replacen("   1    0.5483000000", "   1    0.0", 1);
        let data = parse_molden(&zero).expect("zero is a finite, present coefficient");
        assert_eq!(data.alpha[0].coefficients[0], 0.0);
        assert_eq!(data.alpha[0].coefficients[1], 0.5483);
    }

    #[test]
    fn consecutive_energy_records_do_not_require_symmetry_labels() {
        let without_symmetry = H2_CLOSED
            .lines()
            .filter(|line| !line.trim_start().starts_with("Sym="))
            .collect::<Vec<_>>()
            .join("\n");
        let data = parse_molden(&without_symmetry).expect("Ene= can open each record");
        assert_eq!(data.alpha.len(), 2);
        assert_eq!(data.alpha[0].energy, -0.595);
        assert_eq!(data.alpha[1].energy, 0.189);
    }

    #[test]
    fn duplicate_spin_and_occupation_metadata_are_rejected() {
        let spin = H2_CLOSED.replacen(
            " Spin= Alpha\n",
            " Spin= Alpha\n Spin= Beta\n",
            1,
        );
        let error = parse_molden(&spin).expect_err("duplicate Spin= must fail");
        assert!(error.message.contains("duplicate Spin="), "{error}");

        let occupation = H2_CLOSED.replacen(
            " Occup= 2.000000\n",
            " Occup= 2.000000\n Occup= 1.000000\n",
            1,
        );
        let error = parse_molden(&occupation).expect_err("duplicate Occup= must fail");
        assert!(error.message.contains("duplicate Occup="), "{error}");
    }
}

#[cfg(test)]
mod behemoth_fixture_tests {
    use super::*;

    /// Behemoth's own `--wf2molden` output has to parse with the same reader
    /// that reads Molden's, since the spectrum tool loads it automatically.
    #[test]
    fn behemoths_canonical_orbitals_parse() {
        let text = include_str!("../../tests/fixtures/behemoth_ch2o_canonicalMO.molden");
        let data = parse_molden(text).expect("Behemoth's Molden output should parse");
        assert_eq!(data.positions.len(), 4, "formaldehyde has four atoms");
        assert!(!data.is_open_shell(), "a singlet RKS reference");
        let alpha = data.orbitals(crate::orbitals::Spin::Alpha);
        assert!(!alpha.is_empty(), "there are orbitals to draw");
        // The excitations name MO 8 as the HOMO, so the reader must agree.
        let homo = data.homo_index(crate::orbitals::Spin::Alpha).expect("a HOMO");
        assert_eq!(homo + 1, 8, "HOMO is MO 8, as the assignment section says");
    }
}
