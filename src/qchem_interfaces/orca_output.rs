//! Read an ORCA text output independently of the executable and sidecar files.
//! Keep termination, optimisation convergence and the availability of each
//! result separate. An interrupted job can still have useful coordinates.
use bevy::prelude::Vec3;
use std::collections::BTreeMap;

mod checks;
pub(crate) use checks::{Optimization, SpinContamination};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum Termination {
    Normal,
    Error,
    #[default]
    Incomplete,
}

#[derive(Clone, Debug)]
pub(crate) struct Geometry {
    pub atoms: Vec<String>,
    pub positions: Vec<Vec3>,
}

impl Geometry {
    pub fn matches(&self, atoms: &[String], positions: &[Vec3]) -> bool {
        self.atoms == atoms
            && self.positions.len() == positions.len()
            && self.positions.iter().zip(positions).all(|(a, b)| a.distance(*b) < 1e-4)
    }
}

#[derive(Debug)]
pub(crate) struct Diagnostic {
    pub line: usize,
    pub error: bool,
    pub message: String,
    pub count: usize,
}

#[derive(Debug)]
pub(crate) struct Frequency {
    pub number: usize,
    pub cm1: f64,
    pub intensity: Option<f64>,
    pub vector: Option<Vec<f64>>,
}

#[derive(Default, Debug)]
pub(crate) struct Frequencies {
    pub rows: Vec<Frequency>,
    pub scale: Option<f64>,
    pub geometry: Option<Geometry>,
    pub multiplicity: Option<i32>,
    pub line: usize,
}

impl Frequencies {
    /// ORCA normally prints every Cartesian mode. Reduced listings can
    /// start at the first vibration (5 for a linear molecule, 6 otherwise).
    /// An interrupted table is still useful to read, but its sum of
    /// vibrational contributions would give a misleading thermochemistry.
    pub fn incomplete(&self) -> bool {
        let Some(g) = &self.geometry else { return false };
        let axes = g.atoms.len() * 3;
        let Some(first) = self.rows.first() else { return true };
        !matches!(first.number, 0 | 5 | 6)
            || first.number.checked_add(self.rows.len()) != Some(axes)
            || self.rows.iter().enumerate().any(|(i, r)| r.number != first.number + i)
    }
}

#[derive(Default, Debug)]
pub(crate) struct Output {
    pub version: Option<String>,
    pub termination: Termination,
    pub converged: Option<bool>,
    pub optimization: Option<Optimization>,
    pub spin: Option<SpinContamination>,
    pub energy: Option<f64>,
    pub charge: Option<i32>,
    pub multiplicity: Option<i32>,
    pub geometry: Option<Geometry>,
    pub geometry_line: Option<usize>,
    pub frequencies: Option<Frequencies>,
    pub diagnostics: Vec<Diagnostic>,
    pub first_line: usize,
}

impl Output {
    fn diagnostic(&mut self, line: usize, error: bool, message: impl Into<String>) {
        let message = message.into();
        if let Some(previous) = self.diagnostics.iter_mut().find(|d| d.message == message && d.error == error) {
            previous.count += 1;
        } else {
            self.diagnostics.push(Diagnostic { line, error, message, count: 1 });
        }
    }

    pub fn matching_frequencies(&self) -> bool {
        let Some(modes) = self.frequencies.as_ref().and_then(|f| f.geometry.as_ref()) else {
            return false;
        };
        self.geometry.as_ref().is_some_and(|g| g.matches(&modes.atoms, &modes.positions))
    }
}

fn banner(line: &str) -> bool {
    line.starts_with('*') && line.split_ascii_whitespace()
        .filter(|s| !s.starts_with('*')).eq(["O", "R", "C", "A"])
}

fn coordinates(line: &str) -> bool {
    line.eq_ignore_ascii_case("CARTESIAN COORDINATES (ANGSTROEM)")
        || line.eq_ignore_ascii_case("CARTESIAN COORDINATES (ANGSTROM)")
}

pub(crate) fn is_orca_output(text: &str) -> bool {
    text.lines().any(|line| {
        let line = line.trim();
        banner(line)
            || line.contains("ORCA TERMINATED NORMALLY")
            || line.contains("ORCA TERMINATED ABNORMALLY")
            || line.contains("ORCA finished by error termination")
            || line.eq_ignore_ascii_case("CARTESIAN COORDINATES (ANGSTROEM)")
            || line.starts_with("[file orca_")
            || line.starts_with("FINAL SINGLE POINT ENERGY")
    })
}

fn number(value: &str) -> Option<f64> {
    let n: f64 = if value.contains(['d', 'D']) {
        value.replace(['d', 'D'], "E").parse().ok()?
    } else {
        value.parse().ok()?
    };
    n.is_finite().then_some(n)
}

fn separator(line: &str) -> bool {
    line.chars().all(|c| matches!(c, '-' | '*' | '=' | '!' | '#' | ' '))
}

fn geometry(lines: &[&str], expected: Option<usize>) -> Option<Geometry> {
    let mut atoms = Vec::new();
    let mut positions = Vec::new();
    for line in lines.iter().map(|l| l.trim()).skip_while(|l| separator(l)) {
        if line.is_empty() || separator(line) || line.starts_with("FINAL SINGLE POINT ENERGY")
            || line.starts_with("CARTESIAN COORDINATES (A.U.)")
            || line.starts_with("VIBRATIONAL FREQUENCIES") || line.contains("ORCA TERMINATED")
            || line.starts_with("[file orca_")
        {
            break;
        }
        let mut fields = line.split_whitespace();
        let first = fields.next()?;
        // Some postprocessors add a leading atom index. Keep the chemical
        // symbol and allow ORCA fragment labels such as Fe(1).
        let label = if first.parse::<usize>().is_ok() { fields.next()? } else { first };
        let label = label.split('(').next()?.trim_end_matches(|c: char| c.is_ascii_digit());
        let symbol = crate::molecule::ELEMENT_SYMBOLS.iter()
            .find(|sym| sym.eq_ignore_ascii_case(label))?;
        let mut coordinate = || number(fields.next()?).map(|v| v as f32);
        let point = Vec3::new(coordinate()?, coordinate()?, coordinate()?);
        if !point.is_finite() {
            return None;
        }
        atoms.push((*symbol).to_owned());
        positions.push(point);
    }
    if atoms.is_empty() || expected.is_some_and(|n| n != atoms.len()) {
        return None;
    }
    Some(Geometry { atoms, positions })
}

/// ORCA can report a fatal input error only as a source location followed
/// by its message. In particular, a spin mismatch has no termination banner.
fn message_body(line: &str) -> &str {
    let text = line.trim().trim_matches(['*', '!']).trim();
    if let Some((_, message)) = text.strip_prefix("[file ").and_then(|s| s.split_once("]:")) {
        return message.trim();
    }
    text
}

fn diagnostic_text(lines: &[&str], i: usize) -> String {
    let mut message = message_body(lines[i]).to_owned();
    for raw in lines.iter().skip(i + 1).take(6) {
        let line = raw.trim();
        if separator(line) || line.starts_with(['*', '|', '['])
            || line.starts_with(|c: char| c.is_ascii_digit())
            || line.to_ascii_uppercase().starts_with("WARNING")
            || line.to_ascii_uppercase().starts_with("ERROR")
            || (!raw.starts_with(char::is_whitespace) && !line.starts_with("===>"))
        {
            break;
        }
        message.push(' ');
        message.push_str(line);
    }
    message
}

/// Only the final independent run in a concatenated file owns its status.
/// Multiple steps within one ORCA job can share the last frequency analysis.
pub(crate) fn parse(text: &str) -> Result<Output, String> {
    if !is_orca_output(text) {
        return Err("No ORCA output was recognised in this file.".into());
    }
    let lines: Vec<_> = text.lines().collect();
    let start = lines.iter().rposition(|line| banner(line.trim())).unwrap_or(0);
    let mut output = Output { first_line: start + 1, ..Default::default() };
    let mut expected = None;
    let mut last_geometry_valid = true;
    let mut dft = false;
    let mut new_step = true;
    let mut frequency_start = None;
    let mut mode_start = None;
    let mut ir_start = None;
    let mut i = start;
    while i < lines.len() {
        let raw = lines[i].trim();
        i += 1;
        if raw.is_empty() || separator(raw) {
            continue;
        }
        if raw.starts_with('|') {
            // The input echo is only a fallback for early failures. In
            // particular a title containing "ERROR" is not a diagnostic.
            if let Some((_, entry)) = raw.split_once('>') {
                if let Some(kind) = Optimization::input(entry) {
                    if new_step || kind == Optimization::TransitionState {
                        output.optimization = Some(kind);
                        output.converged = None;
                        new_step = false;
                    }
                }
                let mut fields = entry.trim().trim_start_matches('*').split_whitespace();
                if fields.next().is_some_and(|s| s.eq_ignore_ascii_case("xyz") || s.eq_ignore_ascii_case("xyzfile")) {
                    output.charge = fields.next().and_then(|s| s.parse().ok());
                    output.multiplicity = fields.next().and_then(|s| s.parse().ok()).filter(|&m| m > 0);
                }
            }
            continue;
        }
        if coordinates(raw) {
            let count = expected.or_else(|| output.geometry.as_ref().map(|g| g.atoms.len()));
            if let Some(geometry) = geometry(&lines[i..], count) {
                // A reprinted coordinate table is harmless. A different
                // geometry must earn its own spin value, even on a failed job.
                if output.geometry.as_ref().is_none_or(|old| {
                    old.atoms != geometry.atoms || old.positions != geometry.positions
                }) {
                    output.spin = None;
                }
                output.geometry_line = Some(i);
                i += geometry.atoms.len();
                output.geometry = Some(geometry);
                last_geometry_valid = true;
            } else {
                last_geometry_valid = false;
                output.diagnostic(i, false, "Skipped an incomplete or unsupported coordinate block.");
            }
            continue;
        }
        if raw.eq_ignore_ascii_case("VIBRATIONAL FREQUENCIES") {
            if let Some((rows, scale)) = read_frequencies(&lines[i..]) {
                let geometry = if last_geometry_valid { output.geometry.clone() } else { None };
                let frequencies = Frequencies {
                    rows, scale, geometry, multiplicity: output.multiplicity, line: i,
                };
                if frequencies.incomplete() {
                    output.diagnostic(i, false, "Incomplete frequency table. The printed rows are available for inspection only.");
                }
                output.frequencies = Some(frequencies);
                frequency_start = Some(i);
                mode_start = None;
                ir_start = None;
            } else {
                output.diagnostic(i, false, "Skipped an empty frequency section.");
                frequency_start = None;
            }
            continue;
        }
        if frequency_start.is_some() && raw.eq_ignore_ascii_case("NORMAL MODES") {
            mode_start = Some(i);
            continue;
        }
        if frequency_start.is_some() && raw.eq_ignore_ascii_case("IR SPECTRUM") {
            ir_start = Some(i);
            continue;
        }
        // Keep the large, numeric blocks out of diagnostic matching.
        if raw.as_bytes()[0].is_ascii_digit() {
            continue;
        }
        let upper = message_body(raw).to_ascii_uppercase();
        let line = upper.as_str();
        let last = || raw.split_whitespace().next_back()?.parse::<i32>().ok();
        if line.starts_with("COMPOUND JOB ") || line.starts_with("JOB NUMBER ") {
            new_step = true;
            output.spin = None;
            dft = false;
        } else if line == "SCF SETTINGS" {
            dft = false;
            if last_geometry_valid {
                output.spin = None;
            }
        } else if line.starts_with("DENSITY FUNCTIONAL ") && line.contains("DFT(") {
            dft = true;
        } else if matches!(line, "UHF SPIN CONTAMINATION" | "UKS SPIN CONTAMINATION") {
            if last_geometry_valid {
                output.spin = None;
            }
        } else if ["EXPECTATION VALUE OF <S**2>", "EXPECTATION VALUE OF <S^2>", "EXPECTATION VALUE OF <S²>"]
            .iter().any(|prefix| line.starts_with(prefix))
        {
            if last_geometry_valid && output.geometry.is_some() {
                output.spin = SpinContamination::read(&lines, i, output.multiplicity, dft);
            }
        } else if line.starts_with("FOLLOWING TS MODE NUMBER") || line.starts_with("TS MODE IS MODE NUMBER")
            || line.starts_with("TRANSITION STATE OPTIMIZATION")
        {
            output.optimization = Some(Optimization::TransitionState);
            new_step = false;
        } else if line == "GEOMETRY OPTIMIZATION RUN" || line.starts_with("GEOMETRY OPTIMIZATION CYCLE") {
            if new_step {
                output.optimization = Some(Optimization::Minimum);
                new_step = false;
            }
            if line.starts_with("GEOMETRY OPTIMIZATION CYCLE") {
                output.converged = Some(false);
            }
        } else if line.starts_with("PROGRAM VERSION ") {
            output.version = raw.split_whitespace().nth(2).map(str::to_owned);
        } else if line.starts_with("NUMBER OF ATOMS ") {
            expected = last().filter(|&n| n > 0).map(|n| n as usize);
        } else if line.starts_with("TOTAL CHARGE ") {
            output.charge = last().or(output.charge);
        } else if line.starts_with("MULTIPLICITY ") {
            output.multiplicity = last().filter(|&m| m > 0).or(output.multiplicity);
        } else if let Some(rest) = line.strip_prefix("FINAL SINGLE POINT ENERGY") {
            if let Some(e) = rest.split_whitespace().next().and_then(number) {
                output.energy = Some(e);
            }
            if rest.contains("NOT FULLY CONVERGED") {
                output.diagnostic(i, false, raw);
            }
        } else if line.contains("ORCA TERMINATED NORMALLY") {
            output.termination = Termination::Normal;
        } else if line.contains("THE OPTIMIZATION HAS CONVERGED") {
            output.optimization.get_or_insert(Optimization::Minimum);
            output.converged = Some(true);
        } else if line.contains("OPTIMIZATION DID NOT CONVERGE") || line.contains("OPTIMIZATION HAS NOT CONVERGED") {
            output.optimization.get_or_insert(Optimization::Minimum);
            output.converged = Some(false);
            if output.diagnostics.last().is_none_or(|d| !d.message.contains(raw)) {
                output.diagnostic(i, false, diagnostic_text(&lines, i - 1));
            }
        } else if raw.starts_with("[file orca_") && line.is_empty() {
            // ORCA's input scanner can put the whole error on the next lines.
            let detail = diagnostic_text(&lines, i - 1);
            if detail.trim_start().to_ascii_uppercase().starts_with("UNKNOWN IDENTIFIER") {
                output.termination = Termination::Error;
                output.diagnostic(i, true, detail.trim().to_owned());
            }
        } else if line.contains("ORCA FINISHED BY ERROR TERMINATION")
            || line.contains("ORCA TERMINATED ABNORMALLY")
            || line.starts_with("INPUT ERROR")
            || line == "ERROR"
            || line.starts_with("ERROR:")
            || line.starts_with("ERROR ")
            || line.starts_with("FATAL ERROR")
            || line.contains("ABORTING THE RUN")
        {
            output.termination = Termination::Error;
            output.diagnostic(i, true, diagnostic_text(&lines, i - 1));
        } else if line == "WARNING" || line.starts_with("WARNING:") || line.starts_with("WARNING ")
            || line.starts_with("SCF NOT CONVERGED") || line.starts_with("SCF DID NOT CONVERGE")
        {
            output.diagnostic(i, false, diagnostic_text(&lines, i - 1));
        }
    }

    if let Some(freq) = &mut output.frequencies {
        let lookup: BTreeMap<_, _> = freq.rows.iter().enumerate().map(|(i, r)| (r.number, i)).collect();
        if let Some(start) = ir_start {
            read_ir(&lines[start..], &lookup, &mut freq.rows);
        }
        if let (Some(start), Some(geometry)) = (mode_start, &freq.geometry) {
            let axes = geometry.atoms.len() * 3;
            if !freq.incomplete() && fits_dense_modes(axes, freq.rows.len()) {
                read_modes(&lines[start..], &lookup, &mut freq.rows, axes);
            }
        }
        let line = freq.line;
        if !output.matching_frequencies() {
            output.diagnostic(line, false,
                "The frequency geometry is missing or differs from the final structure. Displacements were not applied.");
        }
    }
    output.finish_checks();
    Ok(output)
}

/// The frequency panel holds the raw matrix, a working copy and the sorted
/// result. Keep the table readable even for jobs too large for dense import.
pub(super) fn fits_dense_modes(axes: usize, columns: usize) -> bool {
    axes.checked_mul(columns).is_some_and(|n| n <= 16 * 1024 * 1024)
}

fn read_frequencies(lines: &[&str]) -> Option<(Vec<Frequency>, Option<f64>)> {
    let mut scale = None;
    let mut rows = Vec::new();
    for raw in lines {
        let line = raw.trim();
        if rows.is_empty() && separator(line) {
            continue;
        }
        if line.to_ascii_lowercase().starts_with("scaling factor for frequencies") {
            scale = line.split_once('=').and_then(|(_, rhs)| number(rhs.split_whitespace().next()?));
            continue;
        }
        let Some((index, rest)) = line.split_once(':') else { break };
        let Ok(index) = index.trim().parse::<usize>() else { break };
        let Some(value) = rest.split_whitespace().next().and_then(number) else { break };
        if !rest.contains("cm") || rows.last().is_some_and(|r: &Frequency| r.number >= index) {
            break;
        }
        let imaginary = rest.to_ascii_lowercase().contains("imaginary mode");
        rows.push(Frequency {
            number: index,
            cm1: if imaginary { -value.abs() } else { value },
            intensity: None,
            vector: None,
        });
    }
    (!rows.is_empty()).then_some((rows, scale))
}

fn read_ir(lines: &[&str], lookup: &BTreeMap<usize, usize>, rows: &mut [Frequency]) {
    // Older outputs omit the "eps" column. Read the Int column by name,
    // never the oscillator strength or the squared transition moment.
    let mut column = None;
    let mut started = false;
    for raw in lines {
        let line = raw.trim();
        if line.to_ascii_lowercase().starts_with("mode") {
            column = line.split_whitespace().position(|word| word.eq_ignore_ascii_case("int"));
            continue;
        }
        if let Some((index, rest)) = line.split_once(':') {
            if let Some(&row) = index.trim().parse().ok().and_then(|i: usize| lookup.get(&i)) {
                if let Some(c) = column.and_then(|c| c.checked_sub(1)) {
                    rows[row].intensity = rest.split_whitespace().nth(c).and_then(number);
                }
                started = true;
                continue;
            }
        }
        if started || (!separator(line) && !line.starts_with("cm")) {
            break;
        }
    }
}

fn read_modes(
    lines: &[&str],
    lookup: &BTreeMap<usize, usize>,
    rows: &mut [Frequency],
    axes: usize,
) {
    // Each group starts with mode numbers, then 3N numbered Cartesian rows.
    // Index columns using those numbers, including a short final group.
    // Never animate a vector truncated in the middle of a group.
    let mut lines = lines.iter().map(|line| line.trim()).filter(|line| !line.is_empty());
    let mut started = false;
    let mut preamble = 0;
    while let Some(header) = lines.next() {
        let Ok(indices) = header.split_whitespace().map(str::parse::<usize>).collect::<Result<Vec<_>, _>>() else {
            preamble += 1;
            if started || preamble > 12 { break; }
            continue;
        };
        if indices.is_empty() || indices.len() > 32 || !indices.windows(2).all(|p| p[0] < p[1]) {
            break;
        }
        started = true;
        let mut group = vec![Vec::with_capacity(axes); indices.len()];
        for axis in 0..axes {
            let Some(line) = lines.next() else { return };
            let mut fields = line.split_whitespace();
            if fields.next().and_then(|s| s.parse().ok()) != Some(axis) {
                return;
            }
            for column in &mut group {
                let Some(value) = fields.next().and_then(number) else { return };
                column.push(value);
            }
            if fields.next().is_some() { return; }
        }
        for (index, vector) in indices.into_iter().zip(group) {
            if let Some(&i) = lookup.get(&index) {
                if rows[i].cm1 != 0.0 && vector.iter().any(|&v| v != 0.0) {
                    rows[i].vector = Some(vector);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const START: &str = "* O   R   C   A *\nProgram Version 6.1.1\n";
    const GEOM: &str = "\
Number of atoms .... 2
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
 Fe 0.0000 0 0
 CL 1.231D+00 0 0

";
    const FREQ: &str = "\
VIBRATIONAL FREQUENCIES
-----------------------
Scaling factor for frequencies = 0.95 (already applied!)

  0: 0.00 cm**-1
  1: 0.00 cm**-1
  2: 0.00 cm**-1
  3: 0.00 cm**-1
  4: 0.00 cm**-1
  5: 525.15 cm**-1
";
    const MODES: &str = "\
NORMAL MODES
------------
Cartesian displacements

          4         5
    0  0.000  -0.200
    1  0.000   0.000
    2  0.000   0.000
    3  0.000   0.980
    4  0.000   0.000
    5  0.000   0.000

IR SPECTRUM
-----------
 Mode freq Int T**2 TX TY TZ
 cm**-1 km/mol a.u.
-----------------------
    5: 525.15 12.51 0.01 (0.0 0.0 0.1)
";
    const NORMAL: &str = "****ORCA TERMINATED NORMALLY****\n";
    const UHF: &str = "\
UHF SPIN CONTAMINATION
----------------------

Expectation value of <S**2>     :     0.753477
Ideal value S*(S+1) for S=0.5   :     0.750000
Deviation                       :     0.003477
";

    #[test]
    fn correlated_energy_keeps_the_uhf_reference_and_ignores_excited_state_spins() {
        let job = format!("{START}| 1> ! UHF CCSD(T) STO-3G\n{GEOM}{UHF}\
UHF TRIPLES CORRECTION (Algorithm 1)
E(CCSD(T)) ... -74.3887124843
STATE  1: E= 0.071104 au 1.935 eV 15605.6 cm**-1 <S**2> = 8.870929 Mult 6
FINAL SINGLE POINT ENERGY -74.388712484300
{NORMAL}");
        let result = parse(&job).unwrap();
        let spin = result.spin.unwrap();
        assert_eq!(spin.reference, "UHF reference");
        assert_eq!(spin.observed, 0.753477);
        assert_eq!(spin.ideal, Some(0.75));
        assert!((spin.deviation().unwrap() - 0.003477).abs() < 1e-10);
        assert!(job.lines().nth(spin.line - 1).unwrap().contains("0.753477"));
        assert!(!spin.large());
        assert!(result.diagnostics.is_empty());
        assert_eq!(result.energy, Some(-74.388712484300));
    }

    #[test]
    fn only_a_spin_report_at_the_last_complete_geometry_can_raise_a_warning() {
        let other = GEOM.replace("1.231D+00", "1.45");
        let large = UHF.replace("0.753477", "1.694520").replace("0.003477", "0.944520");
        let first = format!("{START}{GEOM}{large}");
        let last = parse(&format!("{first}{other}{UHF}")).unwrap();
        assert!(!last.spin.unwrap().large());
        assert!(last.diagnostics.is_empty());
        assert!(parse(&format!("{first}{other}{NORMAL}")).unwrap().spin.is_none());
        assert!(parse(&format!("{first}{NORMAL}{START}{GEOM}")).unwrap().spin.is_none());
        assert!(parse(&format!("{first}COMPOUND JOB 2\n{GEOM}")).unwrap().spin.is_none());
        let truncated = format!("{START}{GEOM}{UHF}CARTESIAN COORDINATES (ANGSTROEM)\nFe 0 0 0\n\n{large}");
        assert!(!parse(&truncated).unwrap().spin.unwrap().large());
        let same = parse(&format!("{first}{GEOM}{NORMAL}")).unwrap();
        let spin = same.spin.unwrap();
        assert!(spin.large());
        assert_eq!(same.termination, Termination::Normal);
        assert_eq!(same.diagnostics.len(), 1);
        assert_eq!(same.diagnostics[0].line, spin.line);
        assert!(!same.diagnostics[0].error);
    }

    #[test]
    fn spin_targets_can_come_from_multiplicity_and_singlets_use_an_absolute_cutoff() {
        let parse_spin = |mult, value| {
            parse(&format!("{START}{GEOM}Multiplicity Mult .... {mult}\n\
UKS SPIN CONTAMINATION\nExpectation value of <S^2> : {value}\n")).unwrap().spin
        };
        assert!(!parse_spin(1, "0.099999").unwrap().large());
        assert!(parse_spin(1, "0.100000").unwrap().large());
        let spin = parse_spin(2, "8.25D-1").unwrap();
        assert_eq!(spin.reference, "UKS reference");
        assert_eq!(spin.ideal, Some(0.75));
        assert!(spin.large());
        assert_eq!(parse_spin(6, "8.7567").unwrap().ideal, Some(8.75));
        assert!(parse_spin(2, "NaN").is_none());
        let unknown = parse(&format!("{START}{GEOM}Expectation value of <S**2> : 0.83\n")).unwrap();
        assert_eq!(unknown.spin.unwrap().ideal, None);
        assert!(!unknown.spin.unwrap().large());
    }

    #[test]
    fn minima_and_transition_states_have_different_imaginary_frequency_checks() {
        let imaginary = FREQ.replace("525.15", "-525.15");
        let two = imaginary.replace("4: 0.00", "4: -110.22");
        for (input, freq, count, warn) in [
            ("! Opt Freq", FREQ, 0, false),
            ("! TightOpt Freq", &imaginary, 1, true),
            ("! OptTS Freq", &imaginary, 1, false),
            ("! OptTS Freq", &two, 2, true),
            ("%geom TS_search EF end", &two, 2, true),
            ("! NEB-TS", &two, 2, true),
        ] {
            let job = format!("{START}| 1> {input}\n* Geometry Optimization Run *\n{GEOM}\
*** THE OPTIMIZATION HAS CONVERGED ***\n{freq}{NORMAL}");
            let out = parse(&job).unwrap();
            let check = out.mode_check().unwrap();
            assert_eq!(check.imaginary, Some(count));
            assert_eq!(check.excessive(), warn, "{input}");
            assert_eq!(out.diagnostics.len(), usize::from(warn), "{input}");
            if warn {
                assert_eq!(out.diagnostics[0].line, out.frequencies.unwrap().line);
                assert!(!out.diagnostics[0].error);
            }
            assert_eq!(out.termination, Termination::Normal);
            assert_eq!(out.converged, Some(true));
        }
        let single = parse(&format!("{START}| 1> ! Freq # OptTS\n{GEOM}{two}{NORMAL}")).unwrap();
        assert!(single.mode_check().is_none());
        assert!(single.diagnostics.is_empty());
    }

    #[test]
    fn an_intermediate_or_truncated_hessian_cannot_validate_an_optimized_structure() {
        let run = format!("{START}* GEOMETRY OPTIMIZATION CYCLE 1 *\nFollowing TS mode number ... 0\n{GEOM}");
        let other = GEOM.replace("1.231D+00", "1.45");
        for table in [String::new(), format!("{FREQ}{other}"), FREQ.split("  5:").next().unwrap().into()] {
            let out = parse(&format!("{run}{table}{NORMAL}")).unwrap();
            let check = out.mode_check().unwrap();
            assert_eq!(check.kind, Optimization::TransitionState);
            assert_eq!(check.imaginary, None);
            assert!(!check.excessive());
        }
    }

    #[test]
    fn scanner_errors_can_start_after_the_source_location() {
        let text = "[file orca_tools/Tool-Scanner/qcscan1.cpp, line 106]:\n\
            \t Unknown identifier in GEOM block line 4 :\n\t Last token : COORDINATES\n";
        let out = parse(text).unwrap();
        assert_eq!(out.termination, Termination::Error);
        assert!(out.diagnostics[0].message.contains("Last token : COORDINATES"));
    }

    #[test]
    fn final_energy_coordinates_and_convergence_are_independent() {
        let final_coords = GEOM.replace("1.231D+00", "2.130");
        let text = format!("{START}{GEOM}FINAL SINGLE POINT ENERGY -100.0\n{final_coords}\
Total Charge    Charge  .... -1
Multiplicity     Mult   ....  3
WARNING !!!
 The optimization did not converge but reached the maximum number of
 optimization cycles.
-----
FINAL SINGLE POINT ENERGY -1.019D+02
{NORMAL}");
        let result = parse(&text.replace('\n', "\r\n")).unwrap();
        assert_eq!(result.termination, Termination::Normal);
        assert_eq!(result.converged, Some(false));
        assert_eq!(result.charge, Some(-1));
        assert_eq!(result.multiplicity, Some(3));
        assert_eq!(result.energy, Some(-101.9));
        let geometry = result.geometry.unwrap();
        assert_eq!(geometry.atoms, ["Fe", "Cl"]);
        assert_eq!(geometry.positions[1], Vec3::X * 2.13);
        assert!(result.diagnostics.iter().any(|d| d.message.contains("optimization cycles.")));
    }

    #[test]
    fn an_interrupted_final_coordinate_block_cannot_replace_the_last_complete_one() {
        let text = format!("{START}{GEOM}CARTESIAN COORDINATES (ANGSTROEM)\n----\nFe 1 2 3\n");
        let result = parse(&text).unwrap();
        assert_eq!(result.termination, Termination::Incomplete);
        assert_eq!(result.geometry.unwrap().positions[1], Vec3::X * 1.231);
        assert_eq!(result.diagnostics.len(), 1);
    }

    #[test]
    fn failures_are_readable_without_a_structure_or_earlier_jobs_success_banner() {
        let text = format!("{START}{GEOM}{NORMAL}{START}   INPUT ERROR\n     UNKNOWN KEYWORD\n    XXXX\n!!!!!\n");
        let output = parse(&text).unwrap();
        assert_eq!(output.termination, Termination::Error);
        assert!(output.geometry.is_none());
        assert!(output.diagnostics[0].message.contains("XXXX"));
        let failed = parse(&format!("{START}{GEOM}ORCA finished by error termination in SCF\n")).unwrap();
        assert_eq!(failed.termination, Termination::Error);
        assert!(failed.geometry.is_some());
        assert!(parse("DIIS error\nCalculation complete").is_err());
    }

    #[test]
    fn source_location_errors_and_decorated_warnings_are_recognised() {
        let error = "[file orca_main/main_util_tools.cpp, line 754]: Error : multiplicity (2) is even and number of electrons (10) is even -> impossible";
        let text = format!("{START}{GEOM}{error}\n\n{error}\n");
        let output = parse(&text).unwrap();
        assert_eq!(output.termination, Termination::Error);
        assert!(output.geometry.is_some());
        assert_eq!(output.diagnostics.len(), 1);
        assert_eq!(output.diagnostics[0].count, 2);
        assert!(output.diagnostics[0].message.starts_with("Error : multiplicity"));
        let early = parse("[file orca_main/main_input_geom_basis.cpp, line 611]: Error: 'END' expected in COORDS/XYZ").unwrap();
        assert_eq!(early.termination, Termination::Error);
        assert!(early.geometry.is_none());
        let warning = parse(&format!("{START}! Warning: Densities are linearized densities !\n{NORMAL}")).unwrap();
        assert_eq!(warning.termination, Termination::Normal);
        assert_eq!(warning.diagnostics.len(), 1);
        assert_eq!(warning.diagnostics[0].message, "Warning: Densities are linearized densities");
        assert!(!warning.diagnostics[0].error);
    }

    #[test]
    fn a_missing_blank_line_after_coordinates_preserves_the_next_section() {
        let text = format!("{START}{}\n{FREQ}{MODES}{NORMAL}", GEOM.trim_end());
        let output = parse(&text).unwrap();
        assert!(output.matching_frequencies());
        assert_eq!(output.frequencies.unwrap().rows[5].cm1, 525.15);
    }

    #[test]
    fn modes_are_indexed_by_orca_number_and_old_ir_format_is_supported() {
        let result = parse(&format!("{START}{GEOM}{FREQ}{MODES}{NORMAL}")).unwrap();
        assert!(result.matching_frequencies());
        let data = result.frequencies.unwrap();
        assert_eq!(data.scale, Some(0.95));
        let mode = &data.rows[5];
        assert_eq!(mode.cm1, 525.15);
        assert_eq!(mode.intensity, Some(12.51));
        assert_eq!(mode.vector.as_deref(), Some(&[-0.2, 0.0, 0.0, 0.98, 0.0, 0.0][..]));
        assert!(data.rows[4].vector.is_none());
    }

    #[test]
    fn missing_vectors_and_mismatched_geometries_are_never_silently_animated() {
        let truncated = MODES.split("    5  ").next().unwrap();
        let data = parse(&format!("{START}{GEOM}{FREQ}{truncated}")).unwrap().frequencies.unwrap();
        assert!(data.rows.iter().all(|row| row.vector.is_none()));
        let other = GEOM.replace("1.231D+00", "1.45");
        let output = parse(&format!("{START}{GEOM}{FREQ}{MODES}{other}{NORMAL}")).unwrap();
        assert!(!output.matching_frequencies());
        assert!(output.diagnostics.iter().any(|d| d.message.contains("geometry")));
    }

    #[test]
    fn the_real_transition_state_uses_the_second_frequency_analysis_and_final_single_point() {
        let text = include_str!("../../examples/TS_Gamma-3-6_ZZ-S_11.out");
        let out = parse(text).unwrap();
        assert_eq!(out.termination, Termination::Normal);
        assert_eq!(out.converged, Some(true));
        assert_eq!(out.multiplicity, Some(2));
        assert_eq!(out.energy, Some(-571.088194009354));
        assert!(out.matching_frequencies());
        assert_eq!(out.optimization, Some(Optimization::TransitionState));
        assert_eq!(out.mode_check().unwrap().imaginary, Some(1));
        assert!(!out.mode_check().unwrap().excessive());
        let spin = out.spin.unwrap();
        assert_eq!(spin.reference, "UHF reference");
        assert_eq!(spin.line, 8426);
        assert_eq!(spin.observed, 1.000898);
        assert!(spin.large());
        assert!(out.diagnostics.iter().any(|d| d.line == spin.line && !d.error));
        assert!(!out.diagnostics.iter().any(|d| d.error));
        let freq = out.frequencies.unwrap();
        assert_eq!(freq.rows.len(), 57);
        assert_eq!(freq.rows[6].cm1, -602.61);
        assert_eq!(freq.rows[7].intensity, Some(3.74));
        assert_eq!(freq.rows.iter().filter(|row| row.vector.is_some()).count(), 51);
    }
}
