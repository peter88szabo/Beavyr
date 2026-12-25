// src/molecule.rs

use bevy::prelude::*;
use std::collections::HashMap;

/// A lightweight snapshot of molecular coordinates (Å).
/// This is intentionally just a clone of `pos` so it’s cheap to create/apply.
#[allow(dead_code)]
pub type MolSnapshot = Vec<Vec3>;

/// Positions are stored in Å (Angstrom). All parsing is Å.
#[derive(Resource, Clone)]
pub struct Molecule {
    pub topology: Option<crate::molecule_builder::topology::Topology>,
    pub atoms: Vec<String>,
    pub pos: Vec<Vec3>,                           // positions in Å
    pub bonds: Vec<(usize, usize, f32)>,          // (i, j, distance in Å)
    pub hydrogen_bonds: Vec<(usize, usize, f32)>, // (i, j, distance in Å)
}

impl Molecule {
    /// No atoms at all -- what the program starts with, so it opens on an
    /// empty viewport rather than a structure nobody asked for.
    pub fn empty() -> Self {
        Molecule {
            atoms: Vec::new(),
            pos: Vec::new(),
            bonds: Vec::new(),
            hydrogen_bonds: Vec::new(),
            topology: None,
        }
    }

    /// Build from simple XYZ text (Å).
    ///
    /// Nothing in the running program calls this now that startup begins with
    /// an empty viewport -- the XYZ panel parses in place -- but it is the
    /// natural constructor and the tests build molecules with it.
    #[allow(dead_code)]
    pub fn from_xyz(xyz: &str) -> Self {
        let (_n, atoms, qxyz) = parse_xyz_angstrom(xyz);
        let pos: Vec<Vec3> = qxyz
            .into_iter()
            .map(|v| Vec3::new(v[0] as f32, v[1] as f32, v[2] as f32))
            .collect();

        let mut mol = Molecule {
            atoms,
            pos,
            bonds: vec![],
            hydrogen_bonds: vec![],
            topology: None,
        };
        mol.recompute_bonds(2.0, 3.0);
        mol
    }

    /// Replace atom positions with `new_pos` (Å).
    /// This function **only** updates `pos` — it does not recompute bonds or update transforms.
    /// Callers can decide when to trigger recompute/sync.
    pub fn set_pos(&mut self, new_pos: Vec<Vec3>) {
        self.pos = new_pos;
    }

    /// Create a snapshot of the current coordinates (Å).
    #[allow(dead_code)]
    pub fn snapshot(&self) -> MolSnapshot {
        self.pos.clone()
    }

    /// Apply a previously captured coordinate snapshot (Å).
    #[allow(dead_code)]
    pub fn apply_snapshot(&mut self, snap: &MolSnapshot) {
        self.pos = snap.clone();
    }

    /// Recompute covalent and hydrogen-bond lists based on current positions and settings.
    pub fn recompute_bonds(&mut self, thresh_scale: f32, hbond_cutoff: f32) {
        // Tunable element sets (extend/trim as you like)
        let is_donor = |s: &str| matches!(s, "O" | "N" | "S" | "F" | "P");
        let is_acceptor = |s: &str| matches!(s, "O" | "N" | "S" | "F" | "Cl" | "Br" | "I" | "P");

        let ha_cut = hbond_cutoff.max(1.2); // H···A cutoff (Å)
        let da_cut = (hbond_cutoff + 1.0).min(4.0); // D···A cutoff (Å), a bit looser

        self.bonds.clear();
        self.hydrogen_bonds.clear();

        let n = self.atoms.len();
        if n == 0 {
            return;
        }

        if self.topology.as_ref().is_some_and(|t| !t.valid_for(&self.atoms)) {
            self.topology = None;
        }
        if let Some(topology) = &self.topology {
            self.bonds = topology.bonds.iter().map(|&(a,b,_)| (a,b,self.pos[a].distance(self.pos[b]))).collect();
        } else {
            self.recompute_covalent_bonds(thresh_scale);
        }

        // Build adjacency from covalent bonds
        let mut bonded_to: Vec<Vec<usize>> = vec![Vec::new(); n];
        for &(i, j, _) in &self.bonds {
            bonded_to[i].push(j);
            bonded_to[j].push(i);
        }

        // 2) H-bonds (distance-only), store (H, A, H···A) and SKIP acceptors that are donor-neighbors.
        //
        // Only acceptor-capable heavy atoms can ever match, so the grid is built over
        // that subset alone.  Querying it per hydrogen turns the old O(n²) sweep into
        // O(n · neighbours), which is what keeps trajectory playback smooth on large
        // systems (the whole bond graph is recomputed per frame when `fixed_bonds`
        // is off).
        let acceptors: Vec<usize> = (0..n)
            .filter(|&a| self.atoms[a] != "H" && is_acceptor(&self.atoms[a]))
            .collect();
        if acceptors.is_empty() {
            return;
        }

        let acceptor_grid = SpatialGrid::build(acceptors.iter().copied(), &self.pos, ha_cut);

        // Reused across hydrogens so the per-atom query allocates nothing.
        let mut candidates: Vec<usize> = Vec::new();

        for h in 0..n {
            if self.atoms[h] != "H" {
                continue;
            }

            // donor D must be a heavy atom covalently bonded to this H
            let mut donor: Option<usize> = None;
            for &nb in &bonded_to[h] {
                if self.atoms[nb] != "H" && is_donor(&self.atoms[nb]) {
                    donor = Some(nb);
                    break;
                }
            }
            let Some(d) = donor else {
                continue;
            };

            let p_h = self.pos[h];
            let p_d = self.pos[d];

            candidates.clear();
            acceptor_grid.collect_neighbors(p_h, &mut candidates);

            for &a in &candidates {
                if a == h || a == d {
                    continue;
                }

                // exclude nearest-neighbor heavy atoms: A must NOT be covalently bonded to D
                if bonded_to[d].contains(&a) {
                    continue;
                }

                // distance checks
                let ha = p_h.distance(self.pos[a]); // H···A
                if ha > ha_cut {
                    continue;
                }
                let da = p_d.distance(self.pos[a]); // D···A
                if da > da_cut {
                    continue;
                }

                // Each acceptor lives in exactly one cell and the 27 queried cells are
                // distinct, so a given (h, a) pair is produced at most once.
                self.hydrogen_bonds.push((h, a, ha));
            }
        }
    }

    fn recompute_covalent_bonds(&mut self, thresh_scale: f32) {
        const SPATIAL_GRID_ATOM_THRESHOLD: usize = 256;

        let n = self.atoms.len();
        if n < SPATIAL_GRID_ATOM_THRESHOLD {
            for i in 0..n {
                for j in (i + 1)..n {
                    self.push_bond_if_close(i, j, thresh_scale);
                }
            }
            return;
        }

        let max_radius = self
            .atoms
            .iter()
            .map(|sym| covalent_radius_angstrom(sym))
            .fold(0.0_f32, f32::max);
        let cell_size = (max_radius * 2.0 * thresh_scale).max(0.5);

        let grid = SpatialGrid::build(0..n, &self.pos, cell_size);

        let mut candidates: Vec<usize> = Vec::new();
        for i in 0..n {
            let p = self.pos[i];
            candidates.clear();
            grid.collect_neighbors(p, &mut candidates);
            for &j in &candidates {
                // Visit each unordered pair once.
                if j <= i {
                    continue;
                }
                self.push_bond_if_close(i, j, thresh_scale);
            }
        }
    }

    fn push_bond_if_close(&mut self, i: usize, j: usize, thresh_scale: f32) {
        let ri = covalent_radius_angstrom(&self.atoms[i]);
        let rj = covalent_radius_angstrom(&self.atoms[j]);
        let cutoff = (ri + rj) * thresh_scale;
        let d = self.pos[i].distance(self.pos[j]);
        if d > 0.01 && d <= cutoff {
            self.bonds.push((i, j, d));
        }
    }
}

/// Uniform spatial hash over a subset of atom positions.
///
/// `cell_size` must be >= the query radius, so that every point within that
/// radius of a query position lands in one of the 27 cells around it.
pub struct SpatialGrid {
    cell_size: f32,
    cells: HashMap<(i32, i32, i32), Vec<usize>>,
}

impl SpatialGrid {
    pub fn build(indices: impl Iterator<Item = usize>, pos: &[Vec3], cell_size: f32) -> Self {
        let cell_size = cell_size.max(0.5);
        let mut cells: HashMap<(i32, i32, i32), Vec<usize>> = HashMap::new();
        for i in indices {
            if let Some(&p) = pos.get(i) {
                cells.entry(grid_cell(p, cell_size)).or_default().push(i);
            }
        }
        Self { cell_size, cells }
    }

    /// Append every indexed point in the 27 cells surrounding `p` into `out`.
    /// `out` is caller-owned so the query allocates nothing in a hot loop.
    pub fn collect_neighbors(&self, p: Vec3, out: &mut Vec<usize>) {
        let (cx, cy, cz) = grid_cell(p, self.cell_size);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(bucket) = self.cells.get(&(cx + dx, cy + dy, cz + dz)) {
                        out.extend_from_slice(bucket);
                    }
                }
            }
        }
    }
}

fn grid_cell(p: Vec3, cell_size: f32) -> (i32, i32, i32) {
    (
        (p.x / cell_size).floor() as i32,
        (p.y / cell_size).floor() as i32,
        (p.z / cell_size).floor() as i32,
    )
}

// ---- Parsers (Ångström) ----

fn xyz_row(line: &str) -> Option<(&str, [f64; 3])> {
    let mut fields = line.split_whitespace();
    let symbol = fields.next()?;
    let mut xyz = [0.0_f64; 3];
    for value in &mut xyz {
        *value = fields.next()?.parse().ok()?;
        if !value.is_finite() {
            return None;
        }
    }
    Some((symbol, xyz))
}

/// A counted XYZ frame has a physical comment line, which may be blank or
/// look exactly like an atom. Accept an omitted comment only when counting
/// the first row as an atom lands on EOF or the next frame's count.
pub(crate) fn xyz_comment<'a>(
    lines: &mut std::iter::Peekable<std::iter::Enumerate<std::str::Lines<'a>>>,
    count: usize,
) -> &'a str {
    let Some(&(_, first)) = lines.peek() else {
        return "";
    };
    if count > 0
        && xyz_row(first).is_some_and(|(symbol, _)| {
            is_dummy(symbol)
                || symbol.eq_ignore_ascii_case("D")
                || symbol.eq_ignore_ascii_case("T")
                || ELEMENT_SYMBOLS
                    .iter()
                    .any(|s| s.eq_ignore_ascii_case(symbol))
        })
    {
        let boundary = lines
            .clone()
            .filter(|(_, l)| !l.trim().is_empty())
            .nth(count);
        if boundary.is_none_or(|(_, line)| line.trim().parse::<usize>().is_ok()) {
            return "";
        }
    }
    lines.next();
    first
}

pub fn parse_xyz_angstrom(xyz: &str) -> (usize, Vec<String>, Vec<Vec<f64>>) {
    let (atoms, coords, _) = parse_xyz_first_frame_angstrom(xyz);
    (atoms.len(), atoms, coords)
}

/// Parse only the first XYZ frame (Å). Returns (atoms, coords, extra_frames).
pub fn parse_xyz_first_frame_angstrom(xyz: &str) -> (Vec<String>, Vec<Vec<f64>>, bool) {
    let mut lines = xyz.lines().enumerate().peekable();
    while lines.next_if(|(_, line)| line.trim().is_empty()).is_some() {}
    let count = lines
        .peek()
        .and_then(|(_, line)| line.trim().parse::<usize>().ok());
    if let Some(count) = count {
        lines.next();
        xyz_comment(&mut lines, count);
    }

    let mut atoms = Vec::new();
    let mut coords = Vec::new();
    let mut rows = lines.filter(|(_, line)| !line.trim().is_empty());
    for (_, line) in rows.by_ref().take(count.unwrap_or(usize::MAX)) {
        if let Some((symbol, xyz)) = xyz_row(line) {
            atoms.push(symbol.to_owned());
            coords.push(xyz.to_vec());
        } else if count.is_some() {
            // Never fill a malformed frame with atoms from the next one.
            return Default::default();
        }
    }
    if count.is_some_and(|n| atoms.len() != n) {
        return Default::default();
    }
    (atoms, coords, rows.next().is_some())
}

/// Parse one complete XYZ frame without silently discarding malformed rows.
///
/// The interactive molecule loader deliberately keeps its forgiving parser for
/// display and editing. Calculation entry points need the opposite contract:
/// a truncated frame, a non-finite coordinate, or trailing frame data must not
/// turn into a different, apparently valid geometry. This parser retains the
/// loader's counted/headerless XYZ and optional-comment conventions, but
/// returns an error instead of an empty or partial molecule.
pub(crate) fn parse_xyz_angstrom_strict(
    xyz: &str,
) -> Result<(Vec<String>, Vec<Vec<f64>>), String> {
    let mut lines = xyz.lines().enumerate().peekable();
    while lines.next_if(|(_, line)| line.trim().is_empty()).is_some() {}
    let Some((_, first)) = lines.peek() else {
        return Err("The XYZ input is empty.".into());
    };
    let count = match first.trim().parse::<usize>() {
        Ok(count) => {
            lines.next();
            Some(count)
        }
        Err(_) => None,
    };
    if count == Some(0) {
        return Err("The XYZ input contains no atoms.".into());
    }
    if let Some(count) = count {
        // Use the same comment disambiguation as the display parser, including
        // its support for an omitted comment line.
        xyz_comment(&mut lines, count);
    }

    let mut atoms = Vec::new();
    let mut coords = Vec::new();
    let mut rows = lines.filter(|(_, line)| !line.trim().is_empty());
    let mut push_row = |line_no: usize, line: &str| -> Result<(), String> {
        let (symbol, xyz) = xyz_row(line).ok_or_else(|| {
            format!("Invalid or non-finite XYZ coordinate row at line {}.", line_no + 1)
        })?;
        atoms.push(symbol.to_owned());
        coords.push(xyz.to_vec());
        Ok(())
    };

    if let Some(count) = count {
        for _ in 0..count {
            let Some((line_no, line)) = rows.next() else {
                return Err(format!(
                    "The XYZ frame ends after {} atoms; expected {count}.",
                    atoms.len()
                ));
            };
            push_row(line_no, line)?;
        }
        if let Some((line_no, line)) = rows.next() {
            return Err(format!(
                "Unexpected data after the first XYZ frame at line {}: {line:?}. \
                 Frequency and optimization entry points require one frame.",
                line_no + 1
            ));
        }
    } else {
        for (line_no, line) in rows {
            push_row(line_no, line)?;
        }
    }
    if atoms.is_empty() {
        return Err("The XYZ input contains no atoms.".into());
    }
    Ok((atoms, coords))
}

/// The placeholder element: not an atom, a position.
///
/// A dummy marks a point in space so a fragment can be built against it -- the
/// centre of a cyclopentadienyl ring, so the ring bonds to a metal through its
/// centroid rather than through one carbon. It is scaffolding, and it never
/// reaches a quantum-chemistry program: every writer that produces calculation
/// input strips it. Builder cleanup works on a copy and keeps the placeholder.
pub const DUMMY_SYMBOL: &str = "X";

/// Whether this symbol names a dummy rather than an element.
///
/// `X` and `Xx` both, and case-insensitively, because a symbol can arrive
/// typed by hand as well as chosen from the list.
pub fn is_dummy(symbol: &str) -> bool {
    let symbol = symbol.trim();
    symbol.eq_ignore_ascii_case("x") || symbol.eq_ignore_ascii_case("xx")
}

/// The same atoms and positions with the dummies taken out.
///
/// Every path that hands a structure to a program goes through this. A dummy
/// reaching ORCA or xTB is not a small error: the program stops on an unknown
/// element, and the user finds out after the queue, not before it.
pub fn without_dummies(
    atoms: &[String],
    positions: &[Vec3],
) -> Result<(Vec<String>, Vec<Vec3>), String> {
    if atoms.len() != positions.len() {
        return Err(format!(
            "Atom/position length mismatch: {} atoms but {} positions",
            atoms.len(),
            positions.len()
        ));
    }
    if positions.iter().any(|position| !position.is_finite()) {
        return Err("Cannot filter a geometry with non-finite coordinates".to_string());
    }

    let mut kept_atoms = Vec::with_capacity(atoms.len());
    let mut kept_positions = Vec::with_capacity(positions.len());
    for (symbol, position) in atoms.iter().zip(positions) {
        if is_dummy(symbol) {
            continue;
        }
        kept_atoms.push(symbol.clone());
        kept_positions.push(*position);
    }
    if kept_atoms.is_empty() {
        return Err("There are no real atoms left after dummy filtering".to_string());
    }
    Ok((kept_atoms, kept_positions))
}

/// How many dummies are in this structure, for saying so before a run.
pub fn dummy_count(atoms: &[String]) -> usize {
    atoms.iter().filter(|symbol| is_dummy(symbol)).count()
}

pub fn covalent_radius_angstrom(sym: &str) -> f32 {
    match sym {
        "H" => 0.45,
        "He" => 0.28,
        "Li" => 1.28,
        "Be" => 0.96,
        "B" => 0.84,
        "C" => 0.75,
        "N" => 0.70,
        "O" => 0.70,
        "F" => 0.57,
        "Ne" => 0.58,
        "Na" => 1.66,
        "Mg" => 1.41,
        "Al" => 1.21,
        "Si" => 1.11,
        "P" => 1.07,
        "S" => 1.05,
        "Cl" => 1.02,
        "Ar" => 1.06,
        "K" => 2.03,
        "Ca" => 1.76,
        "Sc" => 1.70,
        "Ti" => 1.60,
        "V" => 1.53,
        "Cr" => 1.39,
        "Mn" => 1.39,
        "Fe" => 1.32,
        "Co" => 1.26,
        "Ni" => 1.24,
        "Cu" => 1.32,
        "Zn" => 1.22,
        "Ga" => 1.22,
        "Ge" => 1.20,
        "As" => 1.19,
        "Se" => 1.20,
        "Br" => 1.20,
        "Kr" => 1.16,
        "Rb" => 2.20,
        "Sr" => 1.95,
        "Y" => 1.90,
        "Zr" => 1.75,
        "Nb" => 1.64,
        "Mo" => 1.54,
        "Tc" => 1.47,
        "Ru" => 1.46,
        "Rh" => 1.42,
        "Pd" => 1.39,
        "Ag" => 1.45,
        "Cd" => 1.44,
        "In" => 1.42,
        "Sn" => 1.39,
        "Sb" => 1.39,
        "Te" => 1.38,
        "I" => 1.39,
        "Xe" => 1.40,
        "Cs" => 2.44,
        "Ba" => 2.15,
        "La" => 2.07,
        "Ce" => 2.04,
        "Pr" => 2.03,
        "Nd" => 2.01,
        "Pm" => 1.99,
        "Sm" => 1.98,
        "Eu" => 1.98,
        "Gd" => 1.96,
        "Tb" => 1.94,
        "Dy" => 1.92,
        "Ho" => 1.92,
        "Er" => 1.89,
        "Tm" => 1.90,
        "Yb" => 1.87,
        "Lu" => 1.87,
        "Hf" => 1.75,
        "Ta" => 1.70,
        "W" => 1.62,
        "Re" => 1.51,
        "Os" => 1.44,
        "Ir" => 1.41,
        "Pt" => 1.36,
        "Au" => 1.36,
        "Hg" => 1.32,
        "Tl" => 1.45,
        "Pb" => 1.46,
        "Bi" => 1.48,
        "Po" => 1.40,
        "At" => 1.50,
        "Rn" => 1.50,
        "Fr" => 2.60,
        "Ra" => 2.21,
        "Ac" => 2.15,
        "Th" => 2.06,
        "Pa" => 2.00,
        "U" => 1.96,
        "Np" => 1.90,
        "Pu" => 1.87,
        "Am" => 1.80,
        "Cm" => 1.69,
        "Bk" => 1.68,
        "Cf" => 1.68,
        "Es" => 1.65,
        "Fm" => 1.67,
        "Md" => 1.73,
        "No" => 1.76,
        "Lr" => 1.61,
        // Bonds are perceived from the summed radii times a scale, so this
        // number decides what a dummy connects to -- and it has to connect,
        // or the fragment editor cannot find the ring on the far side of a
        // metal-centroid bond and there is nothing to rotate.
        //
        // 0.45 puts the cutoff against carbon at 1.44 A at the standard
        // scale of 1.2: far enough to reach a benzene centroid (1.39 A) and
        // a cyclopentadienyl one (1.22 A), and a metal at 1.65 A, while
        // staying close enough to a bond length not to reach across a gap.
        "X" | "Xx" => 0.45,
        _ => 0.77,
    }
}

/// Canonical symbols in atomic-number order for file readers, colours and the builder.
pub const ELEMENT_SYMBOLS: &[&str] = &[
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

pub fn atomic_number(sym: &str) -> Option<u32> {
    ELEMENT_SYMBOLS
        .iter()
        .position(|&s| s == sym)
        .map(|i| i as u32 + 1)
}

/// The inverse of `atomic_number`: element symbol for a given atomic number
/// (1-based), same table so the two can never drift apart.
pub fn element_symbol(z: u32) -> Option<&'static str> {
    ELEMENT_SYMBOLS.get((z as usize).checked_sub(1)?).copied()
}

/// Standard atomic weight in g/mol (amu), same element set and ordering as
/// `atomic_number` -- generated the same way so the two tables cannot
/// silently drift apart. IUPAC 2021 standard atomic weights; for elements
/// with no stable isotope, the mass of the longest-lived known isotope
/// (the usual convention, e.g. NIST's own tables).
pub fn atomic_mass_amu(sym: &str) -> Option<f64> {
    const MASSES: [f64; ELEMENT_SYMBOLS.len()] = [
        1.008, 4.0026, 6.94, 9.0122, 10.81, 12.011, 14.007, 15.999, 18.998, 20.18, 22.99, 24.305, 26.982, 28.085, 30.974, 32.06, 35.45, 39.948, 39.098, 40.078, 44.956, 47.867, 50.942, 51.996, 54.938, 55.845, 58.933, 58.693, 63.546, 65.38, 69.723, 72.63, 74.922, 78.971, 79.904, 83.798, 85.468, 87.62, 88.906, 91.224, 92.906, 95.95, 97.0, 101.07, 102.91, 106.42, 107.87, 112.41, 114.82, 118.71, 121.76, 127.6, 126.9, 131.29, 132.91, 137.33, 138.91, 140.12, 140.91, 144.24, 145.0, 150.36, 151.96, 157.25, 158.93, 162.5, 164.93, 167.26, 168.93, 173.05, 174.97, 178.49, 180.95, 183.84, 186.21, 190.23, 192.22, 195.08, 196.97, 200.59, 204.38, 207.2, 208.98, 209.0, 210.0, 222.0, 223.0, 226.0, 227.0, 232.04, 231.04, 238.03, 237.0, 244.0, 243.0, 247.0, 247.0, 251.0, 252.0, 257.0, 258.0, 259.0, 262.0,
        // Rf through Og: isotope mass numbers in the IUPAC table, 4 May 2022.
        // https://iupac.org/wp-content/uploads/2022/05/IUPAC_Periodic_Table-04May22.pdf
        267.0, 268.0, 269.0, 270.0, 269.0, 277.0, 281.0, 282.0, 285.0, 286.0,
        290.0, 290.0, 293.0, 294.0, 294.0,
    ];
    atomic_number(sym).map(|z| MASSES[(z - 1) as usize])
}

/// `NA` and `na` to `Na`: the capitalisation element symbols are written in.
/// Returns `None` for anything that is not one or two ASCII letters, so a
/// stray token in an XYZ file is reported as unknown rather than mangled.
fn title_case(sym: &str) -> Option<String> {
    if sym.is_empty() || sym.len() > 2 || !sym.chars().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    let mut out = String::with_capacity(sym.len());
    for (i, c) in sym.chars().enumerate() {
        if i == 0 {
            out.push(c.to_ascii_uppercase());
        } else {
            out.push(c.to_ascii_lowercase());
        }
    }
    Some(out)
}

/// What a structure is made of: how many atoms, its molecular formula, and
/// its molecular weight.
///
/// This is the sanity check a chemist makes before spending CPU on a
/// structure -- a formula one hydrogen short of what you expected means the
/// geometry is wrong, and it is far cheaper to notice here than after the
/// optimisation has run.
pub struct Composition {
    /// Total number of atoms, unknown symbols included.
    pub natoms: usize,
    /// Molecular formula in Hill notation, e.g. `C12 : H24 : O2`.
    pub formula: String,
    /// Molecular weight in g/mol, or `None` if any symbol has no known mass.
    /// Deliberately not a partial sum: a weight quietly missing one atom's
    /// contribution is worse than no weight at all.
    pub mass_amu: Option<f64>,
    /// Symbols that are in no element table, in the order first met. Shown to
    /// the user rather than swallowed, since they are usually a typo in the
    /// XYZ file.
    pub unknown: Vec<String>,
}

/// Summarise a list of atomic symbols.
///
/// Ordering is Hill notation, the convention every chemist reads formulas in:
/// carbon first, then hydrogen, then every other element alphabetically. With
/// no carbon present, all elements are alphabetical. A count of one is left
/// off, so water is `H2 : O` and not `H2 : O1`.
pub fn composition(atoms: &[String]) -> Composition {
    use std::collections::BTreeMap;

    let mut counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut unknown: Vec<String> = Vec::new();

    for sym in atoms {
        // Symbols reach us straight from an XYZ file, so `NA`, `na` and `Na`
        // all turn up. Canonicalise before counting, or one element lands in
        // the formula three times.
        //
        // Note this is done here only. `atomic_number` itself is
        // case-sensitive, as is `covalent_radius_angstrom`, so an oddly-cased
        // file still draws with default radii -- a separate problem, not one
        // to fix silently from inside a formula routine.
        let canon = title_case(sym)
            .and_then(|t| atomic_number(&t).and_then(element_symbol))
            .map(|s| s.to_string())
            .unwrap_or_else(|| {
                if !unknown.iter().any(|u| u == sym) {
                    unknown.push(sym.clone());
                }
                sym.clone()
            });
        *counts.entry(canon).or_insert(0) += 1;
    }

    // Hill order: C, then H, then the rest alphabetically -- which is the
    // order `BTreeMap` already holds them in once C and H are lifted out.
    let mut ordered: Vec<(String, usize)> = Vec::new();
    let has_carbon = counts.contains_key("C");
    if has_carbon {
        for lead in ["C", "H"] {
            if let Some(n) = counts.remove(lead) {
                ordered.push((lead.to_string(), n));
            }
        }
    }
    ordered.extend(counts.into_iter());

    let formula = ordered
        .iter()
        .map(|(sym, n)| {
            if *n == 1 {
                sym.clone()
            } else {
                format!("{sym}{n}")
            }
        })
        .collect::<Vec<_>>()
        .join(" : ");

    let mass_amu = if unknown.is_empty() {
        Some(
            ordered
                .iter()
                .map(|(sym, n)| atomic_mass_amu(sym).unwrap_or(0.0) * *n as f64)
                .sum(),
        )
    } else {
        None
    };

    Composition {
        natoms: atoms.len(),
        formula,
        mass_amu,
        unknown,
    }
}


#[cfg(test)]
mod tests {
    use super::*;

    /// The program opens with no structure at all, so every consumer of the
    /// molecule has to cope with zero atoms from the first frame onward.
    #[test]
    fn an_empty_molecule_has_nothing_in_it() {
        let mol = Molecule::empty();
        assert!(mol.atoms.is_empty());
        assert!(mol.pos.is_empty());
        assert!(mol.bonds.is_empty());
        assert!(mol.hydrogen_bonds.is_empty());
    }

    #[test]
    fn perceiving_bonds_on_an_empty_molecule_is_a_no_op() {
        let mut mol = Molecule::empty();
        mol.recompute_bonds(1.2, 2.5);
        assert!(mol.bonds.is_empty());
    }

    /// Loading empty text is the same as starting empty -- the XYZ box begins
    /// blank, and applying it must not be a special case.
    #[test]
    fn empty_xyz_text_parses_to_an_empty_molecule() {
        let mol = Molecule::from_xyz("");
        assert!(mol.atoms.is_empty());
        assert!(mol.pos.is_empty());
    }

    #[test]
    fn xyz_counted_comments_never_displace_the_last_atom() {
        for comment in [
            "0 1 2 3",
            "-84.2 1.25 0 8",
            "Frame 1 2 3",
            "Energy -4.25 2 3",
            "C 1 2 3",
            "X 0 0 0",
            "2",
            "",
        ] {
            let text = format!("\n2\r\n{comment}\r\nFe 0 1 0\r\nCl 2.5 0 0\r\n");
            let (n, atoms, coords) = parse_xyz_angstrom(&text);
            assert_eq!(n, 2, "{comment:?}");
            assert_eq!(atoms, ["Fe", "Cl"], "{comment:?}");
            assert_eq!(coords[1], [2.5, 0.0, 0.0]);
            let (first_atoms, first_coords, more) = parse_xyz_first_frame_angstrom(&text);
            assert!(!more);
            assert_eq!((atoms, coords), (first_atoms, first_coords));
            let frames = crate::trajectory::parse_multi_xyz(&text).unwrap();
            assert_eq!(frames.len(), 1);
            assert_eq!(frames[0].atoms, ["Fe", "Cl"]);
            assert_eq!(frames[0].metadata.comment, comment);
            assert_eq!(frames[0].pos[1], Vec3::new(2.5, 0.0, 0.0));
        }
    }

    #[test]
    fn xyz_comments_and_omitted_comments_are_decided_per_frame() {
        let text = concat!(
            "2\nX 1 0 0\nFe 0 0 0\n\n",
            "2\nC 9 8 7\nX 2 0 0\nFe 1 0 0\n",
            "2\n\nX 3 0 0\nFe 2 0 0\n",
            "2\nEnergy: -4.25 2 3\nX 4 0 0\nFe 3 0 0\n",
            "2\nX 5 0 0\nFe 4 0 0\n"
        );
        let frames = crate::trajectory::parse_multi_xyz(text).unwrap();
        assert_eq!(frames.len(), 5);
        for (i, frame) in frames.iter().enumerate() {
            assert_eq!(frame.atoms, ["X", "Fe"]);
            assert_eq!(frame.pos[0].x, (i + 1) as f32);
        }
        assert_eq!(frames[1].metadata.comment, "C 9 8 7");
        assert_eq!(frames[3].metadata.comment, "Energy: -4.25 2 3");
        assert_eq!(frames[3].metadata.energy_hartree, Some(-4.25));
        let (atoms, coords, more) = parse_xyz_first_frame_angstrom(text);
        assert!(more);
        assert_eq!(atoms, ["X", "Fe"]);
        assert_eq!(coords.len(), 2);
        assert_eq!(parse_xyz_angstrom(text), (2, atoms, coords));
    }

    #[test]
    fn xyz_truncated_frame_cannot_be_filled_with_numeric_metadata() {
        let huge = format!("{}\n\nH 0 0 0\n", usize::MAX);
        assert!(crate::trajectory::parse_multi_xyz(&huge).is_err());
        assert!(parse_xyz_angstrom(&huge).1.is_empty());
        for text in [
            "2\n0 1 2 3\nHe 0 0 0\n",
            "2\nFrame 1 2 3\nH 0 1 2\n",
            "2\n\nHe 0 0 0\n",
        ] {
            assert!(crate::trajectory::parse_multi_xyz(text).is_err());
            assert!(parse_xyz_first_frame_angstrom(text).0.is_empty());
            assert!(parse_xyz_angstrom(text).1.is_empty());
        }
    }

    #[test]
    fn xyz_headerless_fragments_and_count_only_files_keep_the_first_atom() {
        for header in ["", "2\n", "2\n\n"] {
            let xyz = format!("{header}fe -0.5 1.2e-8 1.1\nXx 0 0 0\n");
            let (n, atoms, positions) = parse_xyz_angstrom(&xyz);
            assert_eq!(n, 2);
            assert_eq!(atoms, ["fe", "Xx"]);
            assert_eq!(positions[0], [-0.5, 1.2e-8, 1.1]);
        }
    }

    fn syms(list: &[&str]) -> Vec<String> {
        list.iter().map(|s| s.to_string()).collect()
    }

    /// Hill notation is what a chemist reads: carbon, then hydrogen, then the
    /// rest alphabetically -- regardless of the order the atoms sit in the
    /// XYZ file.
    #[test]
    fn the_formula_is_written_in_hill_order() {
        let atoms = syms(&["O", "H", "C", "H", "C", "O", "H", "H"]);
        assert_eq!(composition(&atoms).formula, "C2 : H4 : O2");
    }

    /// With no carbon there is nothing to lift out, so everything is
    /// alphabetical -- water is `H2 : O`, not `O : H2`.
    #[test]
    fn without_carbon_every_element_is_alphabetical() {
        let atoms = syms(&["O", "H", "H"]);
        assert_eq!(composition(&atoms).formula, "H2 : O");
    }

    /// A count of one is left off, as in every printed formula.
    #[test]
    fn a_single_atom_of_an_element_carries_no_count() {
        let atoms = syms(&["C", "H", "H", "H", "H"]);
        assert_eq!(composition(&atoms).formula, "C : H4");
    }

    /// XYZ files come with the case however the writing program felt: `NA`
    /// from a fixed-format writer, `na` from a careless one. All three are
    /// sodium and must land in one entry.
    #[test]
    fn symbols_are_counted_regardless_of_how_they_were_capitalised() {
        let atoms = syms(&["NA", "na", "Na", "cl", "Cl"]);
        let c = composition(&atoms);
        assert_eq!(c.formula, "Cl2 : Na3");
        assert_eq!(c.natoms, 5);
    }

    /// The number the user is really checking: did I lose an atom?
    #[test]
    fn the_atom_count_is_the_raw_number_of_atoms() {
        let atoms = syms(&["C", "H", "H", "H", "H"]);
        assert_eq!(composition(&atoms).natoms, 5);
    }

    #[test]
    fn the_molecular_weight_sums_the_standard_atomic_weights() {
        // Water: 2 * 1.008 + 15.999
        let atoms = syms(&["O", "H", "H"]);
        let mass = composition(&atoms).mass_amu.unwrap();
        assert!((mass - 18.015).abs() < 1e-6, "got {mass}");
    }

    #[test]
    fn dodecane_diol_reproduces_the_formula_in_the_request() {
        let mut atoms = vec!["C".to_string(); 12];
        atoms.extend(vec!["H".to_string(); 24]);
        atoms.extend(vec!["O".to_string(); 2]);
        let c = composition(&atoms);
        assert_eq!(c.formula, "C12 : H24 : O2");
        assert_eq!(c.natoms, 38);
    }

    /// A typo in an XYZ file must not turn into a molecular weight that is
    /// quietly too small -- the user would trust it.
    #[test]
    fn an_unknown_symbol_suppresses_the_weight_and_is_named() {
        let atoms = syms(&["C", "H", "Xx"]);
        let c = composition(&atoms);
        assert_eq!(c.mass_amu, None);
        assert_eq!(c.unknown, vec!["Xx".to_string()]);
        assert_eq!(c.natoms, 3);
    }

    /// The program opens empty, so the panel asks for this on the first frame.
    #[test]
    fn an_empty_molecule_has_an_empty_formula_and_no_weight() {
        let c = composition(&[]);
        assert_eq!(c.natoms, 0);
        assert_eq!(c.formula, "");
        assert_eq!(c.mass_amu, Some(0.0));
    }

    #[test]
    fn atomic_mass_matches_well_known_values() {
        assert!((atomic_mass_amu("H").unwrap() - 1.008).abs() < 1e-6);
        assert!((atomic_mass_amu("C").unwrap() - 12.011).abs() < 1e-6);
        assert!((atomic_mass_amu("O").unwrap() - 15.999).abs() < 1e-6);
        assert_eq!(atomic_mass_amu("Xx"), None);
    }


    /// Deterministic LCG so the fixtures are reproducible without a rand dep.
    struct Lcg(u64);
    impl Lcg {
        fn next_f32(&mut self) -> f32 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((self.0 >> 33) as f32) / ((1u64 << 31) as f32)
        }
    }

    fn fixture(n: usize, box_size: f32, seed: u64) -> (Vec<String>, Vec<Vec3>) {
        let symbols = ["H", "H", "O", "N", "C", "S", "Cl"];
        let mut rng = Lcg(seed);
        let mut atoms = Vec::with_capacity(n);
        let mut pos = Vec::with_capacity(n);
        for i in 0..n {
            atoms.push(symbols[i % symbols.len()].to_string());
            pos.push(Vec3::new(
                rng.next_f32() * box_size,
                rng.next_f32() * box_size,
                rng.next_f32() * box_size,
            ));
        }
        (atoms, pos)
    }

    /// Brute-force reference for covalent bonds.
    fn covalent_reference(
        atoms: &[String],
        pos: &[Vec3],
        thresh_scale: f32,
    ) -> Vec<(usize, usize)> {
        let n = atoms.len();
        let mut out = Vec::new();
        for i in 0..n {
            for j in (i + 1)..n {
                let cutoff = (covalent_radius_angstrom(&atoms[i])
                    + covalent_radius_angstrom(&atoms[j]))
                    * thresh_scale;
                let d = pos[i].distance(pos[j]);
                if d > 0.01 && d <= cutoff {
                    out.push((i, j));
                }
            }
        }
        out.sort_unstable();
        out
    }

    /// Brute-force reference for hydrogen bonds, mirroring the pre-grid logic.
    fn hbond_reference(
        atoms: &[String],
        pos: &[Vec3],
        bonds: &[(usize, usize, f32)],
        hbond_cutoff: f32,
    ) -> Vec<(usize, usize)> {
        let is_donor = |s: &str| matches!(s, "O" | "N" | "S" | "F" | "P");
        let is_acceptor = |s: &str| matches!(s, "O" | "N" | "S" | "F" | "Cl" | "Br" | "I" | "P");
        let ha_cut = hbond_cutoff.max(1.2);
        let da_cut = (hbond_cutoff + 1.0).min(4.0);

        let n = atoms.len();
        let mut bonded_to: Vec<Vec<usize>> = vec![Vec::new(); n];
        for &(i, j, _) in bonds {
            bonded_to[i].push(j);
            bonded_to[j].push(i);
        }

        let mut out = Vec::new();
        for h in 0..n {
            if atoms[h] != "H" {
                continue;
            }
            let Some(&d) = bonded_to[h]
                .iter()
                .find(|&&nb| atoms[nb] != "H" && is_donor(&atoms[nb]))
            else {
                continue;
            };
            for a in 0..n {
                if a == h || a == d || atoms[a] == "H" || !is_acceptor(&atoms[a]) {
                    continue;
                }
                if bonded_to[d].contains(&a) {
                    continue;
                }
                if pos[h].distance(pos[a]) > ha_cut {
                    continue;
                }
                if pos[d].distance(pos[a]) > da_cut {
                    continue;
                }
                out.push((h, a));
            }
        }
        out.sort_unstable();
        out
    }

    fn build(atoms: Vec<String>, pos: Vec<Vec3>) -> Molecule {
        Molecule {
            atoms,
            pos,
            bonds: vec![],
            hydrogen_bonds: vec![],
            topology: None,
        }
    }

    #[test]
    fn covalent_grid_matches_brute_force_above_threshold() {
        // 400 atoms forces the spatial-grid path (threshold is 256).
        let (atoms, pos) = fixture(400, 14.0, 0x5EED);
        let thresh = 1.2;
        let expected = covalent_reference(&atoms, &pos, thresh);

        let mut mol = build(atoms, pos);
        mol.recompute_bonds(thresh, 2.5);

        let mut got: Vec<(usize, usize)> = mol.bonds.iter().map(|&(i, j, _)| (i, j)).collect();
        got.sort_unstable();

        assert!(!expected.is_empty(), "fixture produced no bonds to compare");
        assert_eq!(got, expected);
    }

    #[test]
    fn covalent_bonds_are_not_duplicated() {
        let (atoms, pos) = fixture(400, 14.0, 0xC0FFEE);
        let mut mol = build(atoms, pos);
        mol.recompute_bonds(1.2, 2.5);

        let mut pairs: Vec<(usize, usize)> = mol.bonds.iter().map(|&(i, j, _)| (i, j)).collect();
        let total = pairs.len();
        pairs.sort_unstable();
        pairs.dedup();
        assert_eq!(total, pairs.len(), "grid emitted duplicate bonds");
    }

    #[test]
    fn hbond_grid_matches_brute_force() {
        for &(n, box_size, seed) in &[(120usize, 9.0f32, 1u64), (400, 14.0, 2), (700, 17.0, 3)] {
            let (atoms, pos) = fixture(n, box_size, seed);
            let cutoff = 2.5;

            let mut mol = build(atoms.clone(), pos.clone());
            mol.recompute_bonds(1.2, cutoff);

            let expected = hbond_reference(&atoms, &pos, &mol.bonds, cutoff);
            let mut got: Vec<(usize, usize)> =
                mol.hydrogen_bonds.iter().map(|&(h, a, _)| (h, a)).collect();
            got.sort_unstable();

            assert_eq!(got, expected, "mismatch for n={n}");
        }
    }

    #[test]
    fn hbond_grid_finds_a_known_water_dimer_contact() {
        let atoms: Vec<String> = ["O", "H", "H", "O", "H", "H"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        let pos = vec![
            // Donor water: one O-H points straight down at the acceptor.
            Vec3::new(0.000, 0.000, 0.000),
            Vec3::new(0.000, -0.960, 0.000), // donor H, 1.94 Å from the acceptor O
            Vec3::new(0.930, 0.240, 0.000),
            // Acceptor water, 2.90 Å below the donor O.
            Vec3::new(0.000, -2.900, 0.000),
            Vec3::new(0.500, -3.400, 0.700),
            Vec3::new(-0.500, -3.400, -0.700),
        ];
        let mut mol = build(atoms, pos);
        mol.recompute_bonds(1.2, 2.5);

        assert!(
            mol.hydrogen_bonds.iter().any(|&(h, a, _)| h == 1 && a == 3),
            "expected an H···O contact into the second water, got {:?}",
            mol.hydrogen_bonds
        );
    }

    /// A dummy is a position, not an atom, and everything that counts atoms
    /// has to agree about that.
    #[test]
    fn dummies_are_recognised_however_they_are_written() {
        for spelling in ["X", "x", "Xx", "xx", " X "] {
            assert!(is_dummy(spelling), "{spelling:?} names a dummy");
        }
        for element in ["C", "H", "Xe", "Zn", "N"] {
            assert!(!is_dummy(element), "{element} is an element");
        }
        // Xe starts with an X and is a real element; getting this wrong would
        // silently drop xenon from every calculation.
        assert!(!is_dummy("Xe"));
    }

    /// Stripping keeps the atoms and their positions in step. A filter that
    /// dropped a symbol but kept its coordinates would shift every atom after
    /// it onto the wrong place -- a structure that still looks like a
    /// structure.
    #[test]
    fn stripping_dummies_keeps_atoms_and_positions_together() {
        let atoms = syms(&["Fe", "X", "C", "X", "O"]);
        let positions = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(3.0, 0.0, 0.0),
            Vec3::new(4.0, 0.0, 0.0),
        ];
        let (kept_atoms, kept_positions) = without_dummies(&atoms, &positions).unwrap();
        assert_eq!(kept_atoms, syms(&["Fe", "C", "O"]));
        assert_eq!(
            kept_positions,
            vec![
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(2.0, 0.0, 0.0),
                Vec3::new(4.0, 0.0, 0.0),
            ]
        );
        assert_eq!(dummy_count(&atoms), 2);
        assert_eq!(dummy_count(&kept_atoms), 0);
    }

    #[test]
    fn dummy_filter_rejects_malformed_empty_and_nonfinite_inputs() {
        let atoms = syms(&["H", "X"]);
        let error = without_dummies(&atoms, &[Vec3::ZERO]).unwrap_err();
        assert!(error.contains("length mismatch"), "{error}");

        let all_dummy = syms(&["X", "Xx"]);
        let error = without_dummies(&all_dummy, &[Vec3::ZERO, Vec3::ONE]).unwrap_err();
        assert!(error.contains("no real atoms"), "{error}");

        let mut nonfinite = vec![Vec3::ZERO, Vec3::ONE];
        nonfinite[1].x = f32::NAN;
        let error = without_dummies(&atoms, &nonfinite).unwrap_err();
        assert!(error.contains("non-finite"), "{error}");
    }
}
