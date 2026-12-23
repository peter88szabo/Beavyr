//! Octahedral chelates. The X sites identify directions, not constraints
//! stretching an organic ring into an ideal 90-degree bite angle.
use super::{coordination, selection::Selection};
use crate::molecule::Molecule;
use bevy::prelude::{Mat3, Vec3};

#[path = "chelate_templates.rs"]
mod templates;
pub(crate) use templates::LIGANDS;

#[path = "mixed_chelate.rs"]
mod mixed;
pub(crate) use mixed::Mixed;

/// Warn about gross overlaps between distinct rigid templates. This is a
/// display threshold in Å and never a constraint on site selection.
pub(crate) const SHORT_CONTACT: f32 = 1.5;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Binding {
    Cis,
    Mer,
    Fac,
    Square,
}

impl Binding {
    pub fn donors(self) -> usize {
        match self {
            Self::Cis => 2,
            Self::Mer | Self::Fac => 3,
            Self::Square => 4,
        }
    }

    pub fn instruction(self) -> &'static str {
        match self {
            Self::Cis => "Pick two adjacent X sites.",
            Self::Mer => "Pick two opposite X sites and a third site.",
            Self::Fac => "Pick three neighbouring X sites on one face.",
            Self::Square => "Pick two opposite pairs of X sites.",
        }
    }
}

pub(crate) struct Ligand {
    pub code: &'static str,
    pub name: &'static str,
    pub binding: Binding,
    // The first binding.donors() entries replace the selected X atoms.
    pub atoms: &'static [(&'static str, [f32; 3], i8)],
    pub bonds: &'static [(usize, usize, u8)],
}

#[derive(Clone, Copy)]
pub(crate) struct DonorEnds {
    pub names: [&'static str; 2],
    pub labels: [&'static str; 2],
}

impl Ligand {
    /// Ordered as in the template. Two N donors can belong to distinct rings.
    /// An arbitrary resonance form of acac does not distinguish its O ends.
    pub fn donor_ends(&self) -> Option<DonorEnds> {
        if self.binding != Binding::Cis {
            return None;
        }
        let atoms = [self.atoms[0].0, self.atoms[1].0];
        match self.code {
            "pzpy" => Some(DonorEnds {
                names: ["pyridine N", "pyrazole N"],
                labels: ["Py-N", "Pz-N"],
            }),
            "impy" => Some(DonorEnds {
                names: ["pyridine N", "imidazole N"],
                labels: ["Py-N", "Im-N"],
            }),
            _ if atoms[0] != atoms[1] => Some(DonorEnds {
                names: atoms,
                labels: atoms,
            }),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Helicity {
    Delta,
    Lambda,
}

impl Helicity {
    pub fn symbol(self) -> &'static str {
        match self {
            Self::Delta => "Δ",
            Self::Lambda => "Λ",
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Plan {
    pub ligand: &'static Ligand,
    /// Bis bidentates are placed together. Manual tridentates are sequential.
    pub copies: usize,
    pub helicity: Helicity,
    /// Swap the two ends of each asymmetric chelate independently of helicity.
    pub reversed: [bool; 3],
    /// Set when the user starts picking on the template.
    pub pick_sites: bool,
}

impl Default for Plan {
    fn default() -> Self {
        Self {
            ligand: &LIGANDS[0],
            copies: 1,
            helicity: Helicity::Delta,
            reversed: [false; 3],
            pick_sites: false,
        }
    }
}

impl Plan {
    pub fn is_bis_bidentate(self) -> bool {
        self.copies == 2 && self.ligand.binding == Binding::Cis
    }

    pub fn is_tris(self) -> bool {
        self.copies == 3 && self.ligand.binding == Binding::Cis
    }

    pub fn required_picks(self) -> usize {
        if self.is_bis_bidentate() {
            4
        } else if self.pick_sites {
            self.ligand.binding.donors()
        } else {
            0
        }
    }
}

#[derive(Clone)]
pub(crate) enum Picking {
    Repeated(OrderedSites),
    Mixed(Mixed),
}

impl Picking {
    pub fn centre(&self) -> usize {
        match self {
            Self::Repeated(s) => s.centre,
            Self::Mixed(s) => s.centre,
        }
    }

    pub fn automatic(&self) -> bool {
        matches!(self, Self::Repeated(s) if s.plan.required_picks() == 0)
    }

    pub fn click(&mut self, mol: &Molecule, hit: Option<usize>, selection: &Selection) {
        match self {
            Self::Repeated(s) => s.click(mol, hit, selection),
            Self::Mixed(s) => s.click(mol, hit, selection),
        }
    }

    pub fn selected_sites(&self) -> Vec<usize> {
        match self {
            Self::Repeated(s) => s.picks.clone(),
            Self::Mixed(s) => s.pairs.iter().flatten().copied().collect(),
        }
    }
}

#[derive(Clone)]
pub(crate) struct OrderedSites {
    pub centre: usize,
    pub plan: Plan,
    pub total: usize,
    pub picks: Vec<usize>,
    pub message: Option<String>,
}

impl OrderedSites {
    pub fn new(centre: usize, plan: Plan) -> Self {
        Self {
            centre,
            plan,
            total: plan.copies,
            picks: Vec::new(),
            message: None,
        }
    }

    pub fn click(&mut self, mol: &Molecule, hit: Option<usize>, selection: &Selection) {
        self.message = None;
        if !self.plan.pick_sites {
            return;
        }
        let Some(i) = hit else {
            self.picks.clear();
            return;
        };
        if selection.frozen.contains(&i) || selection.hidden.contains(&i) {
            self.message = Some("Show and unfreeze the chosen site first.".into());
            return;
        }
        if let Some(position) = self.picks.iter().position(|&s| s == i) {
            if self.plan.is_bis_bidentate() {
                // Never let a site from ligand 2 silently migrate to ligand 1.
                self.picks.truncate(position);
            } else {
                self.picks.remove(position);
            }
            return;
        }
        if self.picks.len() == self.plan.required_picks() {
            self.message = Some("All sites selected. Clear picks to start over.".into());
            return;
        }
        self.picks.push(i);
        if !Shell::new(mol, self.centre)
            .is_some_and(|s| s.accepts(self.plan, &self.picks, selection))
        {
            self.picks.pop();
            self.message = Some(format!(
                "That site does not fit. {}",
                self.plan.ligand.binding.instruction()
            ));
        }
    }
}

/// A fresh view of the remaining octahedral sites, also after loading a
/// project or undoing an edit. No reliance on consecutive atom indices.
pub(crate) struct Shell {
    pub centre: usize,
    pub sites: Vec<usize>,
    axes: Vec<Vec3>,
}

impl Shell {
    pub fn new(mol: &Molecule, centre: usize) -> Option<Self> {
        let topology = mol.topology.as_ref()?;
        let degree = topology
            .bonds
            .iter()
            .filter(|&&(a, b, _)| a == centre || b == centre)
            .count();
        if degree != 6 {
            return None;
        }
        let origin = *mol.pos.get(centre)?;
        let sites: Vec<_> = coordination::vacancies(mol)
            .into_iter()
            .filter_map(|(c, site)| (c == centre).then_some(site))
            .collect();
        if !(2..=6).contains(&sites.len()) {
            return None;
        }
        let mut axes: Vec<Vec3> = Vec::new();
        for &site in &sites {
            let axis = (*mol.pos.get(site)? - origin).try_normalize()?;
            // Allow rounding, but never silently reinterpret a distorted
            // shell or two sites on the same axis as a cis pair.
            if axes.iter().any(|a| {
                let dot = axis.dot(*a);
                dot.abs() > 0.1 && dot > -0.99
            }) {
                return None;
            }
            axes.push(axis);
        }
        Some(Self {
            centre,
            sites,
            axes,
        })
    }

    fn axis(&self, site: usize) -> Vec3 {
        self.axes[self.sites.iter().position(|&i| i == site).unwrap()]
    }

    pub fn opposite(&self, a: usize, b: usize) -> bool {
        self.axis(a).dot(self.axis(b)) < -0.99
    }

    /// Two chelate edges define an axis and a tangent (IUPAC IR-9.3.4.12).
    /// Swapping either donor order leaves the sign of their winding unchanged.
    pub fn winding(&self, first: &[usize], second: &[usize]) -> Option<Helicity> {
        let (&[a, b], &[c, d]) = (first, second) else {
            return None;
        };
        let ids = [a, b, c, d];
        if ids
            .iter()
            .enumerate()
            .any(|(i, x)| !self.sites.contains(x) || ids[..i].contains(x))
            || self.opposite(a, b)
            || self.opposite(c, d)
        {
            return None;
        }
        // A trans-bis arrangement lies in one plane and has no helical sense.
        if (self.opposite(a, c) && self.opposite(b, d))
            || (self.opposite(a, d) && self.opposite(b, c))
        {
            return None;
        }
        let [a, b, c, d] = ids.map(|s| self.axis(s));
        let axis = b - a;
        let tangent = d - c;
        let sign = axis.dot(tangent) * axis.dot((c - a).cross(tangent));
        Some(if sign > 0. {
            Helicity::Delta
        } else {
            Helicity::Lambda
        })
    }

    /// Preview only the chosen ligands. Placement can reflect each ring to
    /// improve clearance, so warn only if neither conformation of either ring
    /// resolves the contact. No molecular edits or energy model are involved.
    pub fn crowded(
        &self,
        rings: impl IntoIterator<Item = (&'static Ligand, [usize; 2], bool)>,
    ) -> bool {
        let mut previous: Vec<Vec<[Vec3; 2]>> = Vec::new();
        for (ligand, mut pair, reversed) in rings {
            if reversed {
                pair.swap(0, 1);
            }
            let frame = self.orient(Binding::Cis, &mut pair, false);
            let points: Vec<_> = ligand
                .atoms
                .iter()
                .map(|&(_, [x, y, z], _)| [frame * Vec3::new(x, y, z), frame * Vec3::new(x, y, -z)])
                .collect();
            for other in &previous {
                let overlaps = |i: usize, j: usize| {
                    points.iter().any(|a| {
                        other
                            .iter()
                            .any(|b| a[i].distance_squared(b[j]) < SHORT_CONTACT * SHORT_CONTACT)
                    })
                };
                if (0..2).all(|i| (0..2).all(|j| overlaps(i, j))) {
                    return true;
                }
            }
            previous.push(points);
        }
        false
    }

    fn groups(&self, binding: Binding) -> Vec<u8> {
        let opposites = match binding {
            Binding::Cis | Binding::Fac => 0,
            Binding::Mer => 1,
            Binding::Square => 2,
        };
        // At most six vertices, so all site sets fit in a six-bit mask.
        (1u8..1 << self.sites.len())
            .filter(|&mask| {
                if mask.count_ones() as usize != binding.donors() {
                    return false;
                }
                let mut pairs = 0;
                for (i, &v) in self.axes.iter().enumerate() {
                    if mask & (1 << i) == 0 {
                        continue;
                    }
                    for (j, &w) in self.axes[..i].iter().enumerate() {
                        if mask & (1 << j) != 0 && v.dot(w) < -0.99 {
                            pairs += 1;
                        }
                    }
                }
                pairs == opposites
            })
            .collect()
    }

    pub fn accepts(&self, plan: Plan, picks: &[usize], selection: &Selection) -> bool {
        self.arrangement(plan, picks, selection).is_some()
    }

    /// Find a complete assignment, also when validating a partial manual
    /// selection. The first ligand must leave room for every other copy.
    fn arrangement(
        &self,
        plan: Plan,
        picks: &[usize],
        selection: &Selection,
    ) -> Option<Vec<Vec<usize>>> {
        let binding = plan.ligand.binding;
        if plan.copies == 0 || plan.copies > self.sites.len() / binding.donors() {
            return None;
        }
        let mut blocked = 0u8;
        for (i, site) in self.sites.iter().enumerate() {
            if selection.hidden.contains(site) || selection.frozen.contains(site) {
                blocked |= 1 << i;
            }
        }
        if plan.is_tris() {
            if !picks.is_empty() || blocked != 0 || plan.pick_sites {
                return None;
            }
            return self.tris(plan.helicity);
        }
        // Keep the two pairs separate even while only three sites have
        // been clicked. A valid next choice must still admit a full layout.
        if picks.len() > plan.required_picks() {
            return None;
        }
        let mut picked = [0u8; 2];
        for (slot, site) in picks.iter().enumerate() {
            let i = self.sites.iter().position(|s| s == site)?;
            if (picked[0] | picked[1]) & (1 << i) != 0 {
                return None;
            }
            picked[slot / binding.donors()] |= 1 << i;
        }
        let mut groups = self.groups(binding);
        groups.retain(|mask| mask & blocked == 0);
        let sites = |mask: u8| {
            self.sites
                .iter()
                .enumerate()
                .filter_map(|(i, &site)| (mask & (1 << i) != 0).then_some(site))
                .collect::<Vec<_>>()
        };
        let mut first = groups
            .iter()
            .copied()
            .filter(|a| a & picked[0] == picked[0]);
        if plan.copies == 1 {
            return Some(vec![sites(first.next()?)]);
        }
        first.find_map(|a| {
            let &b = groups
                .iter()
                .find(|&&b| a & b == 0 && b & picked[1] == picked[1])?;
            Some(vec![sites(a), sites(b)])
        })
    }

    /// In a right-handed local frame, +x to -y, +y to -z, +z to -x
    /// form a right-handed helix around [111] (IUPAC IR-9.3.4.12).
    /// Reflecting y and z reverses the winding. The ligand conformations
    /// are reflected too, so non-planar rings give true mirror partners.
    fn tris(&self, helicity: Helicity) -> Option<Vec<Vec<usize>>> {
        let x = self.sites[0];
        let y = *self
            .sites
            .iter()
            .find(|&&i| i != x && !self.opposite(x, i))?;
        let normal = self.axis(x).cross(self.axis(y));
        let z = *self
            .sites
            .iter()
            .find(|&&i| normal.dot(self.axis(i)) > 0.95)?;
        let [a, b, c] = match helicity {
            Helicity::Delta => [x, y, z],
            Helicity::Lambda => [x, z, y],
        };
        let opposite = |i| self.sites.iter().copied().find(|&j| self.opposite(i, j));
        Some(vec![
            vec![a, opposite(b)?],
            vec![b, opposite(c)?],
            vec![c, opposite(a)?],
        ])
    }

    /// Match template donor order to the chosen geometry. For asymmetric
    /// chelates, the first pick determines which end binds to that site.
    fn orient(&self, binding: Binding, sites: &mut [usize], mirror: bool) -> Mat3 {
        let (x, y) = match binding {
            Binding::Cis => {
                let (a, b) = (self.axis(sites[0]), self.axis(sites[1]));
                (a + b, a - b)
            }
            Binding::Mer => {
                let mid = sites
                    .iter()
                    .position(|&a| !sites.iter().any(|&b| self.opposite(a, b)))
                    .unwrap();
                sites[..=mid].rotate_right(1);
                (
                    self.axis(sites[0]),
                    self.axis(sites[1]) - self.axis(sites[2]),
                )
            }
            Binding::Fac => {
                let x = self.axis(sites[0]);
                if x.cross(self.axis(sites[1])).dot(self.axis(sites[2])) < 0. {
                    sites.swap(1, 2);
                }
                (x, self.axis(sites[1]))
            }
            Binding::Square => {
                let trans = sites
                    .iter()
                    .position(|&i| self.opposite(sites[0], i))
                    .unwrap();
                if trans == 1 {
                    sites.swap(1, 2);
                } else if trans == 3 {
                    sites.swap(2, 3);
                }
                (self.axis(sites[0]), self.axis(sites[1]))
            }
        };
        let x = x.normalize();
        let z = x.cross(y).normalize();
        Mat3::from_cols(x, z.cross(x), if mirror { -z } else { z })
    }
}

/// Validate everything before mutation. Keep the existing six metal bonds
/// and stable site IDs. A multi-donor ligand cannot be adjusted as a
/// pendant fragment about a single bond.
pub(crate) fn place(
    mol: &mut Molecule,
    centre: usize,
    plan: Plan,
    picks: &[usize],
    selection: &Selection,
) -> Result<(), String> {
    let shell = Shell::new(mol, centre).ok_or("Select an octahedral centre with open X sites.")?;
    let ligand = plan.ligand;
    if picks.len() != plan.required_picks() {
        if plan.is_bis_bidentate() {
            return Err(
                "Pick four X sites in two adjacent pairs before placing both ligands.".into(),
            );
        }
        return Err(ligand.binding.instruction().into());
    }
    let mut groups = shell
        .arrangement(plan, picks, selection)
        .ok_or("Choose compatible, visible and unfrozen X sites.")?;
    if !picks.is_empty() {
        // The masks validate the geometry. Only the click order assigns donors.
        groups = picks
            .chunks_exact(ligand.binding.donors())
            .map(<[_]>::to_vec)
            .collect();
    }
    let helix = plan.is_tris().then_some(plan.helicity);
    for (copy, sites) in groups.iter_mut().enumerate() {
        shell.attach(mol, ligand, sites, plan.reversed[copy], helix);
    }
    Ok(())
}

impl Shell {
    /// Sites are validated and disjoint before attaching the first ring.
    fn attach(
        &self,
        mol: &mut Molecule,
        ligand: &Ligand,
        sites: &mut [usize],
        reversed: bool,
        helix: Option<Helicity>,
    ) {
        let centre = self.centre;
        let origin = mol.pos[centre];
        let topology = mol.topology.as_mut().unwrap();
        if ligand.binding == Binding::Cis && reversed {
            sites.swap(0, 1);
        }
        let mut frame = self.orient(ligand.binding, sites, helix == Some(Helicity::Lambda));
        // For a single or bis bidentate, prefer the ring conformation
        // with more clearance from existing ligands. The library contains
        // no fixed stereocentres. Never flip individual rings of a tris set.
        if ligand.binding == Binding::Cis && helix.is_none() {
            let mut ignore: Vec<_> = self
                .sites
                .iter()
                .copied()
                .filter(|&i| mol.atoms[i] == "X")
                .collect();
            ignore.push(centre);
            let clearance = |basis: Mat3| {
                let points: Vec<_> = ligand
                    .atoms
                    .iter()
                    .map(|&(_, p, _)| origin + basis * Vec3::from_array(p))
                    .collect();
                super::attach::clearance_against(&points, &mol.pos, &ignore)
            };
            let reflected = Mat3::from_cols(frame.x_axis, frame.y_axis, -frame.z_axis);
            if clearance(reflected) > clearance(frame) + 1e-4 {
                frame = reflected;
            }
        }
        let first = mol.atoms.len();
        let index = |i: usize| {
            if i < sites.len() {
                sites[i]
            } else {
                first + i - sites.len()
            }
        };
        for (i, &(symbol, xyz, _)) in ligand.atoms.iter().enumerate() {
            let p = origin + frame * Vec3::from_array(xyz);
            if i < sites.len() {
                let site = sites[i];
                mol.atoms[site] = symbol.into();
                mol.pos[site] = p;
                topology.elements[site] = symbol.into();
                topology.atoms[site].name.clear();
            } else {
                mol.atoms.push(symbol.into());
                mol.pos.push(p);
            }
        }
        topology.append_atoms(&mol.atoms[first..], None);
        for (i, &(_, _, charge)) in ligand.atoms.iter().enumerate() {
            topology.atoms[index(i)].charge = Some(charge);
        }
        topology.bonds.extend(
            ligand
                .bonds
                .iter()
                .map(|&(i, j, b)| (index(i), index(j), b)),
        );
    }
}
