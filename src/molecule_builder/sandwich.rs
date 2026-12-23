//! Idealised sandwich and piano-stool templates. The metal binds the
//! carbons of the chosen ring directly. Only fillable legs are X atoms.
use super::{coordination::SITE, topology::Topology};
use crate::molecule::Molecule;
use bevy::prelude::{Quat, Vec3};
use std::f32::consts::{PI, TAU};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Group {
    Cp,
    CpStar,
    Benzene,
    Indenyl,
    Fluorenyl,
    Mesitylene,
    Cymene,
    Hexamethylbenzene,
    Cycloheptatrienyl,
    Cyclooctatetraenyl,
    Acene(u8),
    Legs(u8),
}

use Group::*;

/// One catalogue for both faces. Acene(n) has n linearly fused rings.
pub(crate) const GROUPS: &[(Group, &str)] = &[
    (Cp, "Cp (cyclopentadienyl)"),
    (CpStar, "Cp* (pentamethylcyclopentadienyl)"),
    (Benzene, "Benzene"),
    (Legs(1), "Dummy (X)"),
    (Legs(2), "Dummy (X2)"),
    (Legs(3), "Dummy (X3)"),
    (Legs(4), "Dummy (X4)"),
    (Acene(2), "Naphthalene"),
    (Acene(3), "Anthracene"),
    (Acene(4), "Tetracene"),
    (Acene(5), "Pentacene"),
    (Acene(6), "Hexacene"),
    (Indenyl, "Indenyl"),
    (Fluorenyl, "Fluorenyl"),
    (Mesitylene, "Mesitylene"),
    (Cymene, "p-Cymene"),
    (Hexamethylbenzene, "Hexamethylbenzene"),
    (Cycloheptatrienyl, "Cycloheptatrienyl"),
    (Cyclooctatetraenyl, "Cyclooctatetraenyl (COT)"),
];

impl Group {
    pub fn label(self) -> &'static str {
        GROUPS.iter().find(|(group, _)| *group == self).unwrap().1
    }

    fn contacts(self) -> usize {
        match self {
            Cp | CpStar | Indenyl | Fluorenyl => 5,
            Cycloheptatrienyl => 7,
            Cyclooctatetraenyl => 8,
            Legs(n) => usize::from(n),
            _ => 6,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Face {
    pub group: Group,
    /// Metal to ring centre or metal to each X, in Å.
    pub distance: f32,
    /// One-based position of the coordinated ring along an acene.
    pub ring: u8,
}

impl Face {
    pub fn new(group: Group) -> Self {
        let distance = match group {
            Legs(_) => 2.0,
            Cp | CpStar | Indenyl | Fluorenyl => 1.65,
            Cyclooctatetraenyl => 1.9,
            _ => 1.7,
        };
        let ring = match group {
            // For an even acene choose the central ring that extends
            // the longer end to the left, away from the editor panel.
            Acene(n) => n / 2 + 1,
            _ => 1,
        };
        Self {
            group,
            distance,
            ring,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Plan {
    pub upper: Face,
    pub bottom: Face,
    pub twist: f32,
}

impl Default for Plan {
    fn default() -> Self {
        Self {
            upper: Face::new(Cp),
            bottom: Face::new(Cp),
            twist: 0.0,
        }
    }
}

impl Plan {
    pub fn validate(self) -> Result<(), String> {
        if !self.twist.is_finite() {
            return Err("Choose a finite twist angle.".into());
        }
        for face in [self.upper, self.bottom] {
            if !GROUPS.iter().any(|&(group, _)| group == face.group) {
                return Err("Choose a ring or one to four legs.".into());
            }
            if !(0.1..=15.0).contains(&face.distance) {
                return Err("Choose a distance between 0.1 and 15 Å.".into());
            }
            if let Acene(count) = face.group {
                if !(1..=count).contains(&face.ring) {
                    return Err("Choose a binding ring within the acene.".into());
                }
            }
        }
        Ok(())
    }

    pub fn summary(self) -> String {
        match (self.upper.group, self.bottom.group) {
            (Legs(a), Legs(b)) => format!("Placed {} open sites", a + b),
            (Legs(n), _) | (_, Legs(n)) => format!(
                "Placed half-sandwich with {n} open site{}",
                if n == 1 { "" } else { "s" }
            ),
            _ => "Placed sandwich complex".into(),
        }
    }

    pub(super) fn append(
        self,
        mol: &mut Molecule,
        topology: &mut Topology,
        centre: usize,
    ) -> Option<usize> {
        let origin = mol.pos[centre];
        let mut first_site = None;
        for (face, sign, twist) in [(self.upper, 1.0, 0.0), (self.bottom, -1.0, self.twist)] {
            // Beavyr uses +Y for up. Stagger the legs away from the default
            // sight line so the metal does not conceal one of the X sites.
            let azimuth = match face.group {
                Legs(2) => PI / 4.,
                Legs(3) => sign * PI / 6.,
                _ => 0.,
            };
            let rotation = Quat::from_rotation_x(-PI / 2.)
                * Quat::from_rotation_z(azimuth + twist.to_radians());
            let first = mol.atoms.len();
            let n = face.group.contacts();
            if matches!(face.group, Legs(_)) {
                first_site.get_or_insert(first);
                // Equal azimuths on a cone. X is axial, X2 and X3 give
                // right angles between legs, and X4 makes a square base.
                let z = 1.0 / (n as f32).sqrt();
                let radius = (1.0 - z * z).sqrt();
                for i in 0..n {
                    let (s, c) = (TAU * i as f32 / n as f32).sin_cos();
                    let direction = Vec3::new(radius * c, radius * s, sign * z);
                    mol.atoms.push("X".into());
                    mol.pos.push(origin + rotation * direction * face.distance);
                }
                topology.append_atoms(&mol.atoms[first..], None);
                for site in &mut topology.atoms[first..] {
                    site.name = SITE.into();
                }
            } else {
                let ligand = Ring::build(face);
                for (symbol, p) in ligand.atoms {
                    mol.atoms.push(symbol.into());
                    let local = Vec3::new(p.x, p.y, sign * (face.distance + p.z));
                    mol.pos.push(origin + rotation * local);
                }
                topology.append_atoms(&mol.atoms[first..], None);
                topology.bonds.extend(
                    ligand
                        .bonds
                        .into_iter()
                        .map(|(i, j, order)| (first + i, first + j, order)),
                );
            }
            topology
                .bonds
                .extend((first..first + n).map(|i| (centre, i, 0)));
        }
        first_site
    }
}

/// Local xy plane, with the coordinated carbons first in cyclic order.
#[derive(Default)]
struct Ring {
    atoms: Vec<(&'static str, Vec3)>,
    bonds: Vec<(usize, usize, u8)>,
}

impl Ring {
    fn build(face: Face) -> Self {
        let n = face.group.contacts();
        let edge = if n == 5 { 1.43 } else { 1.40 };
        let radius = edge / (2.0 * (PI / n as f32).sin());
        let mut ring = Ring::default();
        for i in 0..n {
            let (s, c) = (TAU * (i as f32 - 0.5) / n as f32).sin_cos();
            ring.atoms.push(("C", Vec3::new(c, s, 0.) * radius));
            ring.bonds.push((i, (i + 1) % n, 4));
        }
        match face.group {
            Acene(count) => {
                ring.fuse(0, 1, count - face.ring);
                ring.fuse(3, 4, face.ring - 1);
            }
            Indenyl => ring.fuse(0, 1, 1),
            Fluorenyl => {
                ring.fuse(0, 1, 1);
                ring.fuse(2, 3, 1);
            }
            _ => {}
        }
        // A shared fusion carbon already has three neighbours. Each
        // peripheral carbon gets one substituent on its outer bisector.
        let mut neighbours = vec![Vec::new(); ring.atoms.len()];
        for &(a, b, _) in &ring.bonds {
            neighbours[a].push(b);
            neighbours[b].push(a);
        }
        for (i, adjacent) in neighbours.iter().enumerate() {
            let &[a, b] = adjacent.as_slice() else {
                continue;
            };
            let u = (2.0 * ring.atoms[i].1 - ring.atoms[a].1 - ring.atoms[b].1).normalize();
            match face.group {
                CpStar | Hexamethylbenzene => ring.methyl(i, u),
                Mesitylene if i % 2 == 0 => ring.methyl(i, u),
                Cymene if i == 0 => ring.methyl(i, u),
                Cymene if i == 3 => {
                    // Put both methyl groups on the outer face. A small
                    // tilt keeps the methine H clear of a second cymene
                    // even with the two arenes eclipsed.
                    let (s, c) = 10_f32.to_radians().sin_cos();
                    let axis = u * c + Vec3::Z * s;
                    let j = ring.attach(i, "C", axis * 1.51);
                    for (k, v) in Self::tetrahedral(axis, -Vec3::Z).into_iter().enumerate() {
                        if k == 0 {
                            ring.attach(j, "H", v * 1.09);
                        } else {
                            ring.methyl(j, v);
                        }
                    }
                }
                _ => {
                    ring.attach(i, "H", u * 1.08);
                }
            }
        }
        ring
    }

    /// Grow along the outer normal of a counterclockwise edge. Each
    /// additional hexagon shares the old edge and adds four carbons.
    fn fuse(&mut self, mut a: usize, mut b: usize, count: u8) {
        for _ in 0..count {
            let edge = self.atoms[b].1 - self.atoms[a].1;
            let first = self.atoms.len();
            let mut last = a;
            for step in -2..=1 {
                let v = Quat::from_rotation_z(step as f32 * PI / 3.) * edge;
                let next = self.atoms.len();
                self.atoms.push(("C", self.atoms[last].1 + v));
                self.bonds.push((last, next, 4));
                last = next;
            }
            self.bonds.push((last, b, 4));
            (a, b) = (first + 1, first + 2);
        }
    }

    fn attach(&mut self, parent: usize, element: &'static str, offset: Vec3) -> usize {
        let i = self.atoms.len();
        self.atoms.push((element, self.atoms[parent].1 + offset));
        self.bonds.push((parent, i, 1));
        i
    }

    fn tetrahedral(axis: Vec3, reference: Vec3) -> [Vec3; 3] {
        let side = axis.cross(reference).normalize();
        let outward = side.cross(axis);
        [0., TAU / 3., -TAU / 3.].map(|angle| {
            let (s, c) = angle.sin_cos();
            (axis + 8.0_f32.sqrt() * (outward * c + side * s)) / 3.
        })
    }

    fn methyl(&mut self, parent: usize, direction: Vec3) {
        let carbon = self.attach(parent, "C", direction * 1.51);
        for h in Self::tetrahedral(direction, Vec3::Z) {
            self.attach(carbon, "H", h * 1.09);
        }
    }
}
