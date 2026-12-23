//! Crown ethers with a closed O–CH2–CH2 backbone and explicit hydrogens.
//! Each independent copy has its own topology. A guest sits in the cavity
//! without adding covalent bonds or assigning a charge to the system.
use super::{coordination::Placement, topology::Topology};
use crate::molecule::{is_dummy, Molecule};
use bevy::prelude::{Quat, Vec3};

#[path = "crown_templates.rs"]
mod templates;

pub const MIN_UNITS: usize = 3;
pub const MAX_UNITS: usize = MIN_UNITS + templates::RINGS.len() - 1;
pub const MAX_COPIES: usize = 12;
pub const GUESTS: [&str; 5] = ["Li", "Na", "K", "Rb", "Cs"];

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Guest {
    None,
    Element(&'static str),
    Selected,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Plan {
    pub units: usize,
    pub copies: usize,
    pub guest: Guest,
}

impl Default for Plan {
    fn default() -> Self {
        Self {
            units: 6,
            copies: 1,
            guest: Guest::None,
        }
    }
}

impl Plan {
    pub fn name(self) -> String {
        format!("{}-crown-{}", 3 * self.units, self.units)
    }

    pub fn summary(self) -> String {
        if self.copies == 1 {
            format!("Placed {}", self.name())
        } else {
            format!("Placed {} copies of {}", self.copies, self.name())
        }
    }

    pub fn selected_centre(
        self,
        mol: &Molecule,
        selected: Option<usize>,
    ) -> Result<Option<usize>, String> {
        match self.guest {
            Guest::None => Ok(None),
            Guest::Element(symbol) if GUESTS.contains(&symbol) => Ok(None),
            Guest::Element(_) => Err("Choose a guest element from the list.".into()),
            Guest::Selected => {
                if self.copies != 1 {
                    return Err("Place one ring around the selected atom.".into());
                }
                let i = selected
                    .or((mol.atoms.len() == 1).then_some(0))
                    .filter(|&i| mol.atoms.get(i).is_some_and(|s| !is_dummy(s)))
                    .ok_or("Select an isolated guest atom in the 3D view.")?;
                if mol.bonds.iter().any(|&(a, b, _)| a == i || b == i) {
                    return Err("Choose an isolated guest atom for the crown ether.".into());
                }
                Ok(Some(i))
            }
        }
    }

    pub(super) fn place(
        self,
        mol: &mut Molecule,
        selected: Option<usize>,
    ) -> Result<Placement, String> {
        if !(MIN_UNITS..=MAX_UNITS).contains(&self.units)
            || !(1..=MAX_COPIES).contains(&self.copies)
        {
            return Err("Choose a supported crown size and number of copies.".into());
        }
        let existing = self.selected_centre(mol, selected)?;
        let backbone = templates::RINGS[self.units - MIN_UNITS];
        // Face the opening towards the default diagonal view. Use this same
        // plane for the grid so adjacent rings remain separate on screen.
        let orientation = Quat::from_rotation_arc(Vec3::Z, Vec3::ONE.normalize());
        let right = orientation * Vec3::X;
        let up = orientation * Vec3::Y;
        let mut points: Vec<_> = backbone
            .iter()
            .map(|&xyz| orientation * Vec3::from_array(xyz))
            .collect();
        let mut symbols = Vec::with_capacity(7 * self.units);
        let mut bonds = Vec::with_capacity(7 * self.units);
        let count = points.len();
        for i in 0..count {
            let next = (i + 1) % count;
            symbols.push(if i % 3 == 0 {
                "O".to_owned()
            } else {
                "C".to_owned()
            });
            bonds.push((i, next, 1));
            if i % 3 == 0 {
                continue;
            }
            // Symmetric tetrahedral CH2 pair about the external bisector.
            let p = points[i];
            let u = (points[i - 1] - p).normalize();
            let v = (points[next] - p).normalize();
            let bisector = -(u + v).normalize() / 3.0_f32.sqrt();
            let normal = u.cross(v).normalize() * (2.0_f32 / 3.0).sqrt();
            for direction in [bisector + normal, bisector - normal] {
                bonds.push((i, points.len(), 1));
                points.push(p + 1.09 * direction);
            }
        }
        symbols.resize(points.len(), "H".into());

        let mut topology = Topology::from_molecule(mol);
        let first = mol.atoms.len();
        let radius = points.iter().map(|p| p.length()).fold(0., f32::max);
        let pitch = 2. * radius + 3.0;
        let columns = (self.copies as f32).sqrt().ceil() as usize;
        let rows = self.copies.div_ceil(columns);
        let origin = if let Some(i) = existing {
            if points.iter().any(|p| {
                mol.pos
                    .iter()
                    .enumerate()
                    .any(|(j, q)| j != i && (mol.pos[i] + *p).distance(*q) < 1.5)
            }) {
                return Err(
                    "The ring would overlap nearby atoms. Choose a guest with more space.".into(),
                );
            }
            mol.pos[i]
        } else if mol.pos.is_empty() {
            right * (-0.5 * (columns - 1) as f32 * pitch)
        } else {
            // Add free hosts beside the existing molecule without moving it.
            let edge = mol
                .pos
                .iter()
                .map(|p| p.dot(right))
                .fold(f32::NEG_INFINITY, f32::max);
            right * (edge + radius + 3.)
        };
        for index in 0..self.copies {
            let row = index / columns;
            let col = index % columns;
            let centre =
                origin + pitch * (col as f32 * right + (0.5 * (rows - 1) as f32 - row as f32) * up);
            if let Guest::Element(symbol) = self.guest {
                mol.atoms.push(symbol.into());
                mol.pos.push(centre);
            }
            let start = mol.atoms.len();
            mol.atoms.extend_from_slice(&symbols);
            mol.pos.extend(points.iter().map(|&p| centre + p));
            topology.bonds.extend(
                bonds
                    .iter()
                    .map(|&(a, b, order)| (start + a, start + b, order)),
            );
        }
        topology.append_atoms(&mol.atoms[first..], None);
        mol.topology = Some(topology);
        Ok(Placement {
            centre: existing.unwrap_or(first),
            first_site: None,
        })
    }
}
