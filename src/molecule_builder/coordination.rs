//! Idealized coordination skeletons and donor-first ligand geometries.
//! A vacant site is an X with an explicit edge to its centre. A ring
//! centroid or an imported dummy is never implicitly a vacancy.
use super::{attach, topology::Topology};
use crate::molecule::{atomic_number, is_dummy, parse_xyz_angstrom, Molecule};
use bevy::prelude::{Quat, Vec3};

pub(super) const SITE: &str = "Coordination site";

#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub(crate) enum Shape {
    #[default]
    Octahedral,
    SquarePlanar,
    Tetrahedral,
    TrigonalBipyramidal,
    SquarePyramidal,
    TrigonalPlanar,
    Linear,
}

impl Shape {
    pub const ALL: [Shape; 7] = [
        Self::Octahedral,
        Self::SquarePlanar,
        Self::Tetrahedral,
        Self::TrigonalBipyramidal,
        Self::SquarePyramidal,
        Self::TrigonalPlanar,
        Self::Linear,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Self::Octahedral => "Octahedral",
            Self::SquarePlanar => "Square planar",
            Self::Tetrahedral => "Tetrahedral",
            Self::TrigonalBipyramidal => "Trigonal bipyramidal",
            Self::SquarePyramidal => "Square pyramidal",
            Self::TrigonalPlanar => "Trigonal planar",
            Self::Linear => "Linear",
        }
    }

    fn directions(self) -> Vec<Vec3> {
        let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
        let t = (3.0_f32.sqrt() / 2.0) * y;
        let trigonal = [x, -0.5 * x + t, -0.5 * x - t];
        match self {
            Self::Octahedral => vec![x, y, z, -x, -y, -z],
            Self::SquarePlanar => vec![x, y, -x, -y],
            Self::Tetrahedral => [x+y+z, x-y-z, -x+y-z, -x-y+z].map(Vec3::normalize).to_vec(),
            Self::TrigonalBipyramidal => [trigonal.as_slice(), &[z, -z]].concat(),
            Self::SquarePyramidal => vec![x, y, -x, -y, z],
            Self::TrigonalPlanar => trigonal.to_vec(),
            Self::Linear => vec![x, -x],
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) enum Geometry {
    Standard(Shape),
    Chelate(super::chelate::Plan),
    MixedChelates,
    Sandwich(super::sandwich::Plan),
    Crown(super::crown::Plan),
}

impl Geometry {
    pub fn chelate(self) -> Option<super::chelate::Plan> {
        match self {
            Self::Chelate(plan) => Some(plan),
            _ => None,
        }
    }
}

#[derive(Clone)]
pub(crate) struct Template {
    pub geometry: Geometry,
    pub centre: String,
    pub length: f32,
}

impl Default for Template {
    fn default() -> Self {
        Self {
            geometry: Geometry::Standard(Shape::default()),
            centre: "Fe".into(),
            length: 2.0,
        }
    }
}

pub(crate) fn is_site(mol: &Molecule, index: usize) -> bool {
    mol.atoms.get(index).is_some_and(|s| is_dummy(s))
        && mol.topology.as_ref().and_then(|t| t.atoms.get(index)).is_some_and(|a| a.name == SITE)
}

/// Pairs of (centre, site). Original topology indices remain stable when
/// donors replace sites, even when new atoms are appended to a ligand.
pub(super) fn vacancies(mol: &Molecule) -> Vec<(usize, usize)> {
    let Some(t) = &mol.topology else { return Vec::new() };
    t.bonds.iter().filter_map(|&(a, b, _)| {
        if is_site(mol, b) { Some((a, b)) }
        else if is_site(mol, a) { Some((b, a)) }
        else { None }
    }).collect()
}

pub(crate) struct Placement {
    pub centre: usize,
    /// Complete sandwiches and crown ethers have no placeholder atoms.
    pub first_site: Option<usize>,
}

/// Reuse an isolated atom, or count its existing single neighbour as the
/// first ligand and align the shell to that bond.
pub(crate) fn place(
    mol: &mut Molecule,
    selected: Option<usize>,
    template: &Template,
) -> Result<Placement, String> {
    if let Geometry::Crown(plan) = template.geometry {
        return plan.place(mol, selected);
    } else if let Geometry::Sandwich(plan) = template.geometry {
        plan.validate()?;
    } else if !template.length.is_finite() || !(0.1..=15.0).contains(&template.length) {
        return Err("Choose a centre-to-site distance between 0.1 and 15 Å.".into());
    }
    let mut topology = Topology::from_molecule(mol);
    let centre = if mol.atoms.is_empty() {
        if atomic_number(&template.centre).is_none() {
            return Err("Choose a centre element.".into());
        }
        mol.atoms.push(template.centre.clone());
        mol.pos.push(Vec3::ZERO);
        topology.append_atoms(&mol.atoms, None);
        0
    } else {
        selected
            .or((mol.atoms.len() == 1).then_some(0))
            .filter(|&i| i < mol.atoms.len() && !is_dummy(&mol.atoms[i]))
            .ok_or("Select a centre atom in the 3D view.")?
    };
    let mut neighbours = topology.bonds.iter().filter_map(|&(a, b, _)| {
        if a == centre {
            Some(b)
        } else if b == centre {
            Some(a)
        } else {
            None
        }
    });
    let shape = match template.geometry {
        Geometry::Standard(shape) => shape,
        Geometry::Chelate(_) => Shape::Octahedral,
        Geometry::MixedChelates => {
            if neighbours.next().is_some() {
                return Err("Choose an isolated centre for mixed chelates.".into());
            }
            Shape::Octahedral
        }
        Geometry::Crown(_) => unreachable!("crown placement does not require a centre"),
        Geometry::Sandwich(plan) => {
            if neighbours.next().is_some() {
                return Err("Choose an isolated centre for a sandwich complex.".into());
            }
            let first_site = plan.append(mol, &mut topology, centre);
            mol.topology = Some(topology);
            return Ok(Placement { centre, first_site });
        }
    };
    let axes = shape.directions();
    let origin = mol.pos[centre];
    let (rotation, occupied) = if let Some(i) = neighbours.next() {
        if neighbours.next().is_some() || is_site(mol, i) {
            return Err("Choose an isolated centre or one with a single attached ligand.".into());
        }
        let axis = (mol.pos[i] - origin)
            .try_normalize()
            .ok_or("The existing bond has zero length.")?;
        (Quat::from_rotation_arc(axes[0], axis), 1)
    } else {
        // The default camera looks roughly along the body diagonal. Only
        // tetrahedral sites have an axis pointing straight at that camera.
        let rotation = if shape == Shape::Tetrahedral {
            Quat::from_rotation_arc(Vec3::Z, Vec3::ONE.normalize())
        } else {
            Quat::IDENTITY
        };
        (rotation, 0)
    };
    let first = mol.atoms.len();
    for axis in axes.into_iter().skip(occupied) {
        topology.bonds.push((centre, mol.atoms.len(), 0));
        mol.atoms.push("X".into());
        mol.pos.push(origin + rotation * axis * template.length);
    }
    topology.append_atoms(&mol.atoms[first..], None);
    for a in &mut topology.atoms[first..] {
        a.name = SITE.into();
    }
    mol.topology = Some(topology);
    Ok(Placement {
        centre,
        first_site: Some(first),
    })
}

// The donor is at the origin and binds towards -Z. Bond orders describe
// internal connectivity only. No oxidation state, spin or charge is assumed.
pub(super) struct Ligand {
    pub name: &'static str,
    pub description: &'static str,
    pub xyz: &'static str,
    pub bonds: &'static [(usize, usize, u8)],
}

pub(super) const LIGANDS: &[Ligand] = &[
    Ligand {
        name: "CO", description: "Carbonyl, C-bound",
        xyz: "C 0 0 0\nO 0 0 1.14",
        bonds: &[(0,1,3)],
    },
    Ligand {
        name: "CN", description: "Cyanide, C-bound",
        xyz: "C 0 0 0\nN 0 0 1.16",
        bonds: &[(0,1,3)],
    },
    Ligand {
        name: "NH3", description: "Ammine, N-bound",
        xyz: "N 0 0 0\nH 0.94 0 0.38\nH -0.47 0.814 0.38\nH -0.47 -0.814 0.38",
        bonds: &[(0,1,1),(0,2,1),(0,3,1)],
    },
    Ligand {
        name: "H2O", description: "Aqua, O-bound",
        xyz: "O 0 0 0\nH 0.757 0 0.586\nH -0.757 0 0.586",
        bonds: &[(0,1,1),(0,2,1)],
    },
    Ligand {
        name: "PH3", description: "Phosphine, P-bound",
        xyz: "P 0 0 0\nH 1.19 0 0.77\nH -0.595 1.031 0.77\nH -0.595 -1.031 0.77",
        bonds: &[(0,1,1),(0,2,1),(0,3,1)],
    },
    Ligand {
        name: "N2", description: "Dinitrogen, end-on",
        xyz: "N 0 0 0\nN 0 0 1.10",
        bonds: &[(0,1,3)],
    },
    Ligand {
        name: "MeCN", description: "Acetonitrile, N-bound",
        xyz: "N 0 0 0\nC 0 0 1.16\nC 0 0 2.62\nH 1.028 0 2.983\nH -0.514 0.890 2.983\nH -0.514 -0.890 2.983",
        bonds: &[(0,1,3),(1,2,1),(2,3,1),(2,4,1),(2,5,1)],
    },
    Ligand {
        name: "Pyridine", description: "Pyridine, N-bound",
        xyz: "N 0 0 0\nC 1.165 0 0.67\nC 1.203 0 2.067\nC 0 0 2.762\nC -1.203 0 2.067\nC -1.165 0 0.67\nH 2.1 0 0.13\nH 2.138 0 2.607\nH 0 0 3.842\nH -2.138 0 2.607\nH -2.1 0 0.13",
        bonds: &[(0,1,4),(1,2,4),(2,3,4),(3,4,4),(4,5,4),(5,0,4),(1,6,1),(2,7,1),(3,8,1),(4,9,1),(5,10,1)],
    },
    Ligand {
        name: "NO", description: "Linear nitrosyl, N-bound",
        xyz: "N 0 0 0\nO 0 0 1.15",
        bonds: &[(0,1,0)],
    },
    Ligand {
        name: "NC", description: "Cyanide, N-bound",
        xyz: "N 0 0 0\nC 0 0 1.16",
        bonds: &[(0,1,3)],
    },
    Ligand {
        name: "NCS", description: "Thiocyanate, N-bound",
        xyz: "N 0 0 0\nC 0 0 1.16\nS 0 0 2.79",
        bonds: &[(0,1,3),(1,2,1)],
    },
    Ligand {
        name: "SCN", description: "Thiocyanate, S-bound",
        xyz: "S 0 0 0\nC 1.58 0 0.42\nN 2.70 0 0.72",
        bonds: &[(0,1,1),(1,2,3)],
    },
];

pub(super) fn ligand(name: &str) -> Option<&'static Ligand> {
    let name = name.strip_prefix("Ligand: ")?;
    LIGANDS.iter().find(|l| l.name == name)
}

/// Fill one or more vacant sites on one centre in place. The caller handles
/// history, rebuilding displayed bonds and opening the placement controls.
pub(super) fn fill(
    mol: &mut Molecule,
    centre: usize,
    sites: &[usize],
    xyz: &str,
    known: Option<&Ligand>,
) -> Result<Vec<usize>, String> {
    let vacant = vacancies(mol);
    if sites.is_empty() || sites.iter().any(|&i| !vacant.contains(&(centre, i))) {
        return Err("Select an open coordination site.".into());
    }
    let (_, symbols, coords) = parse_xyz_angstrom(xyz);
    let local: Vec<Vec3> = coords.into_iter()
        .map(|p| Vec3::new(p[0] as f32, p[1] as f32, p[2] as f32)).collect();
    if symbols.is_empty() || (symbols.len() == 1 && is_dummy(&symbols[0])) || !local.iter().all(|p| p.is_finite()) {
        return Err("Choose an atom or a ligand to fill the site.".into());
    }
    let (open, bonds) = if let Some(ligand) = known {
        (-Vec3::Z, ligand.bonds.to_vec())
    } else {
        let rest: Vec<_> = symbols[1..].iter().map(String::as_str).collect();
        let open = attach::fragment_open_valence(&local, &symbols[0], &rest);
        let mut fragment = Molecule::empty();
        fragment.atoms = symbols.clone();
        fragment.pos = local.clone();
        fragment.recompute_bonds(1.3, 3.0);
        (open, fragment.bonds.iter().map(|&(a, b, _)| (a, b, 0)).collect())
    };

    if sites.iter().any(|&i| (mol.pos[i]-mol.pos[centre]).try_normalize().is_none()) {
        return Err("The selected site has zero distance to its centre.".into());
    }
    let mut topology = Topology::from_molecule(mol);
    let mut moving = Vec::new();
    for &site in sites {
        let origin = mol.pos[site];
        let axis = (origin - mol.pos[centre]).normalize();
        // Rigid rotations about the chosen axis preserve the donor location
        // and all previously placed atoms, including any other vacancies.
        let mut placed = attach::place_fragment(&local, open, origin, axis, 0.0);
        if local.len() > 1 {
            let score = |trial: &[Vec3]| attach::clearance_against(&trial[1..], &mol.pos, &[site, centre]);
            let mut best = score(&placed);
            for step in 1..12 {
                let trial = attach::place_fragment(&local, open, origin, axis, step as f32 * 30.0);
                let clearance = score(&trial);
                if clearance > best + 1e-5 {
                    best = clearance;
                    placed = trial;
                }
            }
        }
        let first = mol.atoms.len();
        mol.atoms[site] = symbols[0].clone();
        topology.elements[site] = symbols[0].clone();
        topology.atoms[site].name.clear();
        topology.atoms[site].charge = None;
        mol.atoms.extend_from_slice(&symbols[1..]);
        mol.pos.extend_from_slice(&placed[1..]);
        topology.append_atoms(&symbols[1..], None);
        let index = |i| if i == 0 { site } else { first + i - 1 };
        topology.bonds.extend(bonds.iter().map(|&(a, b, order)| (index(a), index(b), order)));
        moving.push(site);
        moving.extend(first..mol.atoms.len());
    }
    mol.topology = Some(topology);
    Ok(moving)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::molecule::without_dummies;

    fn skeleton(shape: Shape) -> Molecule {
        let mut mol = Molecule::empty();
        let template = Template { geometry: Geometry::Standard(shape), ..Default::default() };
        assert_eq!(place(&mut mol, None, &template).unwrap().first_site, Some(1));
        mol.recompute_bonds(1.3, 3.0);
        mol
    }

    #[test]
    fn ideal_shells_have_exact_distances_angles_and_only_radial_edges() {
        for (shape, degree, opposite, right, trigonal) in [
            (Shape::Octahedral, 6, 3, 12, 0),
            (Shape::SquarePlanar, 4, 2, 4, 0),
            (Shape::Tetrahedral, 4, 0, 0, 0),
            (Shape::TrigonalBipyramidal, 5, 1, 6, 3),
            (Shape::SquarePyramidal, 5, 2, 8, 0),
            (Shape::TrigonalPlanar, 3, 0, 0, 3),
            (Shape::Linear, 2, 1, 0, 0),
        ] {
            let mol = skeleton(shape);
            assert_eq!(mol.atoms.len(), degree + 1);
            assert_eq!(mol.bonds.len(), degree);
            assert_eq!(vacancies(&mol).len(), degree);
            assert_eq!(without_dummies(&mol.atoms, &mol.pos).unwrap().0, ["Fe"]);
            let mut dots = vec![];
            for (i, &v) in mol.pos.iter().enumerate().skip(1) {
                assert!((v.length() - 2.).abs() < 1e-5);
                assert!(mol.bonds.iter().any(|&(a, b, _)| a == 0 && b == i));
                dots.extend(mol.pos[1..i].iter().map(|u| v.dot(*u)/4.));
            }
            let count = |d: f32| dots.iter().filter(|&&t| (t-d).abs() < 1e-5).count();
            assert_eq!(count(-1.), opposite, "{shape:?}");
            assert_eq!(count(0.), right, "{shape:?}");
            assert_eq!(count(-0.5), trigonal, "{shape:?}");
            assert_eq!(count(-1./3.), if shape == Shape::Tetrahedral { 6 } else { 0 });
        }
    }

    #[test]
    fn existing_bond_sets_the_axis_without_moving_the_host_or_overfilling() {
        let mut mol = Molecule::from_xyz("Cl 4 5 6\nPt 4 7.3 6");
        let before = mol.pos.clone();
        let template = Template { geometry: Geometry::Standard(Shape::SquarePlanar), length: 2.3, ..Default::default() };
        place(&mut mol, Some(1), &template).unwrap();
        assert_eq!(&mol.pos[..2], &before);
        assert_eq!(vacancies(&mol), [(1,2),(1,3),(1,4)]);
        assert!(mol.pos[3].distance(Vec3::new(4.,9.6,6.)) < 1e-5);
        assert!(place(&mut mol, Some(1), &template).is_err());
        assert_eq!(mol.atoms.len(), 5);
        fill(&mut mol, 1, &[2,3,4], "Cl 0 0 0", None).unwrap();
        mol.recompute_bonds(1.3,3.);
        assert_eq!(mol.atoms, ["Cl","Pt","Cl","Cl","Cl"]);
        assert_eq!(mol.bonds.len(), 4);
        assert!(mol.bonds.iter().all(|&(_,_,length)| (length-2.3).abs() < 1e-5));
    }

    #[test]
    fn every_ligand_binds_through_its_donor_and_remains_rigid() {
        for l in LIGANDS {
            let mut mol = skeleton(Shape::Octahedral);
            let before = mol.pos.clone();
            let (_, symbols, coords) = parse_xyz_angstrom(l.xyz);
            let moving = fill(&mut mol,0,&[4],l.xyz,Some(l)).unwrap();
            mol.recompute_bonds(1.3,3.);
            assert_eq!(moving.len(), symbols.len(), "{}", l.name);
            assert_eq!(&mol.pos[..7], &before);
            assert_eq!(mol.atoms[4], symbols[0]);
            assert_eq!(vacancies(&mol).len(), 5);
            assert!(mol.topology.as_ref().unwrap().valid_for(&mol.atoms));
            assert_eq!(mol.bonds.len(), 6+l.bonds.len());
            for (i, &a) in moving.iter().enumerate() {
                let v = mol.pos[a]-mol.pos[4];
                assert!((v.dot(mol.pos[4].normalize())-coords[i][2] as f32).abs()<1e-5, "{}", l.name);
                for (j,&b) in moving[..i].iter().enumerate() {
                    let d = (0..3).map(|k| (coords[i][k]-coords[j][k]).powi(2)).sum::<f64>().sqrt();
                    assert!((mol.pos[a].distance(mol.pos[b])-d as f32).abs()<1e-5);
                }
            }
        }
    }

    #[test]
    fn an_ordinary_dummy_is_never_a_fill_target() {
        let mut mol = Molecule::from_xyz("Fe 0 0 0\nX 2 0 0");
        mol.bonds = vec![(0,1,2.)];
        mol.topology = Some(Topology::from_molecule(&mol));
        assert!(vacancies(&mol).is_empty());
        assert!(fill(&mut mol,0,&[1],"Cl 0 0 0",None).is_err());
    }
}
