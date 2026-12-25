//! Orienting, mirroring and flipping the molecule.
//!
//! View operations that change the coordinates rather than the camera, because that is what a
//! figure or an exported file needs: a molecule lying flat in the xy plane stays flat when the
//! file is opened somewhere else, where a camera angle does not travel.
//!
//! # Chirality
//!
//! The distinction runs through this module. [`orient`] and [`flip`] are **proper** rotations and
//! leave a chiral molecule as it was; [`mirror`] is a reflection and gives the enantiomer. A bug
//! that let an improper rotation into [`orient`] would silently swap R for S in a structure on its
//! way to a calculation, so the sign of the rotation is checked rather than assumed, and the tests
//! measure a signed volume rather than trusting it.

use bevy::prelude::Vec3;
use ndarray::Array2;

use crate::molecule::atomic_mass_amu;
use crate::normalmode::linalg_shim::{Backend, LinAlg};

/// A coordinate plane.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Plane {
    #[default]
    Xy,
    Xz,
    Yz,
}

impl Plane {
    pub const ALL: [Plane; 3] = [Plane::Xy, Plane::Xz, Plane::Yz];

    pub fn label(self) -> &'static str {
        match self {
            Self::Xy => "xy",
            Self::Xz => "xz",
            Self::Yz => "yz",
        }
    }

    /// Which axis is perpendicular to the plane: 0 for x, 1 for y, 2 for z.
    fn normal_axis(self) -> usize {
        match self {
            Self::Xy => 2,
            Self::Xz => 1,
            Self::Yz => 0,
        }
    }

    /// The two in-plane axes, longest extent first.
    fn in_plane_axes(self) -> [usize; 2] {
        match self {
            Self::Xy => [0, 1],
            Self::Xz => [0, 2],
            Self::Yz => [1, 2],
        }
    }
}

/// A coordinate axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Axis {
    #[default]
    X,
    Y,
    Z,
}

impl Axis {
    pub const ALL: [Axis; 3] = [Axis::X, Axis::Y, Axis::Z];

    pub fn label(self) -> &'static str {
        match self {
            Self::X => "x",
            Self::Y => "y",
            Self::Z => "z",
        }
    }

    fn index(self) -> usize {
        match self {
            Self::X => 0,
            Self::Y => 1,
            Self::Z => 2,
        }
    }
}

/// The mass-weighted centre of the molecule.
///
/// Mass-weighted rather than geometric, so a heavy atom is not shifted about by a crowd of
/// hydrogens -- and so the axes below are the physical principal axes, the ones a rotational
/// spectrum would refer to.
fn ensure_same_length(atoms: &[String], pos: &[Vec3]) -> Result<(), String> {
    if atoms.len() != pos.len() {
        return Err(format!(
            "Orientation input length mismatch: {} atoms but {} positions",
            atoms.len(),
            pos.len()
        ));
    }
    Ok(())
}

fn validated_mass(symbol: &str, p: &Vec3, index: usize) -> Result<f64, String> {
    if !p.is_finite() {
        return Err(format!(
            "Atom {} ('{}') has non-finite coordinates",
            index + 1,
            symbol
        ));
    }
    let mass = atomic_mass_amu(symbol).ok_or_else(|| {
        format!(
            "Unknown atomic mass for atom {} ('{}'); orientation requires known elements",
            index + 1,
            symbol
        )
    })?;
    if !mass.is_finite() || mass <= 0.0 {
        return Err(format!(
            "Atom {} ('{}') has an invalid atomic mass",
            index + 1,
            symbol
        ));
    }
    Ok(mass)
}

fn finite_positions(positions: Vec<Vec3>) -> Result<Vec<Vec3>, String> {
    if let Some(index) = positions.iter().position(|p| !p.is_finite()) {
        return Err(format!(
            "Orientation produced non-finite coordinates at atom {}",
            index + 1
        ));
    }
    Ok(positions)
}

fn centre_of_mass(atoms: &[String], pos: &[Vec3]) -> Result<Vec3, String> {
    ensure_same_length(atoms, pos)?;
    if atoms.is_empty() {
        return Ok(Vec3::ZERO);
    }

    let mut total = 0.0_f64;
    let mut weighted = [0.0_f64; 3];
    for (index, (symbol, p)) in atoms.iter().zip(pos).enumerate() {
        let mass = validated_mass(symbol, p, index)?;
        total += mass;
        weighted[0] += mass * p.x as f64;
        weighted[1] += mass * p.y as f64;
        weighted[2] += mass * p.z as f64;
    }
    if !total.is_finite() || total <= 0.0 {
        return Err("The total atomic mass is not positive and finite".to_string());
    }
    let centre = Vec3::new(
        (weighted[0] / total) as f32,
        (weighted[1] / total) as f32,
        (weighted[2] / total) as f32,
    );
    if !centre.is_finite() {
        return Err("The centre of mass is not finite".to_string());
    }
    Ok(centre)
}

/// Principal axes, as columns, ordered by increasing moment of inertia.
///
/// The smallest moment belongs to the axis the molecule is most extended along -- mass sits close
/// to it -- and the largest to the axis it is flattest against. So for a planar molecule the
/// largest-moment axis is the plane normal, which is what makes this the right tool for laying a
/// molecule flat.
fn principal_axes(
    atoms: &[String],
    pos: &[Vec3],
    centre: Vec3,
) -> Result<[[f64; 3]; 3], String> {
    ensure_same_length(atoms, pos)?;
    if !centre.is_finite() {
        return Err("The centre of mass is not finite".to_string());
    }

    let mut inertia = Array2::<f64>::zeros((3, 3));
    for (index, (symbol, p)) in atoms.iter().zip(pos).enumerate() {
        let mass = validated_mass(symbol, p, index)?;
        let r = [
            (p.x - centre.x) as f64,
            (p.y - centre.y) as f64,
            (p.z - centre.z) as f64,
        ];
        let r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        for i in 0..3 {
            for j in 0..3 {
                let kronecker = if i == j { 1.0 } else { 0.0 };
                inertia[(i, j)] += mass * (kronecker * r2 - r[i] * r[j]);
            }
        }
    }
    if inertia.iter().any(|value| !value.is_finite()) {
        return Err("The inertia tensor is not finite".to_string());
    }

    let solver = LinAlg::new(Backend::Auto)
        .map_err(|error| format!("Could not initialize the eigensolver: {error}"))?;
    let (values, vectors) = solver.eigh(&inertia).map_err(|error| {
        format!("Could not determine principal axes; the geometry may be degenerate: {error}")
    })?;
    if values.iter().any(|value| !value.is_finite())
        || vectors.iter().any(|value| !value.is_finite())
    {
        return Err("The eigensolver returned non-finite principal axes".to_string());
    }

    // A linear molecule may have one zero moment, and a planar molecule may have a small but
    // nonzero normal moment. What is not orientable is a tensor without at least two resolved
    // positive moments (including the all-coincident multi-atom case), or a significantly
    // negative physical moment produced by an invalid decomposition.
    let mut moments = values.to_vec();
    moments.sort_by(|a, b| a.total_cmp(b));
    let scale = moments.iter().fold(0.0_f64, |scale, value| scale.max(value.abs()));
    if scale == 0.0 {
        return Err("Cannot orient a multi-atom geometry with a zero inertia tensor".to_string());
    }
    let tolerance = 64.0 * f64::EPSILON * scale * atoms.len() as f64;
    if moments[0] < -tolerance || moments[1] <= tolerance || moments[2] <= tolerance {
        return Err(format!(
            "Cannot orient a geometry with degenerate or invalid principal moments: {moments:?}"
        ));
    }

    // `eigh` returns ascending eigenvalues, so column 0 already has the smallest moment; sorting
    // explicitly costs nothing and does not depend on that promise.
    let mut order: Vec<usize> = (0..3).collect();
    order.sort_by(|a, b| values[*a].total_cmp(&values[*b]));
    Ok(std::array::from_fn(|slot| {
        let column = order[slot];
        [
            vectors[(0, column)],
            vectors[(1, column)],
            vectors[(2, column)],
        ]
    }))
}

/// Lays the molecule in `plane`, centred on its centre of mass.
///
/// The axis it is flattest against becomes the plane normal and its longest axis the first
/// in-plane direction, so a planar molecule ends up flat in the plane and a long one runs along
/// it. Invalid masses, coordinates, or an unusable inertia tensor return an error rather than a
/// silently substituted or unmodified structure.
///
/// Always a proper rotation. An eigenvector set can come back left-handed, and applying it as-is
/// would mirror the molecule -- turning R into S in a structure on its way to a calculation, with
/// nothing on screen to show it. One axis is negated when that happens.
pub fn orient(atoms: &[String], pos: &[Vec3], plane: Plane) -> Result<Vec<Vec3>, String> {
    let centre = centre_of_mass(atoms, pos)?;
    if atoms.is_empty() {
        return Ok(Vec::new());
    }
    if atoms.len() == 1 {
        return Ok(vec![Vec3::ZERO]);
    }
    let axes = principal_axes(atoms, pos, centre)?;

    // Row `k` of the rotation is the principal axis that should end up along coordinate `k`.
    let [first, second] = plane.in_plane_axes();
    let mut rows = [[0.0_f64; 3]; 3];
    rows[first] = axes[0]; // smallest moment: the molecule's long direction
    rows[second] = axes[1];
    rows[plane.normal_axis()] = axes[2]; // largest moment: the direction it is flattest in

    // A reflection has determinant -1. Negating one row makes it a rotation without changing
    // which axis lies where.
    let det = determinant(&rows);
    if !det.is_finite() || det == 0.0 {
        return Err("The principal axes do not define a finite rotation".to_string());
    }
    if det < 0.0 {
        for value in rows[plane.normal_axis()].iter_mut() {
            *value = -*value;
        }
    }

    finite_positions(
        pos.iter()
            .map(|p| {
                let r = [
                    (p.x - centre.x) as f64,
                    (p.y - centre.y) as f64,
                    (p.z - centre.z) as f64,
                ];
                Vec3::new(
                    dot(rows[0], r) as f32,
                    dot(rows[1], r) as f32,
                    dot(rows[2], r) as f32,
                )
            })
            .collect(),
    )
}

/// Reflects the molecule through `plane`, about its centre of mass.
///
/// This **is** a reflection: a chiral molecule comes back as its enantiomer. That is the point of
/// the operation, and the panel says so.
pub fn mirror(atoms: &[String], pos: &[Vec3], plane: Plane) -> Result<Vec<Vec3>, String> {
    let centre = centre_of_mass(atoms, pos)?;
    let axis = plane.normal_axis();
    finite_positions(
        pos.iter()
            .map(|p| {
                let mut r = [p.x - centre.x, p.y - centre.y, p.z - centre.z];
                r[axis] = -r[axis];
                Vec3::new(r[0] + centre.x, r[1] + centre.y, r[2] + centre.z)
            })
            .collect(),
    )
}

/// Turns the molecule over: a 180° rotation about `axis`, through its centre of mass.
///
/// A proper rotation, so a chiral molecule is unchanged -- it is the same molecule seen from the
/// other side, which is what distinguishes this from [`mirror`].
pub fn flip(atoms: &[String], pos: &[Vec3], axis: Axis) -> Result<Vec<Vec3>, String> {
    let centre = centre_of_mass(atoms, pos)?;
    let kept = axis.index();
    finite_positions(
        pos.iter()
            .map(|p| {
                let mut r = [p.x - centre.x, p.y - centre.y, p.z - centre.z];
                // 180° about an axis keeps that component and negates the other two.
                for (index, value) in r.iter_mut().enumerate() {
                    if index != kept {
                        *value = -*value;
                    }
                }
                Vec3::new(r[0] + centre.x, r[1] + centre.y, r[2] + centre.z)
            })
            .collect(),
    )
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn determinant(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Benzene, flat but lying in an awkward plane so orienting it has work to do.
    fn tilted_benzene() -> (Vec<String>, Vec<Vec3>) {
        let mut atoms = Vec::new();
        let mut pos = Vec::new();
        // A flat hexagon in its own plane, then rotated about x and y.
        let (sx, cx) = (0.6_f32.sin(), 0.6_f32.cos());
        let (sy, cy) = (0.9_f32.sin(), 0.9_f32.cos());
        for k in 0..6 {
            let a = std::f32::consts::TAU * k as f32 / 6.0;
            for (symbol, radius) in [("C", 1.39_f32), ("H", 2.48)] {
                let flat = Vec3::new(radius * a.cos(), radius * a.sin(), 0.0);
                // Rotate about x, then y.
                let after_x = Vec3::new(flat.x, flat.y * cx - flat.z * sx, flat.y * sx + flat.z * cx);
                let after_y = Vec3::new(
                    after_x.x * cy + after_x.z * sy,
                    after_x.y,
                    -after_x.x * sy + after_x.z * cy,
                );
                atoms.push(symbol.to_string());
                pos.push(after_y + Vec3::new(3.0, -2.0, 5.0));
            }
        }
        (atoms, pos)
    }

    /// A chiral centre: four different atoms about a carbon. The signed volume of three bonds
    /// tells R from S, so it is what the chirality tests measure.
    fn chiral_centre() -> (Vec<String>, Vec<Vec3>) {
        let atoms = ["C", "H", "F", "Cl", "Br"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        let pos = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.63, 0.63, 0.63),
            Vec3::new(-0.63, -0.63, 0.63),
            Vec3::new(-0.63, 0.63, -0.63),
            Vec3::new(0.63, -0.63, -0.63),
        ];
        (atoms, pos)
    }

    /// The signed volume of the three bonds from atom 0: positive or negative according to
    /// handedness, and it flips under reflection but not under rotation.
    fn handedness(pos: &[Vec3]) -> f32 {
        let u = pos[1] - pos[0];
        let v = pos[2] - pos[0];
        let w = pos[3] - pos[0];
        u.cross(v).dot(w)
    }

    fn spread(pos: &[Vec3], axis: usize) -> f32 {
        let component = |p: &Vec3| match axis {
            0 => p.x,
            1 => p.y,
            _ => p.z,
        };
        let lo = pos.iter().map(component).fold(f32::MAX, f32::min);
        let hi = pos.iter().map(component).fold(f32::MIN, f32::max);
        hi - lo
    }

    fn distances(pos: &[Vec3]) -> Vec<f32> {
        let mut out = Vec::new();
        for i in 0..pos.len() {
            for j in (i + 1)..pos.len() {
                out.push((pos[i] - pos[j]).length());
            }
        }
        out
    }

    #[test]
    fn orienting_a_flat_molecule_lays_it_in_the_plane() {
        let (atoms, pos) = tilted_benzene();
        for plane in Plane::ALL {
            let oriented = orient(&atoms, &pos, plane).unwrap();
            let normal = spread(&oriented, plane.normal_axis());
            assert!(
                normal < 1.0e-4,
                "{} plane: the molecule still spans {normal} across the normal",
                plane.label()
            );
            // And it really is spread out within the plane, not collapsed.
            for axis in plane.in_plane_axes() {
                assert!(spread(&oriented, axis) > 1.0);
            }
        }
    }

    /// Orienting must not deform the molecule: every internal distance survives.
    #[test]
    fn orienting_is_rigid() {
        let (atoms, pos) = tilted_benzene();
        let before = distances(&pos);
        for plane in Plane::ALL {
            let after = distances(&orient(&atoms, &pos, plane).unwrap());
            for (a, b) in before.iter().zip(&after) {
                assert!((a - b).abs() < 1.0e-3, "a distance changed from {a} to {b}");
            }
        }
    }

    /// The one that matters most: orienting must not turn R into S. An eigenvector set can come
    /// back left-handed, and using it unchecked would mirror the molecule with nothing on screen
    /// to show it.
    #[test]
    fn orienting_preserves_chirality() {
        let (atoms, pos) = chiral_centre();
        let before = handedness(&pos);
        assert!(before.abs() > 0.1, "the test centre is not chiral");
        for plane in Plane::ALL {
            let after = handedness(&orient(&atoms, &pos, plane).unwrap());
            assert!(
                before.signum() == after.signum(),
                "{} plane: handedness went from {before} to {after}",
                plane.label()
            );
        }
    }

    /// Mirroring is a reflection, so it must swap handedness. This is the operation's purpose.
    #[test]
    fn mirroring_gives_the_enantiomer() {
        let (atoms, pos) = chiral_centre();
        let before = handedness(&pos);
        for plane in Plane::ALL {
            let after = handedness(&mirror(&atoms, &pos, plane).unwrap());
            assert!(
                before.signum() != after.signum(),
                "{} plane: handedness stayed {before}",
                plane.label()
            );
        }
    }

    #[test]
    fn mirroring_twice_returns_the_original() {
        let (atoms, pos) = tilted_benzene();
        for plane in Plane::ALL {
            let once = mirror(&atoms, &pos, plane).unwrap();
            let twice = mirror(&atoms, &once, plane).unwrap();
            for (a, b) in pos.iter().zip(&twice) {
                assert!((*a - *b).length() < 1.0e-4);
            }
        }
    }

    /// Flipping is a proper rotation, so handedness survives -- that is what distinguishes it from
    /// mirroring, and a chemist choosing between the two is relying on the difference.
    #[test]
    fn flipping_preserves_chirality_and_is_rigid() {
        let (atoms, pos) = chiral_centre();
        let before = handedness(&pos);
        let before_distances = distances(&pos);
        for axis in Axis::ALL {
            let flipped = flip(&atoms, &pos, axis).unwrap();
            let after = handedness(&flipped);
            assert!(
                before.signum() == after.signum(),
                "{} axis: handedness went from {before} to {after}",
                axis.label()
            );
            for (a, b) in before_distances.iter().zip(&distances(&flipped)) {
                assert!((a - b).abs() < 1.0e-4);
            }
        }
    }

    #[test]
    fn flipping_twice_returns_the_original() {
        let (atoms, pos) = tilted_benzene();
        for axis in Axis::ALL {
            let once = flip(&atoms, &pos, axis).unwrap();
            let twice = flip(&atoms, &once, axis).unwrap();
            for (a, b) in pos.iter().zip(&twice) {
                assert!((*a - *b).length() < 1.0e-4);
            }
        }
    }

    /// A flip really does turn the molecule over rather than leaving it alone.
    #[test]
    fn flipping_actually_moves_the_molecule() {
        let (atoms, pos) = tilted_benzene();
        for axis in Axis::ALL {
            let flipped = flip(&atoms, &pos, axis).unwrap();
            let moved = pos
                .iter()
                .zip(&flipped)
                .map(|(a, b)| (*a - *b).length())
                .fold(0.0_f32, f32::max);
            assert!(moved > 0.5, "{} axis: nothing moved", axis.label());
        }
    }

    /// Empty and single-atom molecules remain well-defined without an inertia eigensolve.
    #[test]
    fn degenerate_molecules_are_left_alone() {
        assert!(orient(&[], &[], Plane::Xy).unwrap().is_empty());
        let atoms = vec!["C".to_string()];
        let pos = vec![Vec3::new(1.0, 2.0, 3.0)];
        let oriented = orient(&atoms, &pos, Plane::Xy).unwrap();
        assert_eq!(oriented.len(), 1);
        // A lone atom lands on the origin, being its own centre of mass.
        assert!(oriented[0].length() < 1.0e-5);
    }

    #[test]
    fn coincident_multi_atom_geometry_has_no_usable_orientation() {
        let atoms = vec!["C".to_string(), "H".to_string(), "H".to_string()];
        let pos = vec![Vec3::new(1.0, 2.0, 3.0); 3];
        let error = orient(&atoms, &pos, Plane::Xy).unwrap_err();
        assert!(error.contains("zero inertia") || error.contains("degenerate"), "{error}");
    }

    #[test]
    fn linear_molecules_keep_a_valid_orientation() {
        let atoms = vec!["H".to_string(), "H".to_string(), "H".to_string()];
        let pos = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(2.0, 0.0, 0.0),
        ];
        let oriented = orient(&atoms, &pos, Plane::Xy).unwrap();
        assert!(oriented.iter().all(|position| position.is_finite()));
    }

    #[test]
    fn unknown_masses_are_errors_for_every_coordinate_operation() {
        let atoms = vec!["Xx".to_string()];
        let pos = vec![Vec3::new(1.0, 2.0, 3.0)];
        let results = [
            orient(&atoms, &pos, Plane::Xy),
            mirror(&atoms, &pos, Plane::Xy),
            flip(&atoms, &pos, Axis::X),
        ];
        for result in results {
            let error = result.unwrap_err();
            assert!(error.contains("Unknown atomic mass"), "{error}");
            assert!(error.contains("atom 1") && error.contains("Xx"), "{error}");
        }
    }

    #[test]
    fn mismatched_and_nonfinite_inputs_are_errors() {
        let (atoms, pos) = tilted_benzene();
        let error = orient(&atoms, &pos[..pos.len() - 1], Plane::Xy).unwrap_err();
        assert!(error.contains("length mismatch"), "{error}");

        let mut nonfinite = pos;
        nonfinite[0].x = f32::NAN;
        let results = [
            orient(&atoms, &nonfinite, Plane::Xy),
            mirror(&atoms, &nonfinite, Plane::Xy),
            flip(&atoms, &nonfinite, Axis::X),
        ];
        for result in results {
            let error = result.unwrap_err();
            assert!(error.contains("non-finite coordinates"), "{error}");
            assert!(error.contains("Atom 1"), "{error}");
        }
    }

    #[test]
    fn every_plane_and_axis_is_labelled() {
        assert_eq!(Plane::ALL.len(), 3);
        assert_eq!(Axis::ALL.len(), 3);
        for plane in Plane::ALL {
            assert!(!plane.label().is_empty());
            // The normal is not one of the in-plane axes.
            assert!(!plane.in_plane_axes().contains(&plane.normal_axis()));
        }
        for axis in Axis::ALL {
            assert!(!axis.label().is_empty());
        }
    }
}
