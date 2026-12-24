use std::f64::consts::PI;

use ndarray::Array2;

use crate::normalmode::linalg_shim::{Backend, LinAlg};

// Scaled SI constants: AVOGADRO is 10^23 mol^-1, PLANCK is 10^-34 J s,
// and CLIGHT is 10^10 cm/s. With masses in amu and lengths in angstrom,
// these give h/(8 pi^2 c I) directly in cm^-1.
const AVOGADRO: f64 = 6.022_140_76;
const PLANCK: f64 = 6.626_070_15;
const CLIGHT: f64 = 2.997_924_58;
const TOCM1: f64 = 1.0e2 * (PLANCK * AVOGADRO) / (8.0 * PI * PI * CLIGHT);

/// Build the mass-weighted inertia tensor about the centre of mass.
///
/// Coordinates are in angstrom and masses in amu, so the returned tensor is
/// in amu angstrom^2. The off-diagonal elements are ``-sum(m*x*y)`` (and
/// analogously for xz and yz), not the positive coordinate products.
fn inertia_tensor(xyz: &[[f64; 3]], mass: &[f64]) -> Result<Array2<f64>, String> {
    if xyz.is_empty() {
        return Err("Cannot compute inertia for an empty structure.".into());
    }
    if xyz.len() != mass.len() {
        return Err(format!(
            "Inertia needs one mass per coordinate ({} coordinates vs {} masses).",
            xyz.len(),
            mass.len()
        ));
    }
    if xyz
        .iter()
        .flatten()
        .any(|value| !value.is_finite())
        || mass.iter().any(|value| !value.is_finite() || *value <= 0.0)
    {
        return Err("Inertia requires finite coordinates and positive finite masses.".into());
    }

    let total_mass: f64 = mass.iter().sum();
    if !total_mass.is_finite() || total_mass <= 0.0 {
        return Err("Inertia requires a finite positive total mass.".into());
    }

    // Work relative to the first atom instead of forming mass*absolute
    // coordinate. Besides reducing cancellation for translated structures,
    // this makes a one-atom structure exactly centred: its displacement from
    // the reference atom is zero before any mass multiplication or division.
    let origin = xyz[0];
    let mut centre_offset = [0.0; 3];
    for (point, &mass) in xyz.iter().zip(mass) {
        for axis in 0..3 {
            centre_offset[axis] += mass * (point[axis] - origin[axis]);
        }
    }
    for value in &mut centre_offset {
        *value /= total_mass;
    }

    let mut tensor = Array2::<f64>::zeros((3, 3));
    for (point, &mass) in xyz.iter().zip(mass) {
        let x = (point[0] - origin[0]) - centre_offset[0];
        let y = (point[1] - origin[1]) - centre_offset[1];
        let z = (point[2] - origin[2]) - centre_offset[2];
        tensor[(0, 0)] += mass * (y * y + z * z);
        tensor[(1, 1)] += mass * (x * x + z * z);
        tensor[(2, 2)] += mass * (x * x + y * y);
        tensor[(0, 1)] -= mass * x * y;
        tensor[(0, 2)] -= mass * x * z;
        tensor[(1, 2)] -= mass * y * z;
    }
    tensor[(1, 0)] = tensor[(0, 1)];
    tensor[(2, 0)] = tensor[(0, 2)];
    tensor[(2, 1)] = tensor[(1, 2)];
    Ok(tensor)
}

/// Rotational constants in cm^-1, ordered from the smallest principal moment
/// to the largest (therefore normally A, B, C).
///
/// A zero entry marks a rotational degree of freedom absent because its
/// principal moment is zero: one zero for a linear molecule and three for an
/// atom. This finite sentinel is what the thermochemistry code uses to select
/// the linear or atomic partition function; dividing by a zero moment would
/// otherwise produce infinities and poison entropy and free-energy totals.
pub fn get_brot(xyz: &[[f64; 3]], mass: &[f64]) -> Result<[f64; 3], String> {
    let mut tensor = inertia_tensor(xyz, mass)?;

    // The Jacobi shim uses an absolute off-diagonal tolerance. Normalising
    // first makes that tolerance relative to the molecule rather than to the
    // arbitrary coordinate units or overall size of the structure.
    let scale = tensor
        .iter()
        .fold(0.0_f64, |largest, value| largest.max(value.abs()));
    if !scale.is_finite() {
        return Err("The inertia tensor contains a non-finite principal scale.".into());
    }
    if scale == 0.0 {
        return Ok([0.0; 3]);
    }
    tensor.mapv_inplace(|value| value / scale);

    let linalg = LinAlg::new(Backend::Auto)
        .map_err(|error| format!("Could not initialise the inertia eigensolver: {error}"))?;
    let (eigenvalues, _) = linalg
        .eigh(&tensor)
        .map_err(|error| format!("Could not diagonalise the inertia tensor: {error}"))?;

    // Centre-of-mass and tensor sums accumulate O(n * eps) roundoff. Use a
    // dimensioned numerical-rank bound, with a safety factor for the 3x3
    // similarity rotations. Jacobi's off-diagonal convergence tolerance is
    // not a linearity threshold and must not erase a resolved small moment.
    let zero_tol = 16.0 * 3.0 * xyz.len() as f64 * f64::EPSILON;
    let mut brot = [0.0; 3];
    for axis in 0..3 {
        let normalised = eigenvalues[axis];
        if !normalised.is_finite() {
            return Err("The inertia eigensolver returned a non-finite eigenvalue.".into());
        }
        if normalised < -zero_tol {
            return Err(format!(
                "The inertia tensor has a negative principal moment ({normalised:.3e} after scaling)."
            ));
        }
        if normalised > zero_tol {
            let moment = normalised * scale;
            brot[axis] = TOCM1 / moment;
            if !brot[axis].is_finite() {
                return Err("A rotational constant overflowed; check the geometry and masses.".into());
            }
        }
    }
    Ok(brot)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{label}: got {actual:.12e}, expected {expected:.12e}"
        );
    }

    #[test]
    fn tensor_is_centred_on_the_centre_of_mass() {
        // Equal masses at (0,0), (1,0), (0,1) have COM (1/3,1/3).
        // In the centred frame the principal moments are 1/3, 1, 4/3.
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let mass = [1.0; 3];
        let tensor = inertia_tensor(&xyz, &mass).unwrap();
        let expected = [
            [2.0 / 3.0, 1.0 / 3.0, 0.0],
            [1.0 / 3.0, 2.0 / 3.0, 0.0],
            [0.0, 0.0, 4.0 / 3.0],
        ];
        for row in 0..3 {
            for col in 0..3 {
                assert_close(tensor[(row, col)], expected[row][col], 1.0e-14, "tensor entry");
            }
        }

        let brot = get_brot(&xyz, &mass).unwrap();
        for (actual, moment) in brot.into_iter().zip([1.0 / 3.0, 1.0, 4.0 / 3.0]) {
            assert_close(actual, TOCM1 / moment, 1.0e-8, "rotational constant");
        }
    }

    #[test]
    fn tensor_uses_negative_physical_off_diagonal_products() {
        // Equal masses at +/- (1,2,3) already have their COM at the origin.
        // Every off-diagonal product is nonzero, so this checks all three signs.
        let xyz = [[1.0, 2.0, 3.0], [-1.0, -2.0, -3.0]];
        let mass = [2.0, 2.0];
        let tensor = inertia_tensor(&xyz, &mass).unwrap();
        let expected = [
            [52.0, -8.0, -12.0],
            [-8.0, 40.0, -24.0],
            [-12.0, -24.0, 20.0],
        ];
        for row in 0..3 {
            for col in 0..3 {
                assert_close(tensor[(row, col)], expected[row][col], 1.0e-14, "tensor entry");
            }
        }
    }

    #[test]
    fn rotational_constants_ignore_translation_and_rotation() {
        let xyz = [
            [0.2, -0.4, 0.7],
            [1.3, 0.2, -0.5],
            [-0.7, 1.1, 0.9],
            [0.4, -1.2, -1.1],
        ];
        let mass = [15.999, 1.008, 12.011, 14.007];
        let original = get_brot(&xyz, &mass).unwrap();

        // A fixed orthogonal matrix and a large translation. Inertia is a
        // rigid-body invariant, so neither may change any principal constant.
        let rotation = [
            [0.36, 0.48, -0.8],
            [-0.8, 0.6, 0.0],
            [0.48, 0.64, 0.6],
        ];
        let translation = [10.0, -7.0, 3.0];
        let moved: Vec<[f64; 3]> = xyz
            .iter()
            .map(|point| {
                let mut out = [0.0; 3];
                for row in 0..3 {
                    out[row] = translation[row]
                        + (0..3).map(|col| rotation[row][col] * point[col]).sum::<f64>();
                }
                out
            })
            .collect();
        let transformed = get_brot(&moved, &mass).unwrap();
        for axis in 0..3 {
            assert_close(
                transformed[axis],
                original[axis],
                1.0e-8 * original[axis].abs().max(1.0),
                "rigid-body invariance",
            );
        }
    }

    #[test]
    fn linear_and_atomic_structures_have_finite_missing_axes() {
        // Two mass-2 atoms at centre +/- (1,2,3): moments 0, 56, 56.
        let centre = [4.0, -2.0, 5.0];
        let axis = [1.0, 2.0, 3.0];
        let xyz = [
            [
                centre[0] + axis[0],
                centre[1] + axis[1],
                centre[2] + axis[2],
            ],
            [
                centre[0] - axis[0],
                centre[1] - axis[1],
                centre[2] - axis[2],
            ],
        ];
        let linear = get_brot(&xyz, &[2.0, 2.0]).unwrap();
        assert_eq!(linear[0], 0.0);
        assert_close(linear[1], TOCM1 / 56.0, 1.0e-8, "linear B");
        assert_close(linear[2], TOCM1 / 56.0, 1.0e-8, "linear B");
        assert!(linear.iter().all(|value| value.is_finite()));

        let atomic = get_brot(&[[3.0, -8.0, 2.0]], &[12.011]).unwrap();
        assert_eq!(atomic, [0.0; 3]);
    }

    #[test]
    fn nearly_linear_but_nonlinear_structure_keeps_its_small_principal_moment() {
        // This tensor is already diagonal, so the small moment is not an
        // eigensolver artifact: Ixx = 6.666...e-11 amu angstrom^2.
        let xyz = [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0e-5, 0.0]];
        let mass = [1.0; 3];
        let tensor = inertia_tensor(&xyz, &mass).unwrap();
        assert!(tensor[(0, 0)] > 0.0);

        let brot = get_brot(&xyz, &mass).unwrap();
        assert!(
            brot.iter().all(|value| value.is_finite() && *value > 0.0),
            "a non-collinear structure must not lose a rotational axis: {brot:?}"
        );
        let expected = TOCM1 / tensor[(0, 0)];
        assert_close(brot[0], expected, expected * 1.0e-8, "small-moment constant");
    }

    #[test]
    fn an_exactly_linear_structure_remains_linear_after_rotation() {
        let xyz = [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
        let rotation = [
            [0.36, 0.48, -0.8],
            [-0.8, 0.6, 0.0],
            [0.48, 0.64, 0.6],
        ];
        let rotated: Vec<[f64; 3]> = xyz
            .iter()
            .map(|point| {
                let mut out = [0.0; 3];
                for row in 0..3 {
                    out[row] = (0..3)
                        .map(|col| rotation[row][col] * point[col])
                        .sum();
                }
                out
            })
            .collect();
        let brot = get_brot(&rotated, &[1.0; 3]).unwrap();
        assert_eq!(brot[0], 0.0, "roundoff must not create a third rotor: {brot:?}");
        assert!(brot[1] > 0.0 && brot[2] > 0.0);
    }

    #[test]
    fn invalid_mass_and_coordinate_arrays_are_rejected() {
        assert!(get_brot(&[[0.0; 3]], &[]).is_err());
        assert!(get_brot(&[[0.0; 3]], &[0.0]).is_err());
        assert!(get_brot(&[[f64::NAN; 3]], &[1.0]).is_err());
        assert!(get_brot(&[], &[]).is_err());
    }
}
