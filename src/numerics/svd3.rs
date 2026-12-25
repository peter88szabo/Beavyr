//! Symmetric eigendecomposition and singular value decomposition for 3x3
//! real matrices, with no BLAS/LAPACK dependency.
//!
//! Only the fixed 3x3 case is handled. The symmetric eigensolver uses cyclic
//! Jacobi rotations. The SVD uses one-sided Jacobi orthogonalisation of the
//! columns of `A` itself, rather than forming `A^T A`: the latter squares the
//! condition number and turns exactly rank-deficient superposition problems
//! into numerically full-rank ones.

use super::mat3::{matmul, transpose, zeros, Mat3};

// Production currently uses Svd3 directly. Retain the symmetric eigensolver
// and its analytical tests as an independent numerical reference; these two
// targeted allowances avoid hiding any other dead code in this module.
/// Eigendecomposition of a real symmetric 3x3 matrix.
///
/// Returns eigenvalues in descending order together with the matching
/// eigenvectors as the *columns* of `vectors`. The input is assumed
/// symmetric; only its lower/upper agreement matters, not which half is
/// read, since a Jacobi sweep touches both.
#[allow(dead_code)]
pub struct SymEigen3 {
    pub values: [f64; 3],
    pub vectors: Mat3,
}

/// Jacobi eigenvalue iteration for a symmetric 3x3 matrix.
#[allow(dead_code)]
pub fn symmetric_eigen3(input: &Mat3) -> SymEigen3 {
    // Work on a mutable copy; `v` accumulates the rotations.
    let mut a = *input;
    let mut v = super::mat3::IDENTITY;

    // A 3x3 symmetric matrix has only three off-diagonal pairs, so a small
    // fixed sweep budget is ample; the loop exits as soon as the
    // off-diagonal norm is negligible.
    const MAX_SWEEPS: usize = 64;
    const TOL: f64 = 1.0e-14;
    for _ in 0..MAX_SWEEPS {
        let off = a[0][1].abs() + a[0][2].abs() + a[1][2].abs();
        if off <= TOL {
            break;
        }
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let apq = a[p][q];
            if apq.abs() <= TOL {
                continue;
            }
            // Standard stable Jacobi rotation angle (Golub & Van Loan).
            let theta = (a[q][q] - a[p][p]) / (2.0 * apq);
            let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;

            let mut rot = super::mat3::IDENTITY;
            rot[p][p] = c;
            rot[q][q] = c;
            rot[p][q] = s;
            rot[q][p] = -s;

            // a <- rot^T a rot, keeping it symmetric by construction.
            a = matmul(&transpose(&rot), &matmul(&a, &rot));
            v = matmul(&v, &rot);
        }
    }

    let mut values = [a[0][0], a[1][1], a[2][2]];
    let mut vectors = v;

    // Sort descending, carrying each eigenvector column with its value.
    let mut order = [0usize, 1, 2];
    order.sort_by(|&i, &j| values[j].total_cmp(&values[i]));
    let sorted_values = [values[order[0]], values[order[1]], values[order[2]]];
    let mut sorted_vectors = zeros();
    for (new_col, &old_col) in order.iter().enumerate() {
        for row in 0..3 {
            sorted_vectors[row][new_col] = vectors[row][old_col];
        }
    }
    values = sorted_values;
    vectors = sorted_vectors;

    SymEigen3 { values, vectors }
}

/// Singular value decomposition `A = U * diag(S) * V^T` for a 3x3 matrix,
/// with singular values in descending order.
pub struct Svd3 {
    pub u: Mat3,
    /// Singular values, descending. Kabsch superposition only needs `u` and
    /// `v`, but the singular values are part of what an SVD *is* -- this is
    /// a general-purpose numerics module, and dropping them would make it
    /// useless for rank/conditioning questions later.
    #[allow(dead_code)]
    pub s: [f64; 3],
    pub v: Mat3,
}

fn column(matrix: &Mat3, col: usize) -> [f64; 3] {
    [matrix[0][col], matrix[1][col], matrix[2][col]]
}

fn set_column(matrix: &mut Mat3, col: usize, value: [f64; 3]) {
    for row in 0..3 {
        matrix[row][col] = value[row];
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(value: [f64; 3]) -> f64 {
    dot(value, value).sqrt()
}

/// Orthogonalise against every preceding column, then normalise. Two
/// modified Gram-Schmidt passes remove both the original projections and the
/// small components reintroduced by floating-point subtraction.
fn orthonormal_column(candidate: [f64; 3], u: &Mat3, previous: usize) -> Option<[f64; 3]> {
    const TOL: f64 = 1.0e-12;
    let mut result = candidate;
    for _ in 0..2 {
        for col in 0..previous {
            let basis = column(u, col);
            let projection = dot(result, basis);
            for row in 0..3 {
                result[row] -= projection * basis[row];
            }
        }
    }
    let length = norm(result);
    (length > TOL).then(|| result.map(|value| value / length))
}

/// Computes the SVD of a 3x3 matrix with one-sided Jacobi rotations.
///
/// The columns of `B = A V` are orthogonalised directly. Once they are
/// orthogonal, their norms are the singular values and their normalised forms
/// are the columns of `U`, giving `A = U diag(S) V^T`. Input is scaled to unit
/// maximum magnitude first, so the convergence and rank tests are relative
/// rather than dependent on whether a covariance is measured in angstrom,
/// bohr, or a very small displacement.
///
/// Zero and numerically null columns of `U` are completed against *all*
/// preceding columns. This keeps both factors orthogonal for rank 0, 1, 2,
/// and 3 inputs; inserting an unrelated unit axis does not.
pub fn svd3(a: &Mat3) -> Svd3 {
    assert!(
        a.iter().flatten().all(|value| value.is_finite()),
        "svd3 requires finite matrix entries"
    );
    let scale = a
        .iter()
        .flatten()
        .fold(0.0_f64, |largest, value| largest.max(value.abs()));
    if scale == 0.0 {
        return Svd3 {
            u: super::mat3::IDENTITY,
            s: [0.0; 3],
            v: super::mat3::IDENTITY,
        };
    }

    let mut b = zeros();
    for row in 0..3 {
        for col in 0..3 {
            b[row][col] = a[row][col] / scale;
        }
    }
    let mut v = super::mat3::IDENTITY;

    const MAX_SWEEPS: usize = 64;
    for _ in 0..MAX_SWEEPS {
        let mut changed = false;
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let mut alpha = 0.0;
            let mut beta = 0.0;
            let mut gamma = 0.0;
            for row in 0..3 {
                alpha += b[row][p] * b[row][p];
                beta += b[row][q] * b[row][q];
                gamma += b[row][p] * b[row][q];
            }
            if alpha == 0.0
                || beta == 0.0
                || gamma.abs() <= 2.0 * f64::EPSILON * (alpha * beta).sqrt()
            {
                continue;
            }
            changed = true;

            // Stable small root of t^2 + 2*zeta*t - 1 = 0.
            let zeta = (beta - alpha) / (2.0 * gamma);
            let sign = if zeta >= 0.0 { 1.0 } else { -1.0 };
            let t = sign / (zeta.abs() + (zeta * zeta + 1.0).sqrt());
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            for row in 0..3 {
                let bp = b[row][p];
                let bq = b[row][q];
                b[row][p] = c * bp - s * bq;
                b[row][q] = s * bp + c * bq;

                let vp = v[row][p];
                let vq = v[row][q];
                v[row][p] = c * vp - s * vq;
                v[row][q] = s * vp + c * vq;
            }
        }
        if !changed {
            break;
        }
    }

    let norms = [norm(column(&b, 0)), norm(column(&b, 1)), norm(column(&b, 2))];
    let mut order = [0usize, 1, 2];
    order.sort_by(|&i, &j| norms[j].total_cmp(&norms[i]));

    const ZERO_TOL: f64 = 1.0e-12;
    let mut u = zeros();
    let mut sorted_v = zeros();
    let mut singular_values = [0.0; 3];
    for col in 0..3 {
        let old = order[col];
        set_column(&mut sorted_v, col, column(&v, old));

        let candidate = (norms[old] > ZERO_TOL)
            .then(|| column(&b, old).map(|value| value / norms[old]));
        let mut keep_singular_value = false;
        let mut resolved = candidate.and_then(|value| {
            let column = orthonormal_column(value, &u, col);
            keep_singular_value = column.is_some();
            column
        });
        if resolved.is_none() {
            // At most two orthonormal directions precede this column, so at
            // least one coordinate axis has a nonzero orthogonal component.
            for axis in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
                resolved = orthonormal_column(axis, &u, col);
                if resolved.is_some() {
                    break;
                }
            }
        }
        let resolved = resolved.expect("three-dimensional orthogonal completion");
        set_column(&mut u, col, resolved);
        if keep_singular_value {
            singular_values[col] = norms[old] * scale;
        }
    }

    Svd3 {
        u,
        s: singular_values,
        v: sorted_v,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numerics::mat3::{determinant, IDENTITY};

    fn approx_eq_mat(a: &Mat3, b: &Mat3, tol: f64) -> bool {
        (0..3).all(|i| (0..3).all(|j| (a[i][j] - b[i][j]).abs() < tol))
    }

    fn reconstruct(decomposed: &Svd3) -> Mat3 {
        let mut sigma = zeros();
        for i in 0..3 {
            sigma[i][i] = decomposed.s[i];
        }
        matmul(
            &matmul(&decomposed.u, &sigma),
            &transpose(&decomposed.v),
        )
    }

    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 11) as f64 / (1_u64 << 53) as f64
        }
    }

    fn random_rotation(rng: &mut Lcg) -> Mat3 {
        let quaternion = [
            rng.next() * 2.0 - 1.0,
            rng.next() * 2.0 - 1.0,
            rng.next() * 2.0 - 1.0,
            rng.next() * 2.0 - 1.0,
        ];
        let length = quaternion.iter().map(|value| value * value).sum::<f64>().sqrt();
        let [w, x, y, z] = quaternion.map(|value| value / length);
        [
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
            [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
            [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)],
        ]
    }

    #[test]
    fn eigen_of_a_diagonal_matrix_is_its_diagonal_descending() {
        let d: Mat3 = [[1.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 3.0]];
        let e = symmetric_eigen3(&d);
        assert!((e.values[0] - 5.0).abs() < 1e-12, "{:?}", e.values);
        assert!((e.values[1] - 3.0).abs() < 1e-12, "{:?}", e.values);
        assert!((e.values[2] - 1.0).abs() < 1e-12, "{:?}", e.values);
    }

    #[test]
    fn eigen_reconstructs_the_original_matrix() {
        // A = V diag(w) V^T must hold for a symmetric input.
        let a: Mat3 = [[4.0, 1.0, 0.5], [1.0, 3.0, -0.2], [0.5, -0.2, 2.0]];
        let e = symmetric_eigen3(&a);
        let mut lambda = zeros();
        for i in 0..3 {
            lambda[i][i] = e.values[i];
        }
        let recon = matmul(&matmul(&e.vectors, &lambda), &transpose(&e.vectors));
        assert!(approx_eq_mat(&recon, &a, 1e-9), "{recon:?} vs {a:?}");
    }

    #[test]
    fn eigenvectors_are_orthonormal() {
        let a: Mat3 = [[4.0, 1.0, 0.5], [1.0, 3.0, -0.2], [0.5, -0.2, 2.0]];
        let e = symmetric_eigen3(&a);
        let should_be_identity = matmul(&transpose(&e.vectors), &e.vectors);
        assert!(approx_eq_mat(&should_be_identity, &IDENTITY, 1e-9));
    }

    #[test]
    fn svd_reconstructs_a_general_matrix() {
        let a: Mat3 = [[1.0, 2.0, 0.0], [0.0, 1.0, 3.0], [4.0, 0.0, 1.0]];
        let d = svd3(&a);
        let mut sigma = zeros();
        for i in 0..3 {
            sigma[i][i] = d.s[i];
        }
        let recon = matmul(&matmul(&d.u, &sigma), &transpose(&d.v));
        assert!(approx_eq_mat(&recon, &a, 1e-8), "{recon:?} vs {a:?}");
    }

    #[test]
    fn svd_singular_values_are_descending_and_nonnegative() {
        let a: Mat3 = [[3.0, 1.0, -2.0], [0.5, 2.0, 1.0], [1.0, -1.0, 4.0]];
        let d = svd3(&a);
        assert!(d.s[0] >= d.s[1] && d.s[1] >= d.s[2]);
        assert!(d.s.iter().all(|&v| v >= 0.0));
    }

    #[test]
    fn svd_factors_are_orthogonal() {
        let a: Mat3 = [[3.0, 1.0, -2.0], [0.5, 2.0, 1.0], [1.0, -1.0, 4.0]];
        let d = svd3(&a);
        assert!(approx_eq_mat(&matmul(&transpose(&d.u), &d.u), &IDENTITY, 1e-8));
        assert!(approx_eq_mat(&matmul(&transpose(&d.v), &d.v), &IDENTITY, 1e-8));
    }

    #[test]
    fn svd_of_a_rank_deficient_matrix_still_yields_an_orthogonal_u() {
        // A planar (rank-2) case: the third singular value is zero, which is
        // exactly where naive `A v / s` would divide by zero.
        let a: Mat3 = [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 0.0]];
        let d = svd3(&a);
        assert!(d.s[2].abs() < 1e-12, "{:?}", d.s);
        assert!(approx_eq_mat(&matmul(&transpose(&d.u), &d.u), &IDENTITY, 1e-8));
        assert!(determinant(&d.u).abs() > 0.5, "U must stay non-singular");
    }

    #[test]
    fn svd_of_the_identity_is_all_unit_singular_values() {
        let d = svd3(&IDENTITY);
        for v in d.s {
            assert!((v - 1.0).abs() < 1e-12, "{:?}", d.s);
        }
    }

    #[test]
    fn svd_of_zero_is_an_orthogonal_rank_zero_decomposition() {
        let d = svd3(&zeros());
        assert_eq!(d.s, [0.0; 3]);
        assert!(approx_eq_mat(&d.u, &IDENTITY, 1.0e-14));
        assert!(approx_eq_mat(&d.v, &IDENTITY, 1.0e-14));
        assert!(approx_eq_mat(&reconstruct(&d), &zeros(), 1.0e-14));
    }

    #[test]
    fn svd_of_an_arbitrarily_oriented_rank_one_matrix_reconstructs() {
        let u = [1.0, 1.0, 1.0].map(|value| value / 3.0_f64.sqrt());
        let v = [1.0, -2.0, 2.0].map(|value| value / 3.0);
        let mut a = zeros();
        for row in 0..3 {
            for col in 0..3 {
                a[row][col] = 4.0 * u[row] * v[col];
            }
        }
        let d = svd3(&a);
        assert!((d.s[0] - 4.0).abs() < 1.0e-12, "{:?}", d.s);
        assert_eq!(d.s[1], 0.0);
        assert_eq!(d.s[2], 0.0);
        assert!(approx_eq_mat(&reconstruct(&d), &a, 1.0e-12));
        assert!(approx_eq_mat(&matmul(&transpose(&d.u), &d.u), &IDENTITY, 1.0e-12));
        assert!(approx_eq_mat(&matmul(&transpose(&d.v), &d.v), &IDENTITY, 1.0e-12));
    }

    #[test]
    fn svd_survives_deterministic_random_rotations_reflections_and_scales() {
        let mut rng = Lcg(0x4d59_5df4_d0f3_3173);
        for case in 0..36 {
            let mut left = random_rotation(&mut rng);
            let mut right = random_rotation(&mut rng);
            if case % 2 == 0 {
                for col in 0..3 {
                    left[0][col] = -left[0][col];
                }
            }
            if case % 3 == 0 {
                for col in 0..3 {
                    right[1][col] = -right[1][col];
                }
            }

            let expected = match case % 3 {
                0 => [5.0, 0.0, 0.0],
                1 => [5.0, 2.0, 0.0],
                _ => [5.0, 3.0, 1.0],
            };
            let scale = match case % 5 {
                0 => 1.0e-8,
                1 => 1.0e8,
                _ => 1.0,
            };
            let mut sigma = zeros();
            for i in 0..3 {
                sigma[i][i] = expected[i] * scale;
            }
            let a = matmul(&matmul(&left, &sigma), &transpose(&right));
            let d = svd3(&a);
            let tolerance = 2.0e-10 * scale;

            assert!(
                approx_eq_mat(&reconstruct(&d), &a, tolerance),
                "case {case}, rank {}, scale {scale}: {:?} vs {a:?}",
                case % 3 + 1,
                reconstruct(&d)
            );
            assert!(
                approx_eq_mat(&matmul(&transpose(&d.u), &d.u), &IDENTITY, 1.0e-10),
                "U lost orthogonality in case {case}: {:?}",
                d.u
            );
            assert!(
                approx_eq_mat(&matmul(&transpose(&d.v), &d.v), &IDENTITY, 1.0e-10),
                "V lost orthogonality in case {case}: {:?}",
                d.v
            );
            for i in 0..3 {
                assert!(
                    (d.s[i] - expected[i] * scale).abs() < tolerance,
                    "case {case}, singular value {i}: {:?} vs {:?}",
                    d.s,
                    expected.map(|value| value * scale)
                );
            }
            assert!((determinant(&d.u).abs() - 1.0).abs() < 1.0e-10);
            assert!((determinant(&d.v).abs() - 1.0).abs() < 1.0e-10);
        }
    }
}
