pub fn jacobi(
    a: &Vec<Vec<f64>>,
    itmax: usize,
    tol: f64,
    iord: i32, // +1 ascending, -1 descending
) -> Result<(Vec<Vec<f64>>, Vec<f64>), String> {
    let n = a.len();
    if a.iter().any(|row| row.len() != n) {
        return Err("Matrix must be square".into());
    }
    if !tol.is_finite() || tol < 0.0 {
        return Err("Jacobi tolerance must be finite and nonnegative".into());
    }
    if a.iter().flatten().any(|value| !value.is_finite()) {
        return Err("Jacobi input matrix must contain only finite values".into());
    }
    if n == 0 {
        return Ok((vec![], vec![]));
    }

    // Keep the original for an independent A*v - lambda*v residual check.
    let input = a.clone();
    let scale = input
        .iter()
        .flatten()
        .fold(0.0_f64, |largest, value| largest.max(value.abs()));
    // Preserve the historical absolute tolerance for scale >= 1, but never
    // let that absolute floor exceed the scale of a small problem.
    let solver_tol = tol * scale.min(1.0);
    let mut a = a.clone();

    // Eigenvectors start as I
    let mut v = vec![vec![0.0; n]; n];
    for i in 0..n {
        v[i][i] = 1.0;
    }

    // Diagonal as initial eigenvalue estimates
    let mut d = (0..n).map(|i| a[i][i]).collect::<Vec<_>>();

    // Helper: off-diagonal norm (Frobenius, but only lower triangle counted once)
    let off = |mat: &Vec<Vec<f64>>| -> f64 {
        let mut s = 0.0;
        for i in 0..n {
            for j in 0..i {
                let x = mat[i][j];
                s += x * x;
            }
        }
        s.sqrt()
    };

    let mut offn = off(&a);
    if !offn.is_finite() {
        return Err("Jacobi produced a non-finite off-diagonal norm".into());
    }
    let mut converged = offn <= solver_tol;
    let mut sweeps = 0usize;
    let mut made_no_progress = false;
    // If every remaining element is below this threshold, their combined
    // lower-triangle norm is below `solver_tol` too. Using that tolerance per
    // element instead could stop at sqrt(pairs) * solver_tol overall.
    let pair_count = n * (n - 1) / 2;
    let element_tol = if pair_count == 0 {
        solver_tol
    } else {
        solver_tol / (pair_count as f64).sqrt()
    };

    while !converged && sweeps < itmax {
        let mut changed = false;

        // One **cyclic sweep** over all i>j
        for i in 1..n {
            for j in 0..i {
                let aij = a[i][j];
                if aij.abs() <= element_tol {
                    continue;
                }

                let aii = d[i];
                let ajj = d[j];

                // Stable Jacobi rotation (Golub–Van Loan)
                // tau = (ajj - aii) / (2 * aij)
                let tau = (ajj - aii) / (2.0 * aij);
                let t = {
                    // t = sign(tau) / (|tau| + sqrt(1 + tau^2))
                    // This minimizes cancellation and keeps |t| <= 1
                    let sign = if tau >= 0.0 { 1.0 } else { -1.0 };
                    sign / (tau.abs() + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = c * t;

                // Update diagonal eigenvalue estimates
                let aii_new = c * c * aii - 2.0 * s * c * aij + s * s * ajj;
                let ajj_new = s * s * aii + 2.0 * s * c * aij + c * c * ajj;
                d[i] = aii_new;
                d[j] = ajj_new;
                a[i][j] = 0.0;
                a[j][i] = 0.0;

                // Update off-diagonal rows/cols (preserve symmetry)
                for k in 0..n {
                    if k != i && k != j {
                        let aki = a[k][i];
                        let akj = a[k][j];
                        let new_ki = c * aki - s * akj;
                        let new_kj = s * aki + c * akj;
                        a[k][i] = new_ki;
                        a[i][k] = new_ki;
                        a[k][j] = new_kj;
                        a[j][k] = new_kj;
                    }
                }

                // Update eigenvectors V = V * G(i,j)
                for k in 0..n {
                    let vki = v[k][i];
                    let vkj = v[k][j];
                    v[k][i] = c * vki - s * vkj;
                    v[k][j] = s * vki + c * vkj;
                }

                changed = true;
            }
        }

        sweeps += 1;
        offn = off(&a);
        if !offn.is_finite() {
            return Err("Jacobi produced a non-finite off-diagonal norm".into());
        }
        converged = offn <= solver_tol;
        if converged {
            break;
        }
        if !changed {
            made_no_progress = true;
            break;
        }
    }

    // Sort eigenpairs if requested. This is shared by the already-converged
    // and iterated paths so diagonal inputs obey the same ordering contract.
    match iord {
        1 => sort_eigs(&mut d, &mut v, true),
        -1 => sort_eigs(&mut d, &mut v, false),
        _ => {}
    }

    let validation = validate_eigenpairs(&input, &v, &d, tol);
    if !converged {
        let reason = if made_no_progress {
            "no further rotations changed the matrix".to_string()
        } else {
            format!("iteration limit {itmax} reached after {sweeps} sweeps")
        };
        return Err(match validation {
            Ok(()) => format!(
                "Jacobi did not converge: {reason}; off-diagonal norm = {offn:.3e}"
            ),
            Err(error) => format!(
                "Jacobi did not converge: {reason}; off-diagonal norm = {offn:.3e}; {error}"
            ),
        });
    }
    validation?;

    Ok((v, d))
}

/// Verify the returned pairs against the original matrix, not against the
/// repeatedly rotated working matrix. Both checks also cover diagonal inputs
/// and the error path after iteration exhaustion.
fn validate_eigenpairs(
    input: &[Vec<f64>],
    vectors: &[Vec<f64>],
    values: &[f64],
    tol: f64,
) -> Result<(), String> {
    let n = input.len();
    if values.len() != n
        || vectors.len() != n
        || vectors.iter().any(|row| row.len() != n)
    {
        return Err("Jacobi returned inconsistently sized eigenpairs".into());
    }
    if values.iter().any(|value| !value.is_finite())
        || vectors.iter().flatten().any(|value| !value.is_finite())
    {
        return Err("Jacobi returned a non-finite eigenpair".into());
    }

    let scale = input
        .iter()
        .flatten()
        .fold(0.0_f64, |largest, value| largest.max(value.abs()));
    let roundoff = 128.0 * n as f64 * f64::EPSILON;
    // Residuals carry the matrix's units. An absolute floor such as
    // scale.max(1.0) would accept a completely wrong decomposition whenever
    // the whole problem is smaller than that floor.
    let residual_limit = (tol + roundoff) * scale;
    let orthogonality_limit = roundoff.max(1.0e-12);
    if !residual_limit.is_finite() || !orthogonality_limit.is_finite() {
        return Err("Jacobi validation tolerance is not finite".into());
    }

    let mut max_residual = 0.0_f64;
    for column in 0..n {
        for row in 0..n {
            let mut av = 0.0;
            for k in 0..n {
                av += input[row][k] * vectors[k][column];
            }
            let residual = av - values[column] * vectors[row][column];
            if !residual.is_finite() {
                return Err("Jacobi produced a non-finite eigenpair residual".into());
            }
            max_residual = max_residual.max(residual.abs());
        }
    }
    if max_residual > residual_limit {
        return Err(format!(
            "eigenpair residual {max_residual:.3e} exceeds tolerance {residual_limit:.3e}"
        ));
    }

    let mut max_orthogonality_error = 0.0_f64;
    for i in 0..n {
        for j in 0..n {
            let mut dot = 0.0;
            for k in 0..n {
                dot += vectors[k][i] * vectors[k][j];
            }
            let target = if i == j { 1.0 } else { 0.0 };
            let error = dot - target;
            if !error.is_finite() {
                return Err("Jacobi produced non-finite eigenvector orthogonality".into());
            }
            max_orthogonality_error = max_orthogonality_error.max(error.abs());
        }
    }
    if max_orthogonality_error > orthogonality_limit {
        return Err(format!(
            "eigenvector orthogonality error {max_orthogonality_error:.3e} exceeds tolerance {orthogonality_limit:.3e}"
        ));
    }
    Ok(())
}

#[inline]
fn sort_eigs(vals: &mut Vec<f64>, vecs: &mut Vec<Vec<f64>>, ascending: bool) {
    let n = vals.len();
    let mut idx = (0..n).collect::<Vec<_>>();
    if ascending {
        idx.sort_by(|&i, &j| vals[i].total_cmp(&vals[j]));
    } else {
        idx.sort_by(|&i, &j| vals[j].total_cmp(&vals[i]));
    }
    // Apply permutation: vals and columns of vecs
    let vals_old = vals.clone();
    let vecs_old = vecs.clone();
    for (k, &p) in idx.iter().enumerate() {
        vals[k] = vals_old[p];
        for r in 0..n {
            vecs[r][k] = vecs_old[r][p];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An already-converged diagonal matrix takes the same sorting and
    /// validation path as an iterated matrix.
    #[test]
    fn an_already_diagonal_matrix_is_still_sorted_as_requested() {
        let a = vec![
            vec![3.0, 0.0, 0.0],
            vec![0.0, -1.0, 0.0],
            vec![0.0, 0.0, 2.0],
        ];
        let (_v, d) = jacobi(&a, 100, 1e-10, 1).unwrap();
        assert_eq!(d, vec![-1.0, 2.0, 3.0], "ascending order requested");

        let (_v, d) = jacobi(&a, 100, 1e-10, -1).unwrap();
        assert_eq!(d, vec![3.0, 2.0, -1.0], "descending order requested");
    }

    /// The eigenvectors must be permuted with their eigenvalues, not left
    /// behind -- otherwise sorting silently mismatches pairs.
    #[test]
    fn sorting_keeps_eigenvectors_with_their_eigenvalues() {
        let a = vec![
            vec![3.0, 0.0, 0.0],
            vec![0.0, -1.0, 0.0],
            vec![0.0, 0.0, 2.0],
        ];
        let (v, d) = jacobi(&a, 100, 1e-10, 1).unwrap();
        assert_eq!(d[0], -1.0);
        assert!((v[1][0].abs() - 1.0).abs() < 1e-12, "{v:?}");
        assert!(v[0][0].abs() < 1e-12);
        assert!(v[2][0].abs() < 1e-12);
    }

    #[test]
    fn combined_off_diagonal_norm_controls_convergence() {
        // Each element is below 1e-10, but their joint norm is above it.
        // Skipping all three would confuse per-element and whole-matrix tols.
        let small = 0.75e-10;
        let a = vec![
            vec![2.0, small, small],
            vec![small, 2.0, small],
            vec![small, small, 2.0],
        ];
        jacobi(&a, 100, 1.0e-10, 1)
            .expect("the joint off-diagonal norm must be converged");
    }

    #[test]
    fn small_matrices_are_solved_and_validated_at_their_own_scale() {
        let scale = 1.0e-12;
        let a = vec![vec![scale, scale], vec![scale, scale]];
        let identity = vec![vec![1.0, 0.0], vec![0.0, 1.0]];
        let error = validate_eigenpairs(&a, &identity, &[scale, scale], 1.0e-10)
            .expect_err("the old identity-vector answer is not an eigensystem");
        assert!(error.contains("residual"), "{error}");

        let (v, d) = jacobi(&a, 100, 1.0e-10, 1).expect("small matrix eigensystem");
        assert!(d[0].abs() < 1.0e-27, "{d:?}");
        assert!((d[1] - 2.0 * scale).abs() < 1.0e-27, "{d:?}");
        for i in 0..2 {
            for j in 0..2 {
                let reconstructed = (0..2)
                    .map(|k| v[i][k] * d[k] * v[j][k])
                    .sum::<f64>();
                assert!(
                    (reconstructed - a[i][j]).abs() < 1.0e-27,
                    "({i},{j}): {reconstructed} vs {}",
                    a[i][j]
                );
            }
        }
    }

    #[test]
    fn iteration_exhaustion_is_an_error_and_still_checks_residuals() {
        let a = vec![vec![2.0, 1.0], vec![1.0, 2.0]];
        let error = jacobi(&a, 0, 1.0e-12, 1).expect_err("zero sweeps cannot diagonalize this");
        assert!(error.contains("iteration limit"), "{error}");
        assert!(error.contains("residual"), "{error}");
    }

    #[test]
    fn quality_checks_reject_bad_residuals_and_orthogonality() {
        let diagonal = vec![vec![1.0, 0.0], vec![0.0, 2.0]];
        let identity = vec![vec![1.0, 0.0], vec![0.0, 1.0]];
        let error = validate_eigenpairs(&diagonal, &identity, &[3.0, 2.0], 1.0e-12)
            .expect_err("a wrong eigenvalue must fail the residual check");
        assert!(error.contains("residual"), "{error}");

        // Scaling one eigenvector of a diagonal matrix leaves every residual
        // zero, so this isolates the independent V^T V = I check.
        let scaled = vec![vec![1.0, 0.0], vec![0.0, 2.0]];
        let error = validate_eigenpairs(&diagonal, &scaled, &[1.0, 2.0], 1.0e-12)
            .expect_err("a non-unit eigenvector must fail orthogonality");
        assert!(error.contains("orthogonality"), "{error}");
    }

    #[test]
    fn non_finite_input_is_rejected() {
        let a = vec![vec![1.0, f64::NAN], vec![f64::NAN, 2.0]];
        let error = jacobi(&a, 100, 1.0e-10, 1).expect_err("NaN is not an eigenproblem");
        assert!(error.contains("finite"), "{error}");
    }
}
