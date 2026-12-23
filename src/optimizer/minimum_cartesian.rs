//! Smite-style Cartesian minimum-search optimizer.
//!
//! This is intentionally separate from the legacy `geom_opt` module so both
//! optimizers can be compared side by side.

use anyhow::{bail, Result};
use ndarray::Array2;

use super::traits::Objective;

const HARTREE_TO_KJMOL: f64 = 2625.499638;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CartesianMinimumMethod {
    Bfgs,
    SteepestDescent,
    TwoPointGradient1,
    TwoPointGradient2,
}

#[derive(Debug, Clone)]
pub struct CartesianMinimumOptions {
    pub method: CartesianMinimumMethod,
    pub max_cycles: usize,
    pub energy_tol: f64,
    pub max_step: f64,
    pub rms_step: f64,
    pub max_gradient: f64,
    pub rms_gradient: f64,
    pub step_max_component: f64,
    pub min_line_search_scale: f64,
    pub verbosity: u8,
}

impl Default for CartesianMinimumOptions {
    fn default() -> Self {
        Self {
            method: CartesianMinimumMethod::Bfgs,
            max_cycles: 100,
            energy_tol: 5.0e-6,
            max_step: 4.0e-3,
            rms_step: 2.0e-3,
            max_gradient: 3.0e-4,
            rms_gradient: 1.0e-4,
            step_max_component: 0.1,
            min_line_search_scale: 1.0e-4,
            verbosity: 1,
        }
    }
}

#[derive(Debug, Clone)]
pub struct CartesianMinimumResult {
    pub x: Vec<f64>,
    pub energy: f64,
    pub gradient: Vec<f64>,
    pub converged: bool,
    pub cycles: usize,
    pub message: String,
    pub trajectory: Vec<Vec<f64>>,
    pub trajectory_energies: Vec<f64>,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

fn rms(a: &[f64]) -> f64 {
    if a.is_empty() {
        0.0
    } else {
        norm(a) / (a.len() as f64).sqrt()
    }
}

fn max_abs(a: &[f64]) -> f64 {
    a.iter().fold(0.0, |m, v| m.max(v.abs()))
}

fn print_header(opts: &CartesianMinimumOptions) {
    println!(" Energy Change:   {} Eh", sci2(opts.energy_tol));
    println!(" Max. Gradient:   {} Eh/bohr", sci2(opts.max_gradient));
    println!(" RMS Gradient:    {} Eh/bohr", sci2(opts.rms_gradient));
    println!(" Max Step:        {} bohr", sci2(opts.max_step));
    println!(" RMS Step:        {} bohr", sci2(opts.rms_step));
    println!();

    let header_line = format!(
        "{:<5} {:>18} {:>18} {:>11} {:>11} {:>11} {:>11}",
        "step", "E[Eh]", "dE[kJ/mol]", "max_step", "rms_step", "max_grad", "rms_grad"
    );
    print_threshold_guide(
        opts.energy_tol,
        opts.max_step,
        opts.rms_step,
        opts.max_gradient,
        opts.rms_gradient,
        &header_line,
    );
    println!("{header_line}");
}

fn sci2(value: f64) -> String {
    let raw = format!("{value:.2e}");
    let Some((mantissa, exponent)) = raw.split_once('e') else {
        return raw;
    };
    let exponent = exponent.parse::<i32>().unwrap_or(0);
    format!("{mantissa}e{exponent:+03}")
}

fn format_threshold_guide_value(value: f64) -> String {
    sci2(value)
}

fn place_centered_text(line: &mut Vec<char>, center: f64, text: &str) {
    let mut start = (center - (text.len().saturating_sub(1) as f64) / 2.0).round() as isize;
    if start < 0 {
        start = 0;
    }
    let start = start as usize;
    let end = start + text.len();
    if end > line.len() {
        line.extend(std::iter::repeat(' ').take(end - line.len()));
    }
    for (idx, ch) in text.chars().enumerate() {
        line[start + idx] = ch;
    }
}

fn print_threshold_guide(
    energy_tol: f64,
    max_step: f64,
    rms_step: f64,
    max_gradient: f64,
    rms_gradient: f64,
    header_line: &str,
) {
    let values = [
        format_threshold_guide_value(energy_tol * HARTREE_TO_KJMOL),
        format_threshold_guide_value(max_step),
        format_threshold_guide_value(rms_step),
        format_threshold_guide_value(max_gradient),
        format_threshold_guide_value(rms_gradient),
    ];
    let columns = ["dE[kJ/mol]", "max_step", "rms_step", "max_grad", "rms_grad"];
    let mut centers = Vec::with_capacity(columns.len());
    for column in columns {
        if let Some(start) = header_line.find(column) {
            centers.push(start as f64 + (column.len().saturating_sub(1) as f64) / 2.0);
        }
    }

    let mut value_line: Vec<char> = vec![' '; header_line.len()];
    let mut arrow_bar_line: Vec<char> = vec![' '; header_line.len()];
    let mut arrow_line: Vec<char> = vec![' '; header_line.len()];
    let prefix = "Threshold Values:";
    for (idx, ch) in prefix.chars().enumerate() {
        if idx < value_line.len() {
            value_line[idx] = ch;
        }
    }
    for (center, value) in centers.iter().zip(values.iter()) {
        place_centered_text(&mut value_line, *center, value);
        place_centered_text(&mut arrow_bar_line, *center, "|");
        place_centered_text(&mut arrow_line, *center, "V");
    }
    println!("{}", value_line.iter().collect::<String>().trim_end());
    println!("{}", arrow_bar_line.iter().collect::<String>().trim_end());
    println!("{}", arrow_line.iter().collect::<String>().trim_end());
}

fn center_with_fill(text: &str, width: usize, fill: char) -> String {
    if text.len() >= width {
        return text.to_string();
    }
    let pad = width - text.len();
    let left = pad / 2;
    let right = pad - left;
    format!(
        "{}{}{}",
        fill.to_string().repeat(left),
        text,
        fill.to_string().repeat(right)
    )
}

fn print_optimization_status(converged: bool, message: &str) {
    let status = if converged {
        "CONVERGED"
    } else {
        "NOT CONVERGED"
    };
    let status_text = format!(" {status} ");
    let width = (status_text.len() + 8).max(message.len());
    let bar = "=".repeat(width);
    println!();
    println!("{bar}");
    println!("{}", center_with_fill(&status_text, width, '*'));
    if !message.is_empty() {
        println!("{message}");
    }
    println!("{bar}");
    println!();
}

pub fn step_limit(step: &mut [f64], max_component: f64) {
    if step.is_empty() || max_component <= 0.0 {
        return;
    }
    let stpmax = (step.len() as f64) * max_component;
    let nrm = norm(step);
    if nrm > stpmax && nrm > 0.0 {
        let scale = stpmax / nrm;
        for v in step.iter_mut() {
            *v *= scale;
        }
    }
    let largest = max_abs(step);
    if largest > max_component && largest > 0.0 {
        let scale = max_component / largest;
        for v in step.iter_mut() {
            *v *= scale;
        }
    }
}

fn converged(
    energy_change: f64,
    step: &[f64],
    grad: &[f64],
    opts: &CartesianMinimumOptions,
) -> bool {
    max_abs(grad) <= opts.max_gradient
        && rms(grad) <= opts.rms_gradient
        && max_abs(step) <= opts.max_step
        && rms(step) <= opts.rms_step
        && energy_change.abs() <= opts.energy_tol
}

fn mat_vec(a: &Array2<f64>, x: &[f64]) -> Vec<f64> {
    let (nr, nc) = a.dim();
    let mut out = vec![0.0; nr];
    for i in 0..nr {
        for j in 0..nc {
            out[i] += a[(i, j)] * x[j];
        }
    }
    out
}

fn bfgs_inverse_update(h_inv: &mut Array2<f64>, step: &[f64], y: &[f64]) {
    let ys = dot(y, step);
    if ys <= 1.0e-14 {
        return;
    }
    let n = step.len();
    let rho = 1.0 / ys;
    // Expand (I-rho*s*yᵀ) H (I-rho*y*sᵀ) + rho*s*sᵀ.
    // H is symmetric. One matrix-vector product and a rank-two update cost
    // O(n²), instead of the two O(n³) matrix products previously used here.
    let hy = mat_vec(h_inv, y);
    let factor = rho * (1.0 + rho * dot(y, &hy));
    let mut updated = h_inv.clone();
    for i in 0..n {
        for j in 0..n {
            updated[(i, j)] +=
                factor * step[i] * step[j] - rho * (step[i] * hy[j] + hy[i] * step[j]);
        }
    }
    if updated.iter().all(|v| v.is_finite()) {
        *h_inv = updated;
    }
}

struct AcceptedStep {
    x: Vec<f64>,
    energy: f64,
    gradient: Vec<f64>,
    displacement: Vec<f64>,
}

fn line_search_cartesian<O: Objective>(
    obj: &mut O,
    x: &[f64],
    energy: f64,
    step: &[f64],
    opts: &CartesianMinimumOptions,
) -> Result<Option<AcceptedStep>> {
    let mut scale = 1.0;
    while scale >= opts.min_line_search_scale {
        let trial_x: Vec<f64> = x
            .iter()
            .zip(step.iter())
            .map(|(xi, si)| xi + scale * si)
            .collect::<Vec<_>>();
        if trial_x.iter().any(|v| !v.is_finite()) {
            bail!("Non-finite Cartesian trial geometry");
        }
        let mut gradient = vec![0.0; x.len()];
        let trial_energy = obj.energy_gradient(&trial_x, &mut gradient)?;
        if !trial_energy.is_finite() || gradient.iter().any(|g| !g.is_finite()) {
            bail!("Non-finite energy or gradient during the Cartesian line search");
        }
        if trial_energy <= energy {
            let displacement: Vec<_> = step.iter().map(|v| scale * v).collect();
            if trial_energy < energy || converged(0.0, &displacement, &gradient, opts) {
                return Ok(Some(AcceptedStep {
                    x: trial_x,
                    energy: trial_energy,
                    gradient,
                    displacement,
                }));
            }
        }
        scale *= 0.5;
    }
    Ok(None)
}

pub fn minimize_cartesian<O: Objective>(
    mut x: Vec<f64>,
    obj: &mut O,
    opts: CartesianMinimumOptions,
) -> Result<CartesianMinimumResult> {
    if x.is_empty() || x.len() % 3 != 0 {
        bail!("Cartesian optimizer requires a non-empty 3N coordinate vector");
    }
    if !(opts.min_line_search_scale > 0.0 && opts.min_line_search_scale <= 1.0) {
        bail!("Invalid minimum line-search scale");
    }
    let ndim = x.len();
    let mut h_inv = Array2::<f64>::eye(ndim);
    let mut grad = vec![0.0; ndim];
    let mut energy = obj.energy_gradient(&x, &mut grad)?;
    if !energy.is_finite() || grad.iter().any(|g| !g.is_finite()) {
        bail!("Non-finite energy or gradient at the starting geometry");
    }
    let mut previous_x: Option<Vec<f64>> = None;
    let mut previous_grad: Option<Vec<f64>> = None;
    let mut trajectory = vec![x.clone()];
    let mut trajectory_energies = vec![energy];

    if opts.verbosity > 0 {
        print_header(&opts);
    }

    let mut message = "Maximum optimization steps reached without convergence.";
    for cycle in 1..=opts.max_cycles {
        let mut step: Vec<f64> = match opts.method {
            CartesianMinimumMethod::SteepestDescent => {
                grad.iter().map(|g| -0.7 * g).collect::<Vec<_>>()
            }
            CartesianMinimumMethod::TwoPointGradient1
            | CartesianMinimumMethod::TwoPointGradient2 => {
                if let (Some(px), Some(pg)) = (&previous_x, &previous_grad) {
                    let dg: Vec<f64> = grad
                        .iter()
                        .zip(pg.iter())
                        .map(|(g, p)| g - p)
                        .collect::<Vec<_>>();
                    let dx: Vec<f64> = x
                        .iter()
                        .zip(px.iter())
                        .map(|(xi, pi)| xi - pi)
                        .collect::<Vec<_>>();
                    let denom1 = dot(&dg, &dg);
                    let denom2 = dot(&dg, &dx);
                    let alpha = match opts.method {
                        CartesianMinimumMethod::TwoPointGradient1 => {
                            if denom1.abs() > 1.0e-16 {
                                denom2 / denom1
                            } else {
                                0.7
                            }
                        }
                        _ => {
                            if denom2.abs() > 1.0e-16 {
                                dot(&dx, &dx) / denom2
                            } else {
                                0.7
                            }
                        }
                    };
                    // Negative curvature would turn either two-point step uphill.
                    let alpha = if alpha > 0.0 && alpha.is_finite() {
                        alpha
                    } else {
                        0.7
                    };
                    grad.iter().map(|g| -alpha * g).collect::<Vec<_>>()
                } else {
                    grad.iter().map(|g| -0.7 * g).collect::<Vec<_>>()
                }
            }
            CartesianMinimumMethod::Bfgs => mat_vec(&h_inv, &grad)
                .into_iter()
                .map(|v| -v)
                .collect::<Vec<_>>(),
        };
        step_limit(&mut step, opts.step_max_component);

        let Some(AcceptedStep {
            x: trial_x,
            energy: trial_energy,
            gradient: trial_grad,
            displacement: accepted_step,
        }) = line_search_cartesian(obj, &x, energy, &step, &opts)?
        else {
            message = "No downhill Cartesian step found. Kept the last accepted geometry.";
            break;
        };
        let energy_change = trial_energy - energy;

        if opts.verbosity > 0 {
            println!(
                "{:5} {:18.8} {:18.6} {:>11} {:>11} {:>11} {:>11}",
                cycle,
                trial_energy,
                energy_change * HARTREE_TO_KJMOL,
                sci2(max_abs(&accepted_step)),
                sci2(rms(&accepted_step)),
                sci2(max_abs(&trial_grad)),
                sci2(rms(&trial_grad))
            );
        }

        if opts.method == CartesianMinimumMethod::Bfgs {
            let y: Vec<f64> = trial_grad
                .iter()
                .zip(grad.iter())
                .map(|(g, og)| g - og)
                .collect::<Vec<_>>();
            bfgs_inverse_update(&mut h_inv, &accepted_step, &y);
        }

        previous_x = Some(x);
        previous_grad = Some(grad);
        x = trial_x;
        energy = trial_energy;
        grad = trial_grad;
        trajectory.push(x.clone());
        trajectory_energies.push(energy);

        if converged(energy_change, &accepted_step, &grad, &opts) {
            if opts.verbosity > 0 {
                print_optimization_status(true, "Convergence reached.");
            }
            return Ok(CartesianMinimumResult {
                x,
                energy,
                gradient: grad,
                converged: true,
                cycles: cycle,
                message: "Convergence reached.".to_string(),
                trajectory,
                trajectory_energies,
            });
        }
    }

    if opts.verbosity > 0 {
        print_optimization_status(false, message);
    }

    Ok(CartesianMinimumResult {
        x,
        energy,
        gradient: grad,
        converged: false,
        cycles: trajectory.len() - 1,
        message: message.to_string(),
        trajectory,
        trajectory_energies,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exhausted_cartesian_search_keeps_only_accepted_steps() {
        struct Uphill;
        impl Objective for Uphill {
            fn energy(&mut self, x: &[f64]) -> Result<f64> {
                Ok(x[0].abs())
            }
            fn gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<()> {
                if x[0] == 0.0 {
                    grad[0] = 1.0;
                }
                Ok(())
            }
        }
        let opts = CartesianMinimumOptions {
            verbosity: 0,
            max_cycles: 2,
            min_line_search_scale: 1e-5,
            ..Default::default()
        };
        let r = minimize_cartesian(vec![0.; 3], &mut Uphill, opts).unwrap();
        assert!(!r.converged);
        assert!(r.message.contains("No downhill Cartesian step"));
        assert_eq!(r.x, [0.; 3]);
        assert_eq!(r.trajectory_energies, [0.]);
        assert_eq!(r.cycles, 0);
    }

    #[test]
    fn rank_two_bfgs_matches_dense_formula_and_secant_condition() {
        for n in [2, 7, 25] {
            let mut h = Array2::from_shape_fn((n, n), |(i, j)| {
                if i == j {
                    2.0 + i as f64 * 0.1
                } else {
                    0.01 * (i + j) as f64
                }
            });
            let s: Vec<_> = (0..n).map(|i| 0.1 + i as f64 * 0.03).collect();
            let y: Vec<_> = (0..n).map(|i| 0.2 + i as f64 * 0.01).collect();
            let rho = 1.0 / dot(&s, &y);
            let left =
                Array2::from_shape_fn((n, n), |(i, j)| f64::from(i == j) - rho * s[i] * y[j]);
            let right =
                Array2::from_shape_fn((n, n), |(i, j)| f64::from(i == j) - rho * y[i] * s[j]);
            let expected = left.dot(&h).dot(&right)
                + Array2::from_shape_fn((n, n), |(i, j)| rho * s[i] * s[j]);
            bfgs_inverse_update(&mut h, &s, &y);
            for (actual, expected) in h.iter().zip(expected.iter()) {
                assert!((actual - expected).abs() < 1e-12);
            }
            for (actual, expected) in mat_vec(&h, &y).iter().zip(&s) {
                assert!((actual - expected).abs() < 1e-12);
            }
            let before = h.clone();
            bfgs_inverse_update(&mut h, &s, &y.iter().map(|v| -v).collect::<Vec<_>>());
            assert_eq!(h, before);
        }
    }

    struct HarmonicCartesian {
        target: Vec<f64>,
    }

    impl Objective for HarmonicCartesian {
        fn energy(&mut self, x: &[f64]) -> Result<f64> {
            Ok(0.5
                * x.iter()
                    .zip(self.target.iter())
                    .map(|(xi, ti)| (xi - ti) * (xi - ti))
                    .sum::<f64>())
        }

        fn gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<()> {
            for ((g, xi), ti) in grad.iter_mut().zip(x.iter()).zip(self.target.iter()) {
                *g = xi - ti;
            }
            Ok(())
        }
    }

    #[test]
    fn cartesian_bfgs_minimizes_harmonic_objective() {
        let mut obj = HarmonicCartesian {
            target: vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
        };
        let opts = CartesianMinimumOptions {
            verbosity: 0,
            max_gradient: 1.0e-8,
            rms_gradient: 1.0e-8,
            max_step: 1.0e-8,
            rms_step: 1.0e-8,
            energy_tol: 1.0e-12,
            ..Default::default()
        };
        let res = minimize_cartesian(vec![0.3, 0.0, 0.0, 1.4, 0.0, 0.0], &mut obj, opts).unwrap();
        assert!(res.converged);
        assert!(res.energy < 1.0e-14);
    }
}
