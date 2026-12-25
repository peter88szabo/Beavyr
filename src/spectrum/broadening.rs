//! Line shapes, curve sampling and `.dat` export for simulated spectra.
//!
//! Everything here is unit-agnostic: `x` is whatever the caller's axis is
//! (cm⁻¹ for IR, nm or eV for UV-Vis) and `width` is in those same units. A
//! Gaussian in nm is not a Gaussian in eV, so the caller is responsible for
//! converting its peaks into the axis it wants *before* broadening them.
//!
//! Continuous curves use the raw intensity as **peak height**, not as an
//! area-normalized density; their integrated area therefore depends on width.
//! Sticks retain the raw intensity weight. Export headers state these
//! conventions explicitly, and no axis-density Jacobian is applied implicitly.

/// How a stick spectrum is turned into a continuous curve -- or not, in the
/// `Sticks` case.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[derive(serde::Serialize, serde::Deserialize)]
pub enum BroadeningKind {
    Gaussian,
    Lorentzian,
    Voigt,
    /// No broadening at all: a vertical line at each predicted position,
    /// height equal to its raw intensity -- the theoretical stick spectrum, as
    /// opposed to a simulated experimental one.
    Sticks,
}

impl BroadeningKind {
    pub fn is_sticks(self) -> bool {
        matches!(self, BroadeningKind::Sticks)
    }

    pub fn label(self) -> &'static str {
        match self {
            BroadeningKind::Gaussian => "Gaussian",
            BroadeningKind::Lorentzian => "Lorentzian",
            BroadeningKind::Voigt => "Voigt",
            BroadeningKind::Sticks => "Sticks",
        }
    }

    /// Every variant, in the order the selectors offer them.
    pub const ALL: [BroadeningKind; 4] = [
        BroadeningKind::Gaussian,
        BroadeningKind::Lorentzian,
        BroadeningKind::Voigt,
        BroadeningKind::Sticks,
    ];
}

/// A single line-shape value at `x`, centred on `x0`, with intensity `height`
/// and characteristic `width` (interpreted per shape: Gaussian uses it as
/// sigma, Lorentzian as the half-width-at-half-maximum gamma, Voigt as both
/// via the pseudo-Voigt mixing below).
pub fn lineshape(kind: BroadeningKind, x: f64, x0: f64, height: f64, width: f64) -> f64 {
    let width = width.max(1.0e-6);
    match kind {
        BroadeningKind::Gaussian => {
            let z = (x - x0) / width;
            height * (-0.5 * z * z).exp()
        }
        BroadeningKind::Lorentzian => {
            let z = (x - x0) / width;
            height / (1.0 + z * z)
        }
        BroadeningKind::Voigt => {
            // Pseudo-Voigt: a linear mix of Gaussian and Lorentzian with the
            // same width, which is what most spectroscopy software calls a
            // practical "Voigt" profile without the cost of the true Voigt
            // convolution integral.
            0.5 * lineshape(BroadeningKind::Gaussian, x, x0, height, width)
                + 0.5 * lineshape(BroadeningKind::Lorentzian, x, x0, height, width)
        }
        // Sticks have no continuous curve -- callers branch on
        // `BroadeningKind::is_sticks` before ever reaching this function.
        BroadeningKind::Sticks => 0.0,
    }
}

/// Integrated area of one continuous peak over the whole real axis.
///
/// This test-only analytical reference checks the peak-height convention; it
/// is not a normalization applied to the curve. Gaussian uses sigma and
/// Lorentzian uses gamma (HWHM), matching [`lineshape`]. The pseudo-Voigt area
/// is the sum of its two half-weight components. Sticks have no continuous area
/// and return `None`; invalid or non-finite inputs also return `None`.
#[cfg(test)]
pub fn continuous_area(kind: BroadeningKind, height: f64, width: f64) -> Option<f64> {
    if kind.is_sticks() || !height.is_finite() || !width.is_finite() || width <= 0.0 {
        return None;
    }
    let width = width.max(1.0e-6);
    let gaussian = height * width * (2.0 * std::f64::consts::PI).sqrt();
    let lorentzian = height * width * std::f64::consts::PI;
    let area = match kind {
        BroadeningKind::Gaussian => gaussian,
        BroadeningKind::Lorentzian => lorentzian,
        BroadeningKind::Voigt => 0.5 * (gaussian + lorentzian),
        BroadeningKind::Sticks => return None,
    };
    area.is_finite().then_some(area)
}

/// The broadened curve's height at a single `x`, summed over every peak.
pub fn intensity_at(peaks: &[(f64, f64)], kind: BroadeningKind, width: f64, x: f64) -> f64 {
    peaks
        .iter()
        .map(|&(x0, height)| lineshape(kind, x, x0, height, width))
        .sum()
}

pub const MAX_SAMPLE_POINTS: usize = 2_000_001;

/// Validates peak data before plotting or export.
pub fn validate_peaks(peaks: &[(f64, f64)]) -> Result<(), String> {
    if peaks
        .iter()
        .any(|&(x, y)| !x.is_finite() || !y.is_finite())
    {
        Err("Spectrum peaks must have finite positions and intensities".into())
    } else {
        Ok(())
    }
}

/// Validates a finite, strictly increasing sampling axis with a finite span.
pub fn validate_axis(x_min: f64, x_max: f64) -> Result<(), String> {
    if !x_min.is_finite()
        || !x_max.is_finite()
        || !(x_max > x_min)
        || !(x_max - x_min).is_finite()
    {
        Err("Spectrum axis bounds must be finite with a finite, positive span".into())
    } else {
        Ok(())
    }
}

/// Samples the broadened spectrum at `n_points` evenly spaced points across
/// `[x_min, x_max]`, summing every peak's line shape. Invalid axes, non-finite
/// values, sticks, and excessive allocations are errors rather than NaN plots.
pub fn sample_spectrum(
    peaks: &[(f64, f64)],
    kind: BroadeningKind,
    width: f64,
    x_min: f64,
    x_max: f64,
    n_points: usize,
) -> Result<Vec<(f64, f64)>, String> {
    validate_peaks(peaks)?;
    validate_axis(x_min, x_max)?;
    if kind.is_sticks() {
        return Err("Stick spectra have no continuous curve to sample".into());
    }
    if !width.is_finite() || width <= 0.0 {
        return Err("Spectrum broadening width must be finite and positive".into());
    }
    let n_points = n_points.max(2);
    if n_points > MAX_SAMPLE_POINTS {
        return Err(format!(
            "Spectrum sampling requests {n_points} points; the limit is {MAX_SAMPLE_POINTS}"
        ));
    }
    (0..n_points)
        .map(|i| {
            let x = x_min + (x_max - x_min) * i as f64 / (n_points - 1) as f64;
            let y = intensity_at(peaks, kind, width, x);
            if !x.is_finite() || !y.is_finite() {
                Err("Spectrum sampling produced a non-finite axis or intensity".into())
            } else {
                Ok((x, y))
            }
        })
        .collect()
}

/// Formats a broadened spectrum as two space-separated columns (position,
/// intensity), one point per line, sampled at a fixed resolution rather than
/// the display's own point count -- so the exported `.dat` does not depend on
/// how large the plot window happened to be when it was exported.
pub fn format_spectrum_dat(
    peaks: &[(f64, f64)],
    kind: BroadeningKind,
    width: f64,
    x_min: f64,
    x_max: f64,
    resolution: f64,
) -> Result<String, String> {
    validate_axis(x_min, x_max)?;
    if !resolution.is_finite() || resolution <= 0.0 {
        return Err("Spectrum export resolution must be finite and positive".into());
    }
    let intervals = ((x_max - x_min) / resolution).round();
    if !intervals.is_finite() || intervals > (MAX_SAMPLE_POINTS - 1) as f64 {
        return Err(format!(
            "Spectrum export grid exceeds the {MAX_SAMPLE_POINTS}-point limit"
        ));
    }
    let n_points = (intervals as usize).max(1) + 1;
    let curve = sample_spectrum(peaks, kind, width, x_min, x_max, n_points)?;
    let mut out = String::new();
    for (x, y) in curve {
        out.push_str(&format!("{x:.4} {y:.8}\n"));
    }
    Ok(out)
}

/// Exports the theoretical stick spectrum as-is: one line per predicted peak,
/// the same pairs the list and the stick plot show -- no resampling grid,
/// since there is no continuous curve to resample.
pub fn format_spectrum_sticks(peaks: &[(f64, f64)]) -> String {
    let mut out = String::new();
    for &(x, y) in peaks {
        out.push_str(&format!("{x:.4} {y:.8}\n"));
    }
    out
}

/// Formats an export with its intensity and axis conventions in the file.
///
/// Broadened data are explicitly peak-height visualizations, not normalized
/// densities. Sticks remain raw intensity weights. No density Jacobian is
/// applied to either form.
#[allow(clippy::too_many_arguments)]
pub fn format_spectrum_export(
    peaks: &[(f64, f64)],
    kind: BroadeningKind,
    width: f64,
    x_min: f64,
    x_max: f64,
    resolution: f64,
    x_unit: &str,
    y_unit: &str,
) -> Result<String, String> {
    validate_peaks(peaks)?;
    let clean = |unit: &str| unit.replace(['\r', '\n'], " ");
    let x_unit = clean(x_unit);
    let y_unit = clean(y_unit);
    if x_unit.trim().is_empty() || y_unit.trim().is_empty() {
        return Err("Spectrum export units must not be empty".into());
    }
    if kind.is_sticks() {
        return Ok(format!(
            "# Stick spectrum: raw intensity weights, not a continuous density.\n\
             # No axis-density Jacobian is applied.\n\
             # x [{x_unit}]; weight [{y_unit}]\n{}",
            format_spectrum_sticks(peaks)
        ));
    }
    let data = format_spectrum_dat(peaks, kind, width, x_min, x_max, resolution)?;
    Ok(format!(
        "# Visualization only: raw intensity is peak height, not area-normalized density.\n\
         # Continuous area depends on width; no axis-density Jacobian is applied.\n\
         # Area references: Gaussian=h*sigma*sqrt(2*pi); Lorentzian=h*gamma*pi; pseudo-Voigt=their mean.\n\
         # x [{x_unit}]; peak height [{y_unit}]\n{data}"
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn format_spectrum_dat_uses_space_separated_two_columns_at_the_requested_resolution() {
        let text = format_spectrum_dat(
            &[(500.0, 10.0)],
            BroadeningKind::Gaussian,
            5.0,
            0.0,
            10.0,
            0.5,
        )
        .unwrap();
        let lines: Vec<&str> = text.lines().collect();
        // 0.0..=10.0 at 0.5 resolution: 21 points.
        assert_eq!(lines.len(), 21);
        for line in &lines {
            let cols: Vec<&str> = line.split(' ').collect();
            assert_eq!(cols.len(), 2, "expected exactly two space-separated columns: {line:?}");
            assert!(cols[0].parse::<f64>().is_ok());
            assert!(cols[1].parse::<f64>().is_ok());
        }
        // Points land exactly on the 0.5 grid: 0.0, 0.5, 1.0, ...
        let x0: f64 = lines[0].split(' ').next().unwrap().parse().unwrap();
        let x1: f64 = lines[1].split(' ').next().unwrap().parse().unwrap();
        assert!((x0 - 0.0).abs() < 1e-9);
        assert!((x1 - 0.5).abs() < 1e-9);
    }

    /// The UV-Vis export is specified at 0.1 nm, a finer grid than the IR
    /// export ever asks for -- fine enough that rounding the point count could
    /// drift the last point off the requested end of the range.
    #[test]
    fn a_tenth_of_a_nanometre_grid_lands_exactly_on_its_endpoints() {
        let text = format_spectrum_dat(
            &[(400.0, 1.0)],
            BroadeningKind::Gaussian,
            20.0,
            200.0,
            700.0,
            0.1,
        )
        .unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 5001, "200..=700 at 0.1 nm");
        let first: f64 = lines[0].split(' ').next().unwrap().parse().unwrap();
        let last: f64 = lines[5000].split(' ').next().unwrap().parse().unwrap();
        assert!((first - 200.0).abs() < 1e-6);
        assert!((last - 700.0).abs() < 1e-6);
    }

    #[test]
    fn format_spectrum_dat_reflects_the_chosen_lineshape() {
        let gaussian = format_spectrum_dat(
            &[(500.0, 10.0)], BroadeningKind::Gaussian, 5.0, 495.0, 505.0, 1.0,
        )
        .unwrap();
        let lorentzian = format_spectrum_dat(
            &[(500.0, 10.0)], BroadeningKind::Lorentzian, 5.0, 495.0, 505.0, 1.0,
        )
        .unwrap();
        assert_ne!(
            gaussian, lorentzian,
            "different line shapes must export different curves"
        );
    }

    #[test]
    fn format_spectrum_sticks_prints_the_raw_predicted_pairs_unresampled() {
        let text = format_spectrum_sticks(&[
            (259.56, 413.48),
            (1108.86, 0.00066),
            (3534.68, 101.16),
        ]);
        let lines: Vec<&str> = text.lines().collect();
        // One line per peak, not a resampled grid.
        assert_eq!(lines.len(), 3);
        for line in &lines {
            let cols: Vec<&str> = line.split(' ').collect();
            assert_eq!(cols.len(), 2);
        }
        assert!(lines[0].starts_with("259.5"));
        assert!(lines[2].starts_with("3534.6"));
        assert_eq!(
            text,
            "259.5600 413.48000000\n\
             1108.8600 0.00066000\n\
             3534.6800 101.16000000\n"
        );
    }

    #[test]
    fn format_spectrum_sticks_of_no_peaks_is_empty() {
        assert_eq!(format_spectrum_sticks(&[]), "");
    }

    #[test]
    fn sticks_lineshape_is_never_used_for_a_continuous_curve() {
        // Sticks are handled by a dedicated code path that never samples a
        // curve at all; `lineshape` itself just needs to stay exhaustive and
        // inert for this variant rather than panic.
        assert_eq!(lineshape(BroadeningKind::Sticks, 500.0, 500.0, 10.0, 5.0), 0.0);
    }

    #[test]
    fn is_sticks_identifies_only_the_sticks_variant() {
        assert!(BroadeningKind::Sticks.is_sticks());
        assert!(!BroadeningKind::Gaussian.is_sticks());
        assert!(!BroadeningKind::Lorentzian.is_sticks());
        assert!(!BroadeningKind::Voigt.is_sticks());
    }

    #[test]
    fn every_variant_is_offered_exactly_once() {
        // The selectors iterate `ALL`; a missing variant would be unreachable
        // from the UI.
        assert_eq!(BroadeningKind::ALL.len(), 4);
        for kind in BroadeningKind::ALL {
            assert_eq!(BroadeningKind::ALL.iter().filter(|&&k| k == kind).count(), 1);
        }
    }

    #[test]
    fn gaussian_peak_matches_its_height_at_the_centre() {
        let y = lineshape(BroadeningKind::Gaussian, 500.0, 500.0, 10.0, 5.0);
        assert!((y - 10.0).abs() < 1.0e-9);
    }

    #[test]
    fn lorentzian_peak_matches_its_height_at_the_centre() {
        let y = lineshape(BroadeningKind::Lorentzian, 500.0, 500.0, 10.0, 5.0);
        assert!((y - 10.0).abs() < 1.0e-9);
    }

    #[test]
    fn spectrum_sampling_places_a_visible_peak_near_each_position() {
        let peaks = [(500.0, 10.0), (1500.0, 20.0)];
        let curve = sample_spectrum(&peaks, BroadeningKind::Gaussian, 10.0, 0.0, 2000.0, 400)
            .unwrap();
        let (peak_x, peak_y) = curve.iter().cloned().fold((0.0, f64::MIN), |acc, p| {
            if p.1 > acc.1 { p } else { acc }
        });
        assert!((peak_x - 1500.0).abs() < 10.0, "peak at {peak_x}, expected near 1500");
        assert!(peak_y > 15.0);
    }

    #[test]
    fn spectrum_of_no_peaks_is_flat_zero() {
        let curve = sample_spectrum(&[], BroadeningKind::Gaussian, 10.0, 0.0, 100.0, 5)
            .unwrap();
        assert!(curve.iter().all(|&(_, y)| y == 0.0));
    }

    #[test]
    fn intensity_at_agrees_with_the_sampled_curve() {
        // The plot uses `intensity_at` for its peak markers and
        // `sample_spectrum` for the curve; if they disagreed the markers
        // would float off the line they mark.
        let peaks = [(400.0, 1.0), (410.0, 2.0)];
        let curve = sample_spectrum(&peaks, BroadeningKind::Voigt, 15.0, 300.0, 500.0, 201)
            .unwrap();
        for &(x, y) in &curve {
            let direct = intensity_at(&peaks, BroadeningKind::Voigt, 15.0, x);
            assert!((y - direct).abs() < 1.0e-12);
        }
    }

    fn trapezoid_area(curve: &[(f64, f64)]) -> f64 {
        curve
            .windows(2)
            .map(|pair| {
                let dx = pair[1].0 - pair[0].0;
                0.5 * (pair[0].1 + pair[1].1) * dx
            })
            .sum()
    }

    #[test]
    fn analytical_areas_match_independent_numerical_integration() {
        for kind in [
            BroadeningKind::Gaussian,
            BroadeningKind::Lorentzian,
            BroadeningKind::Voigt,
        ] {
            let height = 2.3;
            let width = 1.7;
            let expected = continuous_area(kind, height, width).unwrap();
            let curve = sample_spectrum(
                &[(0.0, height)],
                kind,
                width,
                -2000.0,
                2000.0,
                200_001,
            )
            .unwrap();
            let numerical = trapezoid_area(&curve);
            let relative_error = (numerical - expected).abs() / expected.abs();
            assert!(
                relative_error < 0.001,
                "{kind:?}: analytical {expected}, numerical {numerical}, relative error {relative_error}"
            );
        }
    }

    #[test]
    fn peak_height_is_not_area_normalization() {
        let narrow = continuous_area(BroadeningKind::Gaussian, 2.0, 2.0).unwrap();
        let wide = continuous_area(BroadeningKind::Gaussian, 2.0, 4.0).unwrap();
        assert!((wide / narrow - 2.0).abs() < 1.0e-12);
        assert_eq!(
            lineshape(BroadeningKind::Gaussian, 0.0, 0.0, 2.0, 2.0),
            lineshape(BroadeningKind::Gaussian, 0.0, 0.0, 2.0, 4.0)
        );
        assert_eq!(continuous_area(BroadeningKind::Sticks, 2.0, 2.0), None);
        assert_eq!(continuous_area(BroadeningKind::Gaussian, f64::NAN, 2.0), None);
    }

    #[test]
    fn export_headers_state_the_convention_without_changing_the_data() {
        let peaks = [(500.0, 2.0)];
        let text = format_spectrum_export(
            &peaks,
            BroadeningKind::Gaussian,
            5.0,
            490.0,
            510.0,
            1.0,
            "cm^-1",
            "km/mol",
        )
        .unwrap();
        assert!(text.starts_with("# Visualization only: raw intensity is peak height"));
        assert!(text.contains("no axis-density Jacobian"));
        assert!(text.contains("Area references: Gaussian=h*sigma*sqrt(2*pi)"));
        let body = text
            .lines()
            .filter(|line| !line.starts_with('#'))
            .collect::<Vec<_>>()
            .join("\n")
            + "\n";
        let raw = format_spectrum_dat(
            &peaks,
            BroadeningKind::Gaussian,
            5.0,
            490.0,
            510.0,
            1.0,
        )
        .unwrap();
        assert_eq!(body, raw);

        let sticks = format_spectrum_export(
            &peaks,
            BroadeningKind::Sticks,
            5.0,
            490.0,
            510.0,
            1.0,
            "nm",
            "oscillator strength",
        )
        .unwrap();
        assert!(sticks.starts_with("# Stick spectrum: raw intensity weights"));
        assert!(sticks.ends_with(&format_spectrum_sticks(&peaks)));
    }

    #[test]
    fn nonfinite_axes_and_excessive_grids_are_errors() {
        assert!(validate_axis(-f64::MAX, f64::MAX).is_err());
        for (x_min, x_max) in [
            (f64::NAN, 1.0),
            (0.0, f64::INFINITY),
            (f64::NEG_INFINITY, 1.0),
            (-f64::MAX, f64::MAX),
            (0.0, 0.0),
            (1.0, 0.0),
        ] {
            assert!(
                sample_spectrum(
                    &[(0.5, 1.0)],
                    BroadeningKind::Gaussian,
                    0.1,
                    x_min,
                    x_max,
                    10,
                )
                .is_err(),
                "axis {x_min}..{x_max} was accepted"
            );
        }
        assert!(sample_spectrum(
            &[(0.5, 1.0)],
            BroadeningKind::Gaussian,
            f64::NAN,
            0.0,
            1.0,
            10,
        )
        .is_err());
        assert!(sample_spectrum(
            &[(f64::NAN, 1.0)],
            BroadeningKind::Gaussian,
            0.1,
            0.0,
            1.0,
            10,
        )
        .is_err());
        assert!(sample_spectrum(
            &[(0.0, f64::MAX), (0.0, f64::MAX)],
            BroadeningKind::Gaussian,
            1.0,
            -1.0,
            1.0,
            3,
        )
        .is_err());
        assert!(format_spectrum_dat(
            &[(0.5, 1.0)],
            BroadeningKind::Gaussian,
            0.1,
            0.0,
            1.0,
            f64::NAN,
        )
        .is_err());
        assert!(format_spectrum_dat(
            &[(0.5, 1.0)],
            BroadeningKind::Gaussian,
            0.1,
            0.0,
            1.0,
            1.0e-9,
        )
        .is_err());
        assert!(format_spectrum_export(
            &[(0.5, f64::INFINITY)],
            BroadeningKind::Sticks,
            0.1,
            0.0,
            1.0,
            0.1,
            "eV",
            "f",
        )
        .is_err());
    }
}
