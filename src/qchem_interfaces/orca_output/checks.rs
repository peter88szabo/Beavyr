//! Diagnostics for the final structure. A converged optimization can still
//! end on a saddle point. The reference determinant also has its own spin,
//! independent of any post-SCF energy which follows it.
use super::{number, Output};

#[derive(Debug, Clone, Copy)]
pub(crate) struct SpinContamination {
    pub reference: &'static str,
    pub line: usize,
    pub observed: f64,
    pub ideal: Option<f64>,
}

impl SpinContamination {
    /// Read the reference expectation, never an excited-state "STATE ... <S**2>".
    /// ORCA labels the UKS block "UHF" too, with a specific DFT caveat.
    pub(super) fn read(
        lines: &[&str],
        line: usize,
        multiplicity: Option<i32>,
        dft: bool,
    ) -> Option<Self> {
        let raw = lines[line - 1].trim();
        let value = raw
            .split_once('>')?
            .1
            .trim_start_matches([' ', '\t', ':', '=']);
        let observed = number(value.split_whitespace().next()?).filter(|&x| x >= 0.0)?;
        let mut reference = "SCF reference";
        for prev in lines[..line - 1].iter().rev().take(10) {
            let prev = prev.trim().to_ascii_uppercase();
            if prev == "UKS SPIN CONTAMINATION" || prev.contains("IN A DFT CALCULATION") {
                reference = "UKS reference";
                break;
            }
            if prev == "UHF SPIN CONTAMINATION" {
                reference = if dft {
                    "UKS reference"
                } else {
                    "UHF reference"
                };
                break;
            }
            if prev.starts_with("EXPECTATION VALUE") || prev.starts_with("CARTESIAN COORDINATES") {
                break;
            }
        }
        let printed = lines[line..]
            .iter()
            .take(3)
            .map(|s| s.trim())
            .find(|s| !s.is_empty())
            .filter(|s| s.to_ascii_uppercase().starts_with("IDEAL VALUE"))
            .and_then(|s| s.rsplit_once(':'))
            .and_then(|(_, rhs)| number(rhs.split_whitespace().next()?))
            .filter(|&x| x >= 0.0);
        let ideal = printed.or_else(|| {
            let s = (f64::from(multiplicity?) - 1.0) / 2.0;
            Some(s * (s + 1.0))
        });
        Some(Self {
            reference,
            line,
            observed,
            ideal,
        })
    }

    pub fn deviation(self) -> Option<f64> {
        Some(self.observed - self.ideal?)
    }

    /// A screening heuristic, not a test of wavefunction quality. A singlet
    /// has a zero target, so use an absolute threshold in that case.
    pub fn large(self) -> bool {
        self.ideal.is_some_and(|ideal| {
            let limit = if ideal == 0.0 { 0.10 } else { 0.10 * ideal };
            (self.observed - ideal).abs() + 1e-12 >= limit
        })
    }

    pub fn values(self) -> String {
        match self.ideal {
            Some(ideal) => format!("<S²> {:.6} · ideal {ideal:.6}", self.observed),
            None => format!("<S²> {:.6} · ideal unavailable", self.observed),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Optimization {
    Minimum,
    TransitionState,
}

impl Optimization {
    /// Only read actual directives in the input echo. ORCA's credits list
    /// NEB-TS and other methods even for an ordinary single point.
    pub(super) fn input(entry: &str) -> Option<Self> {
        let entry = entry.split('#').next()?.trim().to_ascii_uppercase();
        let simple = entry.starts_with('!');
        let fields = entry.trim_start_matches('!').split_whitespace();
        let mut kind = None;
        let mut previous = "";
        for token in fields {
            if previous == "TS_SEARCH" && !matches!(token, "FALSE" | "NONE" | "OFF" | "0") {
                return Some(Self::TransitionState);
            }
            if simple || previous == "RUNTYP" {
                match token {
                    "OPTTS" | "TSOPT" | "NEB-TS" | "FAST-NEB-TS" | "LOOSE-NEB-TS"
                    | "TIGHT-NEB-TS" | "ZOOM-NEB-TS" => return Some(Self::TransitionState),
                    "OPT" | "COPT" | "LOOSEOPT" | "NORMALOPT" | "TIGHTOPT" | "VERYTIGHTOPT" => {
                        kind = Some(Self::Minimum);
                    }
                    _ => {}
                }
            }
            previous = token;
        }
        kind
    }
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct ModeCheck {
    pub kind: Optimization,
    pub imaginary: Option<usize>,
}

impl ModeCheck {
    pub fn excessive(self) -> bool {
        let expected = usize::from(self.kind == Optimization::TransitionState);
        self.imaginary.is_some_and(|n| n > expected)
    }

    pub fn message(self) -> String {
        match (self.kind, self.imaginary) {
            (_, None) => "Imaginary frequencies unchecked. A complete frequency table for the final geometry is missing.".into(),
            (Optimization::Minimum, Some(0)) => "No imaginary frequencies".into(),
            (Optimization::Minimum, Some(1)) => {
                "1 imaginary frequency. A minimum should have none.".into()
            }
            (Optimization::Minimum, Some(n)) => {
                format!("{n} imaginary frequencies. A minimum should have none.")
            }
            (Optimization::TransitionState, Some(0)) => {
                "No imaginary frequency. The transition state is unconfirmed.".into()
            }
            (Optimization::TransitionState, Some(1)) => {
                "1 imaginary frequency, as expected for a transition state".into()
            }
            (Optimization::TransitionState, Some(n)) => {
                format!("{n} imaginary frequencies. A transition state should have one.")
            }
        }
    }
}

impl Output {
    pub fn mode_check(&self) -> Option<ModeCheck> {
        let kind = self.optimization?;
        self.geometry.as_ref()?;
        let imaginary = self
            .frequencies
            .as_ref()
            .filter(|freq| !freq.incomplete() && self.matching_frequencies())
            .map(|freq| freq.rows.iter().filter(|row| row.cm1 < 0.0).count());
        Some(ModeCheck { kind, imaginary })
    }

    pub(super) fn finish_checks(&mut self) {
        if let Some((spin, delta)) = self
            .spin
            .filter(|s| s.large())
            .and_then(|s| Some((s, s.deviation()?)))
        {
            self.diagnostic(
                spin.line,
                false,
                format!(
                    "Beavyr detected large spin contamination in the {} (Δ = {delta:+.6}).",
                    spin.reference
                ),
            );
        }
        if let (Some(check), Some(freq)) = (
            self.mode_check().filter(|c| c.excessive()),
            &self.frequencies,
        ) {
            self.diagnostic(
                freq.line,
                false,
                format!("Beavyr frequency check. {}", check.message()),
            );
        }
    }
}
