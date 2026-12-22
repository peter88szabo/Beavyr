use super::input::Request;
use serde::Deserialize;
use std::{
    fs,
    process::{Command, Stdio},
    sync::{
        atomic::{AtomicBool, Ordering},
        Arc,
    },
    time::{Duration, Instant},
};

#[derive(Debug, Deserialize)]
pub(super) struct Prediction {
    pub hydrogen: usize,
    pub value: Option<f64>,
    pub error: Option<String>,
    #[serde(default)]
    pub rule_smiles: Option<String>,
    #[serde(skip)]
    pub rule: bool,
}
#[derive(Debug, Deserialize)]
pub(super) struct Response {
    pub rows: Vec<Prediction>,
    pub inferred: bool,
    pub error: Option<String>,
}

pub(super) fn parse(text: &str, requested: &[usize]) -> Result<Response, String> {
    let mut response: Response =
        serde_json::from_str(text).map_err(|e| format!("Invalid predictor response: {e}"))?;
    if let Some(error) = &response.error {
        return Err(error.clone());
    }
    if response.rows.len() != requested.len()
        || response.rows.iter().zip(requested).any(|(r, h)| {
            r.hydrogen != *h
                || r.value.is_some_and(|v| !v.is_finite())
                || [
                    r.value.is_some(),
                    r.error.is_some(),
                    r.rule_smiles.is_some(),
                ]
                .into_iter()
                .filter(|b| *b)
                .count()
                    != 1
        })
    {
        return Err("Predictor returned inconsistent site identities or results.".into());
    }
    for row in &mut response.rows {
        if let Some(smiles) = row.rule_smiles.take() {
            row.rule = true;
            match base_rule(&smiles) {
                Ok(value) => row.value = Some(value),
                Err(e) => row.error = Some(e),
            }
        }
    }
    Ok(response)
}

fn base_rule(smiles: &str) -> Result<f64, String> {
    let mol = chematic_smiles::parse(smiles)
        .map_err(|e| format!("Conjugate base could not be read: {e:?}"))?;
    chematic_chem::predict_pka(&mol)
        .into_iter()
        .find(|s| {
            s.site_type == chematic_chem::PkaSiteType::Base
                && mol.atom(s.atom_idx).atom_map == Some(1)
        })
        .map(|s| s.pka)
        .ok_or_else(|| "No functional-group estimate for this protonated site.".into())
}

pub(super) fn run(
    python: &str,
    request: Request,
    cancel: Arc<AtomicBool>,
) -> Result<Response, String> {
    if cancel.load(Ordering::Relaxed) {
        return Err("Cancelled.".into());
    }
    let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(
        &std::env::temp_dir().join("beavyr-pka"),
    )?;
    let result = (|| {
        fs::write(dir.join("predict.py"), include_str!("bridge.py")).map_err(|e| e.to_string())?;
        fs::write(
            dir.join("request.json"),
            serde_json::to_vec(&request).map_err(|e| e.to_string())?,
        )
        .map_err(|e| e.to_string())?;
        let log = fs::File::create(dir.join("predictor.log")).map_err(|e| e.to_string())?;
        let mut command = Command::new(python);
        command
            .arg(dir.join("predict.py"))
            .arg(dir.join("request.json"))
            .arg(dir.join("result.json"))
            .current_dir(&dir)
            .stdin(Stdio::null())
            .stdout(Stdio::from(log.try_clone().map_err(|e| e.to_string())?))
            .stderr(Stdio::from(log));
        for key in [
            "OMP_NUM_THREADS",
            "MKL_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "NUMEXPR_NUM_THREADS",
        ] {
            command.env(key, request.cores.to_string());
        }
        command.env("CUDA_VISIBLE_DEVICES", "");
        #[cfg(unix)]
        {
            use std::os::unix::process::CommandExt;
            command.process_group(0);
        }
        let mut child = command
            .spawn()
            .map_err(|e| format!("Cannot run {python}: {e}. Check Backend setup."))?;
        let start = Instant::now();
        let status = loop {
            if cancel.load(Ordering::Relaxed) || start.elapsed() > Duration::from_secs(120) {
                let _ = child.kill();
                let _ = child.wait();
                return Err(if cancel.load(Ordering::Relaxed) {
                    "Cancelled.".into()
                } else {
                    "Prediction exceeded two minutes. Check the Python environment.".into()
                });
            }
            match child.try_wait() {
                Ok(Some(s)) => break s,
                Ok(None) => {}
                Err(e) => {
                    let _ = child.kill();
                    let _ = child.wait();
                    return Err(e.to_string());
                }
            }
            std::thread::sleep(Duration::from_millis(50));
        };
        if !status.success() {
            let log = fs::read_to_string(dir.join("predictor.log")).unwrap_or_default();
            let tail = log
                .lines()
                .rev()
                .take(8)
                .collect::<Vec<_>>()
                .into_iter()
                .rev()
                .collect::<Vec<_>>()
                .join("\n");
            return Err(format!("Predictor failed using {python}:\n{tail}"));
        }
        let text = fs::read_to_string(dir.join("result.json"))
            .map_err(|e| format!("No predictor result: {e}"))?;
        parse(&text, &request.hydrogens).map_err(|e| format!("{e}\nPython: {python}"))
    })();
    let _ = fs::remove_dir_all(&dir);
    result
}
