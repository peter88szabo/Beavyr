//! Read-only pKa predictions for chosen explicit hydrogens.
mod backend;
mod input;
#[cfg(test)]
mod tests;
mod ui;
use crate::molecule::Molecule;
use bevy::prelude::Resource;
use input::Snapshot;
use std::{
    path::PathBuf,
    sync::{
        atomic::{AtomicBool, Ordering},
        Arc,
    },
};
pub use ui::window;

#[derive(Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Config {
    pub python: String,
    pub source: String,
    pub cores: usize,
}
impl Default for Config {
    fn default() -> Self {
        let programs = std::env::var_os("HOME")
            .map(PathBuf::from)
            .unwrap_or_default()
            .join("Programs");
        let python = programs.join("Beavyr-pka-env").join(if cfg!(windows) {
            "Scripts/python.exe"
        } else {
            "bin/python"
        });
        Self {
            python: if python.is_file() {
                python.to_string_lossy().into()
            } else {
                "python3".into()
            },
            source: programs.join("MolGpKa").to_string_lossy().into(),
            cores: 1,
        }
    }
}
pub(super) struct Row {
    hydrogen: usize,
    donor: usize,
    selected: bool,
    result: Option<Result<f64, String>>,
    rule: bool,
}
struct Job {
    handle: Option<std::thread::JoinHandle<Result<backend::Response, String>>>,
    cancel: Arc<AtomicBool>,
    source: Snapshot,
    charge: i32,
    config: Config,
}
impl Drop for Job {
    fn drop(&mut self) {
        self.cancel.store(true, Ordering::Relaxed);
    }
}
#[derive(Resource, Default)]
pub struct State {
    config: Config,
    configured: bool,
    source: Option<Snapshot>,
    rows: Vec<Row>,
    charge: i32,
    ids: String,
    message: Option<String>,
    inferred: bool,
    job: Option<Job>,
}
impl State {
    fn update(&mut self, mol: &Molecule) {
        if self.source.as_ref().is_none_or(|s| !s.matches(mol)) {
            let changed_atoms = self.source.as_ref().is_some_and(|s| !s.same_atoms(mol));
            if changed_atoms {
                self.rows.clear();
                self.ids.clear();
            }
            self.invalidate();
            if self.source.is_some() {
                self.message = Some("Structure changed — estimate again.".into());
            }
            self.source = Some(Snapshot::new(mol));
            if changed_atoms || self.rows.is_empty() {
                self.charge = mol.topology.as_ref().and_then(|t| t.charge()).unwrap_or(0);
            }
        }
        if self
            .job
            .as_ref()
            .is_some_and(|j| j.handle.as_ref().is_some_and(|h| h.is_finished()))
        {
            let mut job = self.job.take().unwrap();
            let handle = job.handle.take().unwrap();
            if !job.source.matches(mol) || job.charge != self.charge || job.config != self.config {
                let _ = handle.join();
                self.message =
                    Some("Structure or settings changed; outdated predictions discarded.".into());
                return;
            }
            match handle.join() {
                Ok(Ok(response)) => {
                    self.inferred = response.inferred;
                    for prediction in response.rows {
                        if let Some(row) = self
                            .rows
                            .iter_mut()
                            .find(|r| r.hydrogen == prediction.hydrogen)
                        {
                            row.result = Some(match prediction.value {
                                Some(v) => Ok(v),
                                None => {
                                    Err(prediction.error.unwrap_or_else(|| "No estimate.".into()))
                                }
                            });
                            row.rule = prediction.rule;
                        }
                    }
                    self.message = None;
                }
                Ok(Err(e)) => self.message = Some(e),
                Err(_) => self.message = Some("Prediction worker failed.".into()),
            }
        }
    }
    fn add(
        &mut self,
        mol: &Molecule,
        atoms: impl IntoIterator<Item = usize>,
    ) -> Result<(), String> {
        let bonds = input::connectivity(mol)?;
        let mut hs = std::collections::BTreeSet::new();
        for i in atoms {
            if i >= mol.atoms.len() {
                return Err(format!("Atom {} does not exist.", i + 1));
            }
            if mol.atoms[i] == "H" {
                hs.insert(i);
            } else {
                for &(a, b, _) in &bonds {
                    if a == i && mol.atoms[b] == "H" {
                        hs.insert(b);
                    }
                    if b == i && mol.atoms[a] == "H" {
                        hs.insert(a);
                    }
                }
            }
        }
        if hs.is_empty() {
            return Err("Pick a hydrogen, or an atom with explicit attached hydrogens.".into());
        }
        let candidates = hs
            .into_iter()
            .map(|h| input::donor(mol, h).map(|d| (h, d)))
            .collect::<Result<Vec<_>, _>>()?;
        for (hydrogen, donor) in candidates {
            if !self.rows.iter().any(|r| r.hydrogen == hydrogen) {
                self.rows.push(Row {
                    hydrogen,
                    donor,
                    selected: true,
                    result: None,
                    rule: false,
                });
            }
        }
        self.rows.sort_by_key(|r| r.hydrogen);
        self.message = None;
        Ok(())
    }
    fn start(&mut self, mol: &Molecule) {
        if self.job.is_some() {
            return;
        }
        let hydrogens = self
            .rows
            .iter()
            .filter(|r| r.selected)
            .map(|r| r.hydrogen)
            .collect();
        let request = match input::request(
            mol,
            hydrogens,
            self.charge,
            &self.config.source,
            self.config.cores,
        ) {
            Ok(r) => r,
            Err(e) => {
                self.message = Some(e);
                return;
            }
        };
        let cancel = Arc::new(AtomicBool::new(false));
        let worker_cancel = cancel.clone();
        let python = self.config.python.clone();
        match std::thread::Builder::new()
            .name("pka-predictor".into())
            .spawn(move || backend::run(&python, request, worker_cancel))
        {
            Ok(handle) => {
                self.job = Some(Job {
                    handle: Some(handle),
                    cancel,
                    source: Snapshot::new(mol),
                    charge: self.charge,
                    config: self.config.clone(),
                });
                self.message = None;
            }
            Err(e) => self.message = Some(format!("Cannot start predictor: {e}")),
        }
    }
    fn invalidate(&mut self) {
        for row in &mut self.rows {
            row.result = None;
        }
        self.inferred = false;
    }
    fn report(&self, mol: &Molecule) -> String {
        let mut out=format!("Selected-proton aqueous pKa estimates — MolGpKa / chematic-chem group rules\nStarting charge: {}\nEach row removes one H+ from the current protonation state.\n",self.charge);
        if self.inferred {
            out.push_str("Provisional: bond orders/formal charges inferred.\n");
        }
        for row in &self.rows {
            let result = match &row.result {
                Some(Ok(v)) => format!("{v:.1}"),
                Some(Err(e)) => format!("No estimate: {e}"),
                None => "Not estimated".into(),
            };
            out.push_str(&format!(
                "H{} on {}{}: {result} ({})\n",
                row.hydrogen + 1,
                mol.atoms[row.donor],
                row.donor + 1,
                if row.rule {
                    "Group rule; rough estimate"
                } else {
                    "MolGpKa"
                }
            ));
        }
        out
    }
}

pub(super) fn atom_ids(text: &str, count: usize) -> Result<Vec<usize>, String> {
    let mut ids = std::collections::BTreeSet::new();
    for token in text
        .split(|c: char| c == ',' || c.is_whitespace())
        .filter(|s| !s.is_empty())
    {
        let id = token
            .parse::<usize>()
            .map_err(|_| "Enter atom numbers separated by commas or spaces.".to_string())?;
        if id == 0 || id > count {
            return Err(format!("Atom {id} does not exist."));
        }
        ids.insert(id - 1);
    }
    Ok(ids.into_iter().collect())
}
