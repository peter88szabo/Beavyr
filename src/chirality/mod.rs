//! A read-only chirality analysis window. Worker results are tied to a snapshot.
pub(crate) mod analysis;
mod comparison;
mod ez;
#[cfg(test)]
mod tests;
mod ui;
use crate::molecule::Molecule;
use crate::molecule_builder::topology::Topology;
use bevy::prelude::*;
pub use ui::window;

#[derive(Clone, PartialEq)]
struct Snapshot {
    atoms: Vec<String>,
    pos: Vec<Vec3>,
    bonds: Vec<(usize, usize)>,
    topology: Option<Topology>,
    implicit_h: bool,
}
impl Snapshot {
    fn matches(&self, mol: &Molecule, implicit_h: bool) -> bool {
        self.atoms == mol.atoms
            && self.pos == mol.pos
            && self.topology == mol.topology
            && self.implicit_h == implicit_h
            && self
                .bonds
                .iter()
                .copied()
                .eq(mol.bonds.iter().map(|&(a, b, _)| (a, b)))
    }
    fn new(mol: &Molecule, implicit_h: bool) -> Self {
        Self {
            atoms: mol.atoms.clone(),
            pos: mol.pos.clone(),
            bonds: mol.bonds.iter().map(|&(a, b, _)| (a, b)).collect(),
            topology: mol.topology.clone(),
            implicit_h,
        }
    }
}
#[derive(Resource)]
pub struct State {
    pub open: bool,
    pub show_labels: bool,
    watch: bool,
    pending: Option<(Snapshot, std::time::Instant)>,
    reference: Option<(Snapshot, analysis::Report)>,
    implicit_h: bool,
    show_unresolved: bool,
    selected: Option<usize>,
    source: Option<Snapshot>,
    report: Option<analysis::Report>,
    error: Option<String>,
    job: Option<std::thread::JoinHandle<(Snapshot, Result<analysis::Report, String>)>>,
}
impl Default for State {
    fn default() -> Self {
        Self {
            open: false,
            show_labels: false,
            watch: false,
            pending: None,
            reference: None,
            implicit_h: true,
            show_unresolved: true,
            selected: None,
            source: None,
            report: None,
            error: None,
            job: None,
        }
    }
}
impl State {
    fn update(&mut self, mol: &Molecule) {
        self.poll();
        if !self.watch || self.current(mol) || self.job.is_some() || mol.atoms.is_empty() {
            self.pending = None;
            return;
        }
        if self
            .pending
            .as_ref()
            .is_none_or(|(s, _)| !s.matches(mol, self.implicit_h))
        {
            self.pending = Some((
                Snapshot::new(mol, self.implicit_h),
                std::time::Instant::now(),
            ));
        } else if self.pending.as_ref().unwrap().1.elapsed().as_millis() >= 750 {
            self.start(mol);
            self.pending = None;
        }
    }
    pub fn labels(&self, mol: &Molecule) -> Vec<(Vec<usize>, String)> {
        if !self.show_labels || !self.current(mol) {
            return vec![];
        }
        let Some(report) = &self.report else {
            return vec![];
        };
        let suffix = if report.inferred_bonds > 0 { "?" } else { "" };
        report
            .centers
            .iter()
            .filter_map(|c| {
                c.label
                    .as_ref()
                    .map(|l| (vec![c.atom], format!("{l}{suffix}")))
            })
            .chain(report.double_bonds.iter().filter_map(|b| {
                b.label
                    .as_ref()
                    .map(|l| (b.atoms.to_vec(), format!("{l}{suffix}")))
            }))
            .collect()
    }

    fn current(&self, mol: &Molecule) -> bool {
        self.source
            .as_ref()
            .is_some_and(|s| s.matches(mol, self.implicit_h))
    }
    fn start(&mut self, mol: &Molecule) {
        if self.job.is_some() {
            return;
        }
        let source = Snapshot::new(mol, self.implicit_h);
        let mol = mol.clone();
        let implicit_h = self.implicit_h;
        self.error = None;
        match std::thread::Builder::new()
            .name("chirality-analysis".into())
            .spawn(move || {
                let result = std::panic::catch_unwind(|| analysis::analyze(&mol, implicit_h))
                    .unwrap_or_else(|_| {
                        Err("The CIP engine could not analyze this structure.".into())
                    });
                (source, result)
            }) {
            Ok(job) => self.job = Some(job),
            Err(e) => self.error = Some(format!("Cannot start analysis: {e}")),
        }
    }
    fn poll(&mut self) {
        if self.job.as_ref().is_some_and(|j| j.is_finished()) {
            match self.job.take().unwrap().join() {
                Ok((source, result)) => {
                    self.source = Some(source);
                    self.selected = None;
                    match result {
                        Ok(report) => {
                            self.report = Some(report);
                            self.error = None
                        }
                        Err(e) => {
                            self.report = None;
                            self.error = Some(e)
                        }
                    }
                }
                Err(_) => self.error = Some("Analysis worker failed.".into()),
            }
        }
    }
}
fn atom_label(mol: &Molecule, i: usize) -> String {
    let mut label = format!("{}{}", mol.atoms[i], i + 1);
    if let Some(t) = &mol.topology {
        if let Some(a) = t.atoms.get(i) {
            if !a.name.is_empty() {
                label.push_str(&format!(" · {}", a.name));
            }
        }
    }
    label
}
fn residue_label(mol: &Molecule, i: usize) -> String {
    mol.topology
        .as_ref()
        .and_then(|t| {
            t.atoms
                .get(i)
                .and_then(|a| a.residue)
                .and_then(|id| t.residues.iter().find(|r| r.id == id))
        })
        .map(|r| {
            let name = crate::molecule_builder::peptide_edit::template(&r.template)
                .map(|t| t.amino_acid.three_letter())
                .unwrap_or(&r.template);
            if let Some(o) = &r.origin {
                format!("{} {}{} · {name}", o.chain, o.number, o.insertion)
            } else {
                format!("{}:{} · {name}", r.chain, r.id)
            }
        })
        .unwrap_or_default()
}
