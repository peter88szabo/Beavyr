use super::{analysis::Report, Snapshot};
use std::collections::BTreeMap;

// Conservative atom mapping: only compare the same atom ordering and chemistry.
// Never report a change based on nearest coordinates or arbitrary graph matching.
pub(super) fn compatible(a: &Snapshot, b: &Snapshot) -> bool {
    a.atoms == b.atoms
        && a.bonds == b.bonds
        && a.topology == b.topology
        && a.implicit_h == b.implicit_h
}
fn labels(r: &Report) -> BTreeMap<Vec<usize>, Option<String>> {
    r.centers
        .iter()
        .map(|c| (vec![c.atom], c.label.clone()))
        .chain(
            r.double_bonds
                .iter()
                .map(|b| (b.atoms.to_vec(), b.label.clone())),
        )
        .collect()
}
pub(super) fn changes(before: &Report, after: &Report) -> Vec<(Vec<usize>, String)> {
    let old = labels(before);
    let new = labels(after);
    let keys: std::collections::BTreeSet<_> = old.keys().chain(new.keys()).cloned().collect();
    keys.into_iter()
        .filter_map(|key| {
            let a = old.get(&key);
            let b = new.get(&key);
            if a == b {
                return None;
            }
            let describe = |v: Option<&Option<String>>| {
                match v {
                    Some(Some(s)) => s.as_str(),
                    Some(None) => "Unresolved",
                    None => "Not detected",
                }
                .to_string()
            };
            Some((key, format!("{} → {}", describe(a), describe(b))))
        })
        .collect()
}
