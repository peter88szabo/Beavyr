//! Two user-chosen pairs and their complement on an octahedron. An empty
//! slot reserves its sites without changing their atoms, positions or bonds.
use super::{Binding, Ligand, Molecule, Selection, Shell};

#[derive(Clone)]
pub(crate) struct Mixed {
    pub centre: usize,
    pub ligands: [Option<&'static Ligand>; 3],
    pub pairs: [Vec<usize>; 2],
    pub active: Option<usize>,
    pub reversed: [bool; 3],
    pub message: Option<String>,
}

impl Mixed {
    pub fn new(centre: usize) -> Self {
        Self {
            centre,
            ligands: [None; 3],
            pairs: Default::default(),
            active: None,
            reversed: [false; 3],
            message: None,
        }
    }

    pub fn start(&mut self, slot: usize) {
        self.active = Some(slot);
        self.pairs[slot].clear();
        self.message = None;
    }

    pub fn remaining(&self, shell: &Shell) -> Vec<usize> {
        if self.pairs.iter().any(|pair| pair.len() != 2) {
            return Vec::new();
        }
        shell
            .sites
            .iter()
            .copied()
            .filter(|s| !self.pairs.iter().any(|p| p.contains(s)))
            .collect()
    }

    pub fn click(&mut self, mol: &Molecule, hit: Option<usize>, selection: &Selection) {
        let Some(slot) = self.active else { return };
        let Some(site) = hit else {
            self.pairs[slot].clear();
            self.message = None;
            return;
        };
        let Some(shell) = Shell::new(mol, self.centre) else {
            return;
        };
        self.message = self.pick(&shell, site, selection).err().map(str::to_owned);
    }

    pub fn pick(
        &mut self,
        shell: &Shell,
        site: usize,
        selection: &Selection,
    ) -> Result<(), &'static str> {
        let slot = self.active.ok_or("Choose a pair first.")?;
        if let Some(i) = self.pairs[slot].iter().position(|&s| s == site) {
            self.pairs[slot].remove(i);
            return Ok(());
        }
        if self.pairs[slot].len() == 2 {
            return Err(
                "Both sites selected. Start another pair or click a selected X to remove it.",
            );
        }
        if !shell.sites.contains(&site) || self.pairs[1 - slot].contains(&site) {
            return Err("Pick an unused X on this centre.");
        }
        if selection.hidden.contains(&site) || selection.frozen.contains(&site) {
            return Err("Show and unfreeze the chosen site first.");
        }
        self.pairs[slot].push(site);
        if let Err(message) = self.check(shell, selection, false) {
            self.pairs[slot].pop();
            return Err(message);
        }
        Ok(())
    }

    /// Validate again at commit time, since the user can change a ligand,
    /// freeze a site, or replace a pair after picking.
    pub fn check(
        &self,
        shell: &Shell,
        selection: &Selection,
        complete: bool,
    ) -> Result<(), &'static str> {
        if shell.centre != self.centre || shell.sites.len() != 6 {
            return Err("Mixed chelates need an octahedron with six open X sites.");
        }
        let mut used = Vec::new();
        let third = self.remaining(shell);
        for (i, pair) in [&self.pairs[0], &self.pairs[1], &third]
            .into_iter()
            .enumerate()
        {
            if pair.len() > 2 {
                return Err("Choose two sites per ligand.");
            }
            for site in pair {
                if !shell.sites.contains(site) || used.contains(site) {
                    return Err("Each site must be a different X on this centre.");
                }
                used.push(*site);
            }
            let Some(ligand) = self.ligands[i] else {
                continue;
            };
            if ligand.binding != Binding::Cis {
                return Err("Choose a bidentate ligand or a dummy pair.");
            }
            if pair
                .iter()
                .any(|s| selection.frozen.contains(s) || selection.hidden.contains(s))
            {
                return Err("A donor site is hidden or frozen. Choose another pair.");
            }
            if pair.len() == 2 && shell.opposite(pair[0], pair[1]) {
                return Err(match i {
                    0 => "Pair 1 needs adjacent X sites.",
                    1 => "Pair 2 needs adjacent X sites.",
                    _ => "The remaining sites are opposite. Change a pair or leave the third slot as dummies.",
                });
            }
            if complete && pair.len() != 2 {
                return Err(match i {
                    0 => "Pick two X sites for the first chelate.",
                    1 => "Pick two X sites for the second chelate.",
                    _ => "Pick pairs 1 and 2 to define the third pair.",
                });
            }
        }
        if complete && self.ligands.iter().all(Option::is_none) {
            return Err("Choose at least one ligand. Dummy pairs stay open.");
        }
        Ok(())
    }

    /// Pick one end of each chelate on a common face. Pair order is chosen
    /// by the user, so the first picks need not already form a face.
    pub fn face(&self, shell: &Shell) -> Option<[bool; 3]> {
        let third = self.remaining(shell);
        let [a, b] = &self.pairs;
        if third.len() != 2 || self.ligands.iter().any(Option::is_none) {
            return None;
        }
        for j in 0..2 {
            for k in 0..2 {
                if !shell.opposite(a[0], b[j])
                    && !shell.opposite(b[j], third[k])
                    && !shell.opposite(a[0], third[k])
                {
                    return Some([false, j == 1, k == 1]);
                }
            }
        }
        None
    }

    pub fn place(&self, mol: &mut Molecule, selection: &Selection) -> Result<String, String> {
        let shell = Shell::new(mol, self.centre).ok_or("Select a vacant octahedron.")?;
        self.check(&shell, selection, true)?;
        let third = self.remaining(&shell);
        let mut names = Vec::new();
        for (i, pair) in [&self.pairs[0], &self.pairs[1], &third]
            .into_iter()
            .enumerate()
        {
            if let Some(ligand) = self.ligands[i] {
                shell.attach(mol, ligand, &mut [pair[0], pair[1]], self.reversed[i], None);
                names.push(ligand.code);
            }
        }
        Ok(format!("Placed chelates · {}", names.join(" + ")))
    }
}
