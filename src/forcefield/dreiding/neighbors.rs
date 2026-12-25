//! Verlet neighbour list for the nonbonded terms, built from a cell list.
//!
//! The bonded terms are a fixed, short list, but the nonbonded ones are O(N²) if computed
//! naively. For a one-off cleanup that hardly matters; for molecular dynamics, where the same
//! pairs are needed every step for millions of steps, it is the whole cost. So the list is built
//! once and reused until an atom has moved far enough that a pair could have entered the cutoff
//! unnoticed.
//!
//! The list lives in the per-worker [`super::Workspace`], not in the shared topology, which is
//! what lets a conformational search minimise many structures in parallel against one topology.

/// Nonbonded cutoff (Å). DREIDING does not prescribe one; this is a conventional range for a
/// 12-6 potential. For the carbon parameters used in the boundary test, the remaining attractive
/// tail is about 4e-3 of the well depth -- small, but not zero.
///
/// The potential is **hard-truncated** here, not energy-shifted or smoothly switched. Thus the
/// Lennard-Jones energy and force have a small discontinuity at this radius. That is an explicit
/// approximation of this implementation, not a claim that the original DREIDING paper specifies
/// this cutoff; publication workflows should state it and test sensitivity to the chosen range.
pub const CUTOFF: f64 = 11.0;

/// Extra margin (Å) included when building, so the list survives some motion before a rebuild.
pub const SKIN: f64 = 2.0;

const CUTOFF_WITH_SKIN: f64 = CUTOFF + SKIN;

/// Pairs within the cutoff plus skin, excluding bonded exclusions.
#[derive(Debug, Default, Clone)]
pub struct NeighborList {
    pairs: Vec<(u32, u32)>,
    /// Positions the list was built at, to decide when it is stale.
    reference: Vec<f64>,
    /// Identity of the topology whose exclusions built this list.
    topology_id: Option<u64>,
}

impl NeighborList {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn pairs(&self) -> &[(u32, u32)] {
        &self.pairs
    }

    fn clear(&mut self) {
        self.pairs.clear();
        self.reference.clear();
        self.topology_id = None;
    }

    /// Rebuilds for a new topology or when any atom has moved more than half the skin.
    ///
    /// Half, not the whole skin, because *two* atoms can move toward each other -- each by up to
    /// half -- and close the margin between them. A topology ID is mandatory: positions alone
    /// cannot establish that the cached exclusion set is still valid. Errors leave no reusable
    /// partial cache behind.
    pub fn refresh<F>(&mut self, pos: &[f64], topology_id: u64, is_excluded: F) -> Result<(), String>
    where
        F: Fn(usize, usize) -> bool,
    {
        if topology_id == 0 {
            self.clear();
            return Err("DREIDING neighbor list requires a nonzero topology identity".into());
        }
        if pos.is_empty() || pos.len() % 3 != 0 || pos.iter().any(|value| !value.is_finite()) {
            self.clear();
            return Err("DREIDING neighbor list requires nonempty, aligned, finite coordinates".into());
        }
        if self.topology_id != Some(topology_id) || self.is_stale(pos) {
            if let Err(error) = self.rebuild(pos, topology_id, is_excluded) {
                self.clear();
                return Err(error);
            }
        }
        Ok(())
    }

    fn is_stale(&self, pos: &[f64]) -> bool {
        if self.reference.len() != pos.len() {
            return true;
        }
        let limit = (SKIN * 0.5) * (SKIN * 0.5);
        pos.chunks_exact(3)
            .zip(self.reference.chunks_exact(3))
            .any(|(now, then)| {
                let (dx, dy, dz) = (now[0] - then[0], now[1] - then[1], now[2] - then[2]);
                dx * dx + dy * dy + dz * dz > limit
            })
    }

    fn push_pair(&mut self, i: usize, j: usize) -> Result<(), String> {
        self.pairs
            .try_reserve(1)
            .map_err(|error| format!("Could not allocate DREIDING neighbor pairs: {error}"))?;
        self.pairs.push((i as u32, j as u32));
        Ok(())
    }

    fn rebuild<F>(&mut self, pos: &[f64], topology_id: u64, is_excluded: F) -> Result<(), String>
    where
        F: Fn(usize, usize) -> bool,
    {
        self.clear();
        let natoms = pos.len() / 3;
        if natoms > u32::MAX as usize {
            return Err("DREIDING neighbor list has too many atoms for its pair indices".into());
        }

        // Below this count the cell-list bookkeeping costs more than the pairs it saves.
        const DIRECT_LOOP_LIMIT: usize = 64;
        let cut2 = CUTOFF_WITH_SKIN * CUTOFF_WITH_SKIN;

        if natoms <= DIRECT_LOOP_LIMIT {
            for i in 0..natoms {
                for j in (i + 1)..natoms {
                    if is_excluded(i, j) {
                        continue;
                    }
                    let distance_squared = distance_squared(pos, i, j);
                    if !distance_squared.is_finite() {
                        return Err("DREIDING interatomic distance is not finite".into());
                    }
                    if distance_squared <= cut2 {
                        self.push_pair(i, j)?;
                    }
                }
            }
        } else {
            let cells = CellList::build(pos, CUTOFF_WITH_SKIN)?;
            let mut candidates = Vec::new();
            for i in 0..natoms {
                candidates.clear();
                cells.neighbors_of(pos, i, &mut candidates)?;
                for &j in &candidates {
                    // Each pair is visited from both atoms; keep it once.
                    if j <= i || is_excluded(i, j) {
                        continue;
                    }
                    let distance_squared = distance_squared(pos, i, j);
                    if !distance_squared.is_finite() {
                        return Err("DREIDING interatomic distance is not finite".into());
                    }
                    if distance_squared <= cut2 {
                        self.push_pair(i, j)?;
                    }
                }
            }
        }

        // Publish the reference and topology identity only after a complete successful rebuild.
        self.reference
            .try_reserve_exact(pos.len())
            .map_err(|error| format!("Could not allocate DREIDING neighbor reference: {error}"))?;
        self.reference.extend_from_slice(pos);
        self.topology_id = Some(topology_id);
        Ok(())
    }
}

#[inline]
fn distance_squared(pos: &[f64], i: usize, j: usize) -> f64 {
    let dx = pos[3 * i] - pos[3 * j];
    let dy = pos[3 * i + 1] - pos[3 * j + 1];
    let dz = pos[3 * i + 2] - pos[3 * j + 2];
    dx * dx + dy * dy + dz * dz
}

/// A uniform spatial grid, so each atom only tests atoms in the 27 cells around it.
///
/// Beavyr targets molecules rather than crystals, so there is no periodic wrapping here. A
/// minimum-image convention would go in [`Self::neighbors_of`] if that ever changed.
struct CellList {
    /// Atom indices, grouped by cell.
    contents: Vec<Vec<usize>>,
    dims: [usize; 3],
    origin: [f64; 3],
    cell_size: f64,
}

impl CellList {
    fn build(pos: &[f64], cell_size: f64) -> Result<Self, String> {
        // A molecule-sized grid must never turn a finite but extreme coordinate span into an
        // unchecked float->usize cast, dimension overflow, or enormous allocation.
        const MAX_CELL_DIM: usize = 1000;
        const MAX_CELLS: usize = 1_000_000;

        if pos.is_empty() || pos.len() % 3 != 0 || !cell_size.is_finite() || cell_size <= 0.0 {
            return Err("Invalid DREIDING cell-list input".into());
        }
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for atom in pos.chunks_exact(3) {
            for axis in 0..3 {
                lo[axis] = lo[axis].min(atom[axis]);
                hi[axis] = hi[axis].max(atom[axis]);
            }
        }

        let mut dims = [0usize; 3];
        for axis in 0..3 {
            let span = hi[axis] - lo[axis];
            let raw = (span / cell_size).floor();
            if !span.is_finite()
                || span < 0.0
                || !raw.is_finite()
                || raw < 0.0
                || raw >= MAX_CELL_DIM as f64
            {
                return Err(format!(
                    "DREIDING cell-list axis exceeds the safe dimension limit (span {span} Å)"
                ));
            }
            dims[axis] = raw as usize + 1;
        }
        let cell_count = dims
            .iter()
            .try_fold(1usize, |count, &dim| count.checked_mul(dim))
            .ok_or_else(|| "DREIDING cell-list dimension multiplication overflowed".to_string())?;
        if cell_count > MAX_CELLS {
            return Err(format!(
                "DREIDING cell list needs {cell_count} cells; the safety limit is {MAX_CELLS}"
            ));
        }

        let mut contents = Vec::new();
        contents
            .try_reserve_exact(cell_count)
            .map_err(|error| format!("Could not allocate DREIDING cell list: {error}"))?;
        contents.resize_with(cell_count, Vec::new);
        let mut list = Self {
            contents,
            dims,
            origin: lo,
            cell_size,
        };
        for i in 0..pos.len() / 3 {
            let idx = list.flat_index(list.cell_of(pos, i));
            list.contents[idx]
                .try_reserve(1)
                .map_err(|error| format!("Could not allocate DREIDING cell contents: {error}"))?;
            list.contents[idx].push(i);
        }
        Ok(list)
    }

    fn cell_of(&self, pos: &[f64], i: usize) -> [usize; 3] {
        std::array::from_fn(|axis| {
            let raw = ((pos[3 * i + axis] - self.origin[axis]) / self.cell_size).floor();
            (raw.max(0.0) as usize).min(self.dims[axis] - 1)
        })
    }

    fn flat_index(&self, c: [usize; 3]) -> usize {
        (c[2] * self.dims[1] + c[1]) * self.dims[0] + c[0]
    }

    fn neighbors_of(&self, pos: &[f64], i: usize, out: &mut Vec<usize>) -> Result<(), String> {
        let c = self.cell_of(pos, i);
        for dz in -1i64..=1 {
            for dy in -1i64..=1 {
                for dx in -1i64..=1 {
                    let n: Option<[usize; 3]> = (|| {
                        let mut n = [0usize; 3];
                        for (axis, d) in [dx, dy, dz].into_iter().enumerate() {
                            let v = c[axis] as i64 + d;
                            if v < 0 || v >= self.dims[axis] as i64 {
                                return None;
                            }
                            n[axis] = v as usize;
                        }
                        Some(n)
                    })();
                    if let Some(n) = n {
                        let cell = &self.contents[self.flat_index(n)];
                        out.try_reserve(cell.len()).map_err(|error| {
                            format!("Could not allocate DREIDING neighbor candidates: {error}")
                        })?;
                        out.extend_from_slice(cell);
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two atoms in a line, spaced so only some pairs fall inside the cutoff.
    fn chain(natoms: usize, spacing: f64) -> Vec<f64> {
        (0..natoms)
            .flat_map(|i| [i as f64 * spacing, 0.0, 0.0])
            .collect()
    }

    #[test]
    fn finds_every_pair_within_the_cutoff() {
        let pos = chain(10, 2.0);
        let mut list = NeighborList::new();
        list.refresh(&pos, 1, |_, _| false).unwrap();
        // Spacing 2 Å over 10 atoms spans 18 Å, so distant pairs must be dropped.
        let cut2 = (CUTOFF + SKIN) * (CUTOFF + SKIN);
        let expected = (0..10)
            .flat_map(|i| ((i + 1)..10).map(move |j| (i, j)))
            .filter(|&(i, j)| distance_squared(&pos, i, j) <= cut2)
            .count();
        assert_eq!(list.pairs().len(), expected);
        assert!(list.pairs().len() < 45, "nothing was actually excluded");
    }

    /// The cell-list path and the direct path must agree, or behaviour would change silently at
    /// whatever size the switch happens.
    #[test]
    fn cell_list_and_direct_loop_agree() {
        // Two blobs, one either side of the size threshold, with the same geometry.
        let natoms = 200;
        let pos: Vec<f64> = (0..natoms)
            .flat_map(|i| {
                let f = i as f64;
                [f % 7.0 * 1.7, (f / 7.0) % 7.0 * 1.9, (f / 49.0) * 2.1]
            })
            .collect();

        let mut via_cells = NeighborList::new();
        via_cells.refresh(&pos, 1, |_, _| false).unwrap();

        let cut2 = (CUTOFF + SKIN) * (CUTOFF + SKIN);
        let mut direct: Vec<(u32, u32)> = (0..natoms)
            .flat_map(|i| ((i + 1)..natoms).map(move |j| (i, j)))
            .filter(|&(i, j)| distance_squared(&pos, i, j) <= cut2)
            .map(|(i, j)| (i as u32, j as u32))
            .collect();

        let mut from_cells = via_cells.pairs().to_vec();
        from_cells.sort_unstable();
        direct.sort_unstable();
        assert_eq!(from_cells, direct);
    }

    #[test]
    fn honours_exclusions() {
        let pos = chain(4, 1.5);
        let mut list = NeighborList::new();
        // Exclude everything adjacent, as 1-2 exclusion would.
        list.refresh(&pos, 1, |i, j| j == i + 1).unwrap();
        assert!(list.pairs().iter().all(|&(i, j)| j != i + 1));
        assert_eq!(list.pairs().len(), 3); // (0,2) (0,3) (1,3)
    }

    #[test]
    fn does_not_rebuild_for_small_motion_but_does_for_large() {
        let pos = chain(8, 2.0);
        let mut list = NeighborList::new();
        list.refresh(&pos, 1, |_, _| false).unwrap();

        // A nudge well under half the skin leaves the reference untouched.
        let mut nudged = pos.clone();
        nudged[0] += SKIN * 0.1;
        list.refresh(&nudged, 1, |_, _| false).unwrap();
        assert_eq!(list.reference[0], pos[0], "rebuilt when it did not need to");

        // A move past half the skin must rebuild, and the rebuilt list must be right for the new
        // geometry -- shoving an end atom 2 Å along this chain really does pull a distant pair
        // inside the cutoff, so the count is expected to change.
        let mut shoved = pos.clone();
        shoved[0] += SKIN;
        list.refresh(&shoved, 1, |_, _| false).unwrap();
        assert_eq!(list.reference[0], shoved[0], "failed to rebuild");

        let cut2 = (CUTOFF + SKIN) * (CUTOFF + SKIN);
        let natoms = shoved.len() / 3;
        let expected = (0..natoms)
            .flat_map(|i| ((i + 1)..natoms).map(move |j| (i, j)))
            .filter(|&(i, j)| distance_squared(&shoved, i, j) <= cut2)
            .count();
        assert_eq!(list.pairs().len(), expected);
    }


    #[test]
    fn topology_change_rebuilds_direct_list_during_small_motion() {
        let pos = chain(8, 2.0);
        let mut list = NeighborList::new();
        list.refresh(&pos, 1, |i, j| j == i + 1).unwrap();
        let excluded_pairs = list.pairs().len();

        let mut nudged = pos;
        nudged[0] += SKIN * 0.1;
        list.refresh(&nudged, 2, |_, _| false).unwrap();
        assert_eq!(list.reference[0], nudged[0], "topology change reused stale reference");
        assert!(list.pairs().len() > excluded_pairs, "new exclusions were not applied");
    }

    #[test]
    fn topology_change_rebuilds_cell_list_during_small_motion() {
        let pos = chain(70, 2.0);
        assert!(pos.len() / 3 > 64);
        let mut list = NeighborList::new();
        list.refresh(&pos, 1, |_, _| true).unwrap();
        assert!(list.pairs().is_empty());

        let mut nudged = pos;
        nudged[0] += SKIN * 0.1;
        list.refresh(&nudged, 2, |_, _| false).unwrap();
        assert_eq!(list.reference[0], nudged[0], "topology change reused stale cell list");
        assert!(!list.pairs().is_empty(), "new cell-list exclusions were not applied");
    }

    #[test]
    fn extreme_cell_span_is_an_error_not_an_allocation() {
        let mut pos = chain(65, 2.0);
        pos[3 * 64] = 1.0e20;
        let mut list = NeighborList::new();
        let error = list.refresh(&pos, 1, |_, _| false).unwrap_err();
        assert!(error.contains("cell-list") && error.contains("limit"), "{error}");
        assert!(list.pairs().is_empty());
        assert!(list.reference.is_empty());
        assert_eq!(list.topology_id, None);
    }

    #[test]
    fn aggregate_cell_cap_is_enforced_before_allocation() {
        let mut pos = vec![0.0; 65 * 3];
        // Dimensions 100 x 100 x 101: every axis is allowed, but their product exceeds MAX_CELLS.
        pos[3 * 64] = 1287.0;
        pos[3 * 64 + 1] = 1287.0;
        pos[3 * 64 + 2] = 1300.0;
        let mut list = NeighborList::new();
        let error = list.refresh(&pos, 1, |_, _| false).unwrap_err();
        assert!(error.contains("1010000") && error.contains("safety limit"), "{error}");
        assert!(list.pairs().is_empty());
        assert!(list.reference.is_empty());
    }

    #[test]
    fn invalid_refresh_inputs_and_distance_overflow_are_errors() {
        let pos = chain(8, 2.0);
        let mut list = NeighborList::new();
        list.refresh(&pos, 1, |_, _| false).unwrap();
        assert!(!list.pairs().is_empty() && !list.reference.is_empty());

        let mut nonfinite = pos.clone();
        nonfinite[0] = f64::NAN;
        let error = list.refresh(&nonfinite, 1, |_, _| false).unwrap_err();
        assert!(error.contains("finite"), "{error}");
        assert!(list.pairs().is_empty() && list.reference.is_empty());
        assert_eq!(list.topology_id, None);

        list.refresh(&pos, 1, |_, _| false).unwrap();
        let mut overflow = pos.clone();
        overflow[3] = 1.0e200;
        let error = list.refresh(&overflow, 1, |_, _| false).unwrap_err();
        assert!(error.contains("distance is not finite"), "{error}");
        assert!(list.pairs().is_empty() && list.reference.is_empty());
        assert_eq!(list.topology_id, None);

        list.refresh(&pos, 1, |_, _| false).unwrap();
        assert_eq!(list.reference, pos, "a valid rebuild must recover after failures");
        assert!(!list.pairs().is_empty());
    }
}
