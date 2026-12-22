//! Adapter only: parsing, H completion, embedding, relaxation and stereo
//! verification are provided by chematic. No SMILES/3D engine lives in Beavyr.
use crate::molecule::Molecule;
use crate::molecule_builder::{
    peptide::Build,
    topology::{AtomInfo, Topology},
};
use bevy::prelude::*;
use chematic_core::BondOrder;

#[derive(Clone)]
pub(in crate::molecule_builder) struct Generated {
    pub molecule: Molecule,
    pub formula: String,
    pub charge: i32,
    pub details: String,
}

pub(in crate::molecule_builder) fn generate(input: &str, seed: u64) -> Result<Generated, String> {
    // Library force-field code uses Rayon internally. A private single-thread
    // pool prevents it from allocating all host CPUs, even without taskset.
    static POOL: std::sync::OnceLock<Result<rayon::ThreadPool, String>> =
        std::sync::OnceLock::new();
    let pool = POOL
        .get_or_init(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(1)
                .thread_name(|_| "smiles-chemistry".into())
                .build()
                .map_err(|e| e.to_string())
        })
        .as_ref()
        .map_err(Clone::clone)?;
    pool.install(|| generate_inner(input, seed))
}
fn generate_inner(input: &str, seed: u64) -> Result<Generated, String> {
    let input = input.trim();
    if input.chars().any(char::is_whitespace) {
        return Err("Paste one SMILES string without a name or extra columns.".into());
    }
    if input.contains('.') {
        return Err(
            "Generate one connected molecule at a time; disconnected salts are not supported yet."
                .into(),
        );
    }
    let parsed = chematic_smiles::parse_with_limits(
        input,
        &chematic_smiles::SmilesParseLimits {
            max_input_bytes: 4096,
            max_atoms: 150,
            max_bonds: 200,
        },
    )
    .map_err(|e| format!("Invalid SMILES: {e}"))?;
    let errors = chematic_core::valence::validate_valence(&parsed);
    if !errors.is_empty() {
        return Err(format!(
            "Invalid valence: {}",
            errors
                .iter()
                .map(|e| format!("atom {} has valence {}", e.atom.0 + 1, e.actual))
                .collect::<Vec<_>>()
                .join(", ")
        ));
    }
    for (i, a) in parsed.atoms() {
        if a.wildcard || a.isotope.is_some() || a.atom_map.is_some() {
            return Err(
                "Wildcards, isotope labels and atom maps cannot be preserved in this builder yet."
                    .into(),
            );
        }
        if !matches!(
            a.element.symbol(),
            "H" | "B" | "C" | "N" | "O" | "F" | "Si" | "P" | "S" | "Cl" | "Br" | "I"
        ) {
            return Err(format!(
                "{} is outside the organic-molecule scope of this builder.",
                a.element.symbol()
            ));
        }
        if a.chirality != chematic_core::Chirality::None && !a.chirality.is_tetrahedral() {
            return Err(
                "Only tetrahedral atom stereochemistry is supported by this builder.".into(),
            );
        }
        if a.hydrogen_count
            .is_some_and(|h| h < chematic_core::valence::valence_inferred_hcount(&parsed, i))
        {
            return Err("Underfilled bracket atoms / radicals are not supported. Specify a closed-shell molecule.".into());
        }
    }
    if parsed.bonds().any(|(_, b)| {
        !matches!(
            b.order,
            BondOrder::Single
                | BondOrder::Up
                | BondOrder::Down
                | BondOrder::Double
                | BondOrder::Triple
                | BondOrder::Aromatic
        )
    }) {
        return Err("Only single, double, triple and aromatic bonds are supported.".into());
    }
    let graph = chematic_chem::hydrogen::add_hydrogens(&parsed);
    if !(3..=400).contains(&graph.atom_count()) {
        return Err("Use 3–400 atoms including H (at most 150 atoms in the SMILES). For isolated atoms, use the atom tool.".into());
    }
    let mut config = chematic_3d::PipelineV2Config::stereo_safe(
        chematic_3d::minimize::ForceFieldPolicy::Mmff94WithUffFallback,
    );
    config.fail_on_unevaluable_stereo = true;
    config.embed.random_seed = seed;
    config.embed.num_threads = 1;
    config.embed.timeout_ms = Some(20_000);
    config.total_timeout_ms = Some(45_000);
    config.embed.use_exp_torsions = true;
    config.gate_mmff94_torsion_oop = true;
    config.gate_mmff94_stretch_bend = true;
    let result = chematic_3d::embed_pipeline_v2(&graph, &config).map_err(|e| {
        format!(
            "3D generation failed at {:?}: {:?}. Try another seed or a simpler structure.",
            e.stage, e.cause
        )
    })?;
    if !result.final_validation.sound || !result.final_validation.stereo_ok {
        return Err(
            "Generated geometry did not pass the library's geometry/stereochemistry checks.".into(),
        );
    }
    let mut molecule = Molecule::empty();
    let mut topology = Topology::default();
    for (i, a) in graph.atoms() {
        molecule.atoms.push(a.element.symbol().into());
        let p = result.coords.get(i);
        molecule
            .pos
            .push(Vec3::new(p.x as f32, p.y as f32, p.z as f32));
        topology.atoms.push(AtomInfo {
            id: i.0 as u64 + 1,
            residue: None,
            name: String::new(),
            charge: Some(a.charge),
        });
    }
    if molecule.pos.iter().any(|p| !p.is_finite()) {
        return Err("The generated coordinates are non-finite.".into());
    }
    for (_, b) in graph.bonds() {
        let order = match b.order {
            BondOrder::Single | BondOrder::Up | BondOrder::Down => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic => 4,
            _ => return Err("Unsupported bond type.".into()),
        };
        topology
            .bonds
            .push((b.atom1.0 as usize, b.atom2.0 as usize, order));
    }
    topology.elements = molecule.atoms.clone();
    let charge = topology.charge().unwrap_or(0);
    molecule.topology = Some(topology);
    let center = molecule.pos.iter().copied().sum::<Vec3>() / molecule.pos.len() as f32;
    for p in &mut molecule.pos {
        *p -= center;
    }
    molecule.recompute_bonds(1.2, 2.5);
    let force_field = match &result.force_field.actual_force_field_used {
        chematic_3d::minimize::ForceFieldPolicy::UffOnly => "UFF",
        chematic_3d::minimize::ForceFieldPolicy::Mmff94BondAngleStrict => "MMFF94",
        _ => "Force-field relaxation",
    };
    let details=format!("{} · {} iterations{}{} · {} close contacts · seed {}. Undeclared stereochemistry is one possible configuration.",force_field,result.force_field.iterations,
        if result.force_field.converged {" · converged"}else{" · not converged; further optimization may help"},
        if result.force_field.fallback_reason.is_some(){" · UFF fallback"}else{""},result.final_validation.gross_clash_count,seed);
    Ok(Generated {
        molecule,
        formula: graph.formula(),
        charge,
        details,
    })
}

/// Append without bonding to or moving the existing molecule. Preserve typed
/// bonds/charges, stable host IDs and the editor's normal Undo/Redo transaction.
pub(in crate::molecule_builder) fn append(
    host: &Molecule,
    generated: &Generated,
) -> Result<Build, String> {
    if host.atoms.len() != host.pos.len() || host.pos.iter().any(|p| !p.is_finite()) {
        return Err("The current molecule has invalid coordinates.".into());
    }
    if host
        .topology
        .as_ref()
        .is_some_and(|t| !t.valid_for(&host.atoms))
    {
        return Err("The current topology is out of date.".into());
    }
    let mut molecule = host.clone();
    let n = host.atoms.len();
    let incoming = &generated.molecule;
    let offset = if n == 0 {
        Vec3::ZERO
    } else {
        let right = host
            .pos
            .iter()
            .map(|p| p.x)
            .fold(f32::NEG_INFINITY, f32::max);
        let left = incoming
            .pos
            .iter()
            .map(|p| p.x)
            .fold(f32::INFINITY, f32::min);
        let center = host.pos.iter().copied().sum::<Vec3>() / n as f32;
        Vec3::new(right - left + 3.0, center.y, center.z)
    };
    let mut topology = Topology::from_molecule(host);
    let start_id = topology
        .atoms
        .iter()
        .map(|a| a.id)
        .max()
        .unwrap_or(0)
        .checked_add(1)
        .ok_or("Atom ID overflow")?;
    let incoming_topology = incoming
        .topology
        .as_ref()
        .ok_or("Missing generated chemistry")?;
    for (i, a) in incoming_topology.atoms.iter().enumerate() {
        let mut a = a.clone();
        a.id = start_id.checked_add(i as u64).ok_or("Atom ID overflow")?;
        topology.atoms.push(a);
    }
    topology.bonds.extend(
        incoming_topology
            .bonds
            .iter()
            .map(|&(a, b, o)| (a + n, b + n, o)),
    );
    molecule.atoms.extend(incoming.atoms.clone());
    molecule
        .pos
        .extend(incoming.pos.iter().map(|p| *p + offset));
    topology.elements = molecule.atoms.clone();
    molecule.topology = Some(topology);
    let total = molecule.atoms.len();
    // Choose a bonded three-atom path where possible for existing fragment controls.
    let mut picks = [n, n + 1, n + 2];
    for c in 0..incoming.atoms.len() {
        let neighbors: Vec<_> = incoming_topology
            .bonds
            .iter()
            .filter_map(|&(a, b, _)| {
                if a == c {
                    Some(b)
                } else if b == c {
                    Some(a)
                } else {
                    None
                }
            })
            .collect();
        if neighbors.len() >= 2 {
            picks = [n + neighbors[0], n + c, n + neighbors[1]];
            break;
        }
    }
    Ok(Build {
        molecule,
        moving: (n..total).collect(),
        picks,
        charge: Some(generated.charge),
        clashes: 0,
        removed_host_atoms: 0,
        sequence: generated.formula.clone(),
        host_mapping: (0..n).map(Some).collect(),
    })
}
