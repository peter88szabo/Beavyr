// src/trajectory.rs
#[path = "trajectory_controls.rs"]
pub(crate) mod controls;

use bevy::prelude::*;
use std::collections::HashMap;
use std::path::PathBuf;

use crate::events::MoleculeChanged;
use crate::molecule::{covalent_radius_angstrom, Molecule};
use crate::scene::LAYER_MAIN;
use crate::settings::MolSettings;
use bevy::camera::visibility::RenderLayers;

#[derive(Component)]
pub struct TrajGhostAtom;
#[derive(Component)]
pub struct TrajGhostBond;
#[derive(Component)]
pub struct TrajFullAtom;
#[derive(Component)]
pub struct TrajFullBond;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[derive(serde::Serialize, serde::Deserialize)]
pub enum PlaybackMode {
    Loop,
    Once,
    PingPong,
}

#[derive(Clone)]
#[derive(serde::Serialize, serde::Deserialize)]
pub struct TrajectoryFrame {
    #[serde(default)]
    pub metadata: crate::trajectory_data::Metadata,
    pub atoms: Vec<String>,
    pub pos: Vec<Vec3>,
}

#[derive(Resource, Clone)]
#[derive(serde::Serialize, serde::Deserialize)]
pub struct TrajectoryState {
    pub frames: Vec<TrajectoryFrame>,
    pub current_frame: usize,
    pub playing: bool,
    pub direction: i32,
    pub mode: PlaybackMode,
    pub overlay_enabled: bool,
    pub overlay_dirty: bool,
    pub overlay_full_stride: usize,
    pub overlay_ghost_stride: usize,
    pub overlay_full_last: bool,
    pub ghost_alpha: f32,
    /// Freeze the bond graph during playback instead of perceiving it per
    /// frame. Off by default: a reactive trajectory's whole content is bonds
    /// forming and breaking, and freezing them shows the wrong molecule for
    /// every frame after the first. It is available for the case where the
    /// connectivity is known not to change and the per-frame cost is not
    /// wanted.
    pub fixed_bonds: bool,
    pub fps: f32,
    pub accum: f32,
    pub last_applied: Option<usize>,
    pub last_dir: Option<PathBuf>,
    pub current_file: Option<PathBuf>,
}

impl TrajectoryState {
    /// A deliberate standalone structure replaces playback and all its overlays.
    pub fn clear_for_structure(&mut self) {
        self.frames.clear();
        self.current_frame = 0;
        self.playing = false;
        self.direction = 1;
        self.accum = 0.0;
        self.last_applied = None;
        self.overlay_enabled = false;
        self.overlay_dirty = true;
        self.fixed_bonds = false;
        self.current_file = None;
    }
}

/// Reuses the immutable meshes and materials created for trajectory overlays.
#[derive(Resource, Default)]
pub struct TrajectoryOverlayAssets {
    atom_meshes: HashMap<(u32, u32), Handle<Mesh>>,
    materials: HashMap<OverlayMaterialKey, Handle<StandardMaterial>>,
}

#[derive(Hash, PartialEq, Eq)]
struct OverlayMaterialKey {
    color: [u32; 4],
    metallic: u32,
    roughness: u32,
    reflectance: u32,
    emissive: [u32; 3],
    transparent: bool,
}

impl Default for TrajectoryState {
    fn default() -> Self {
        Self {
            frames: Vec::new(),
            current_frame: 0,
            playing: false,
            direction: 1,
            mode: PlaybackMode::Once,
            overlay_enabled: false,
            overlay_dirty: false,
            overlay_full_stride: 1,
            overlay_ghost_stride: 1,
            overlay_full_last: false,
            ghost_alpha: 0.2,
            fixed_bonds: false,
            fps: 12.0,
            accum: 0.0,
            last_applied: None,
            last_dir: None,
            current_file: None,
        }
    }
}

pub fn parse_multi_xyz(text: &str) -> Result<Vec<TrajectoryFrame>, String> {
    let mut lines = text.lines().enumerate().peekable();
    let mut frames: Vec<TrajectoryFrame> = Vec::new();
    let mut frame_idx: usize = 0;

    let mut expected_count: Option<usize> = None;
    loop {
        // Skip blank lines before the count line.
        let mut count_line = None;
        while let Some((line_no, line)) = lines.next() {
            if !line.trim().is_empty() {
                count_line = Some((line_no + 1, line));
                break;
            }
        }
        let Some(count_line) = count_line else { break };

        let (count_line_no, count_line_text) = count_line;
        let count = count_line_text.trim().parse::<usize>().map_err(|_| {
            format!(
                "Invalid atom count line in trajectory (frame {}, line {}): {}",
                frame_idx + 1,
                count_line_no,
                count_line_text.trim()
            )
        })?;
        if count == 0 {
            return Err(format!(
                "Trajectory frame {} at line {} contains no atoms",
                frame_idx + 1,
                count_line_no
            ));
        }
        if let Some(expected) = expected_count {
            if count != expected {
                return Err(format!(
                    "Trajectory frames have inconsistent atom counts (frame {}, line {}, expected {}, got {}): {}",
                    frame_idx + 1,
                    count_line_no,
                    expected,
                    count,
                    count_line_text.trim()
                ));
            }
        } else {
            expected_count = Some(count);
        }

        let comment = crate::molecule::xyz_comment(&mut lines, count).to_owned();
        // Allocate as rows arrive. A malformed count can be arbitrarily large.
        let mut frame_atoms = Vec::new();
        let mut frame_pos = Vec::new();
        while frame_atoms.len() < count {
            let Some((line_no, line)) = lines.next() else {
                return Err(format!(
                    "Unexpected end of frame data (frame {}, line {})",
                    frame_idx + 1,
                    count_line_no
                ));
            };
            if line.trim().is_empty() {
                continue;
            }
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() < 4 {
                return Err(format!(
                    "Invalid coordinate line in trajectory (frame {}, line {}): {}",
                    frame_idx + 1,
                    line_no + 1,
                    line.trim()
                ));
            }
            let sym = parts[0].to_string();
            let x = parts[1].parse::<f32>().map_err(|_| {
                format!(
                    "Invalid X coordinate in trajectory (frame {}, line {}): {}",
                    frame_idx + 1,
                    line_no + 1,
                    line.trim()
                )
            })?;
            let y = parts[2].parse::<f32>().map_err(|_| {
                format!(
                    "Invalid Y coordinate in trajectory (frame {}, line {}): {}",
                    frame_idx + 1,
                    line_no + 1,
                    line.trim()
                )
            })?;
            let z = parts[3].parse::<f32>().map_err(|_| {
                format!(
                    "Invalid Z coordinate in trajectory (frame {}, line {}): {}",
                    frame_idx + 1,
                    line_no + 1,
                    line.trim()
                )
            })?;
            let position = Vec3::new(x, y, z);
            if !position.is_finite() {
                return Err(format!(
                    "Non-finite coordinate in trajectory (frame {}, line {})",
                    frame_idx + 1,
                    line_no + 1,
                ));
            }
            frame_atoms.push(sym);
            frame_pos.push(position);
        }

        frames.push(TrajectoryFrame { metadata: crate::trajectory_data::Metadata::comment(comment),
            atoms: frame_atoms,
            pos: frame_pos,
        });
        frame_idx += 1;
    }

    if frames.is_empty() {
        return Err("No frames found in trajectory".to_string());
    }

    Ok(frames)
}

pub fn apply_current_frame(
    traj: &mut TrajectoryState,
    mol: &mut Molecule,
    settings: &mut MolSettings,
    ev_changed: &mut MessageWriter<MoleculeChanged>,
    recenter: bool,
    cam: Option<&mut crate::camera::OrbitCamera>,
) {
    if traj.frames.is_empty() {
        return;
    }
    let idx = traj.current_frame.min(traj.frames.len() - 1);
    if traj.last_applied == Some(idx) && !recenter {
        return;
    }

    let frame = &traj.frames[idx];
    let topology_changed = mol.atoms != frame.atoms || mol.pos.len() != frame.pos.len();
    if topology_changed {
        mol.atoms.clone_from(&frame.atoms);
    }
    mol.pos.clone_from(&frame.pos);

    let mut bond_topology_changed = false;
    if topology_changed || !traj.fixed_bonds {
        let old_bond_pairs: Vec<(usize, usize)> =
            mol.bonds.iter().map(|&(i, j, _)| (i, j)).collect();
        mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
        bond_topology_changed = old_bond_pairs.len() != mol.bonds.len()
            || old_bond_pairs
                .iter()
                .zip(mol.bonds.iter())
                .any(|(&(oi, oj), &(ni, nj, _))| oi != ni || oj != nj);
    }

    if topology_changed || bond_topology_changed {
        // Connectivity was already recomputed above, so ask only for a respawn.
        // Setting `bond_topology_dirty` here would make `rebuild_if_dirty` run a
        // second full bond pass in the same frame — once per frame of playback.
        settings.geometry_dirty = true;
    } else {
        settings.coords_dirty = true;
    }
    ev_changed.write(MoleculeChanged::set_pos());

    if recenter {
        if let Some(c) = compute_centroid(&mol.pos) {
            if let Some(cam) = cam {
                cam.target = c;
            }
        }
    }

    traj.last_applied = Some(idx);
}

pub fn advance_trajectory(
    time: Res<Time>,
    wavefunctions: Option<Res<crate::trajectory_wavefunctions::State>>,
    reactivity: Option<Res<crate::reactivity::State>>,
    mut traj: ResMut<TrajectoryState>,
    mut mol: ResMut<Molecule>,
    mut settings: ResMut<MolSettings>,
    mut ev_changed: MessageWriter<MoleculeChanged>,
) {
    if !traj.playing || traj.frames.is_empty() || traj.fps <= 0.0 {
        return;
    }

    if reactivity.as_ref().is_some_and(|r|r.hold_playback(&mol,&traj)) {traj.accum=0.;return;}
    if wavefunctions.as_ref().is_some_and(|w| w.hold_playback(&traj)) { traj.accum=0.; return; }
    traj.accum += time.delta_secs();
    let mut step_count = (traj.accum * traj.fps).floor() as usize;
    if wavefunctions.as_ref().is_some_and(|w| w.follow) || reactivity.as_ref().is_some_and(|r|r.surface) { step_count=step_count.min(1); traj.accum=traj.accum.min(1. / traj.fps); }
    if step_count == 0 {
        return;
    }
    traj.accum -= step_count as f32 / traj.fps;

    for _ in 0..step_count {
        step_frame(&mut traj);
    }

    apply_current_frame(
        &mut traj,
        &mut mol,
        &mut settings,
        &mut ev_changed,
        false,
        None,
    );
}

fn step_frame(traj: &mut TrajectoryState) {
    let len = traj.frames.len() as i32;
    if len == 0 {
        return;
    }
    let mut next = traj.current_frame as i32 + traj.direction;

    match traj.mode {
        PlaybackMode::Loop => {
            if next >= len {
                next = 0;
            } else if next < 0 {
                next = len - 1;
            }
        }
        PlaybackMode::Once => {
            if next >= len {
                next = len - 1;
                traj.playing = false;
            } else if next < 0 {
                next = 0;
                traj.playing = false;
            }
        }
        PlaybackMode::PingPong => {
            if next >= len {
                traj.direction = -1;
                next = len - 2;
            } else if next < 0 {
                traj.direction = 1;
                next = 1;
            }
        }
    }

    traj.current_frame = next as usize;
}

pub fn rebuild_trajectory_overlay(
    mut commands: Commands,
    mut meshes: ResMut<Assets<Mesh>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    mut traj: ResMut<TrajectoryState>,
    mut overlay_assets: ResMut<TrajectoryOverlayAssets>,
    settings: Res<MolSettings>,
    q_ghost_atoms: Query<Entity, With<TrajGhostAtom>>,
    q_ghost_bonds: Query<Entity, With<TrajGhostBond>>,
    q_full_atoms: Query<Entity, With<TrajFullAtom>>,
    q_full_bonds: Query<Entity, With<TrajFullBond>>,
) {
    if !traj.overlay_dirty {
        return;
    }
    traj.overlay_dirty = false;

    for e in q_ghost_atoms.iter() {
        commands.entity(e).despawn();
    }
    for e in q_ghost_bonds.iter() {
        commands.entity(e).despawn();
    }
    for e in q_full_atoms.iter() {
        commands.entity(e).despawn();
    }
    for e in q_full_bonds.iter() {
        commands.entity(e).despawn();
    }

    if traj.frames.is_empty() || !traj.overlay_enabled {
        return;
    }

    let metallic = settings.metallic.clamp(0.0, 1.0);
    let rough = settings.roughness.clamp(0.02, 1.0);
    let refl = settings.reflectance.clamp(0.0, 1.0);

    let emissive = if settings.use_emissive {
        let lr = settings.emissive_color.to_linear();
        LinearRgba::new(
            lr.red * settings.emissive_strength.max(0.0),
            lr.green * settings.emissive_strength.max(0.0),
            lr.blue * settings.emissive_strength.max(0.0),
            1.0,
        )
    } else {
        LinearRgba::BLACK
    };

    if traj.overlay_enabled && traj.overlay_full_stride > 0 {
        let stride = traj.overlay_full_stride.max(1);
        for frame in traj.frames.iter().step_by(stride) {
            spawn_overlay_frame(
                &mut commands,
                &mut meshes,
                &mut materials,
                &mut overlay_assets,
                &frame.atoms,
                &frame.pos,
                &settings,
                metallic,
                rough,
                refl,
                emissive,
                1.0,
                false,
            );
        }
    }
    if traj.overlay_enabled && traj.overlay_full_last && traj.frames.len() > 1 {
        let last = traj.frames.len() - 1;
        spawn_overlay_frame(
            &mut commands,
            &mut meshes,
            &mut materials,
            &mut overlay_assets,
            &traj.frames[last].atoms,
            &traj.frames[last].pos,
            &settings,
            metallic,
            rough,
            refl,
            emissive,
            1.0,
            false,
        );
    }
    if traj.overlay_enabled && traj.overlay_ghost_stride > 0 {
        let stride = traj.overlay_ghost_stride.max(1);
        for frame in traj.frames.iter().step_by(stride) {
            spawn_overlay_frame(
                &mut commands,
                &mut meshes,
                &mut materials,
                &mut overlay_assets,
                &frame.atoms,
                &frame.pos,
                &settings,
                metallic,
                rough,
                refl,
                emissive,
                traj.ghost_alpha,
                true,
            );
        }
    }
}

fn spawn_overlay_frame(
    commands: &mut Commands,
    meshes: &mut Assets<Mesh>,
    materials: &mut Assets<StandardMaterial>,
    overlay_assets: &mut TrajectoryOverlayAssets,
    atoms: &[String],
    frame: &[Vec3],
    settings: &MolSettings,
    metallic: f32,
    rough: f32,
    refl: f32,
    emissive: LinearRgba,
    alpha: f32,
    is_ghost: bool,
) {
    for (sym, pos) in atoms.iter().zip(frame.iter()) {
        let r_cov = covalent_radius_angstrom(sym) * settings.atom_scale;
        let mut color = settings
            .element_colors
            .get(sym)
            .copied()
            .unwrap_or_else(|| crate::color_schemes::color_for(sym, settings.scheme));
        if alpha < 1.0 {
            let s = color.to_srgba();
            color = Color::srgba(s.red, s.green, s.blue, alpha);
        }

        let sphere_mesh = overlay_assets
            .atom_meshes
            .entry((r_cov.to_bits(), settings.atom_resolution))
            .or_insert_with(|| {
                meshes.add(
                    Sphere::new(r_cov)
                        .mesh()
                        .ico(settings.atom_resolution)
                        .unwrap(),
                )
            })
            .clone();
        let mat = cached_overlay_material(
            overlay_assets,
            materials,
            color,
            metallic,
            rough,
            refl,
            emissive,
            alpha < 1.0,
        );

        if is_ghost {
            commands.spawn((
                Mesh3d(sphere_mesh),
                MeshMaterial3d(mat),
                Transform::from_translation(*pos),
                TrajGhostAtom,
                RenderLayers::layer(LAYER_MAIN),
            ));
        } else {
            commands.spawn((
                Mesh3d(sphere_mesh),
                MeshMaterial3d(mat),
                Transform::from_translation(*pos),
                TrajFullAtom,
                RenderLayers::layer(LAYER_MAIN),
            ));
        }
    }

    let bonds = compute_bonds(atoms, frame, settings.bond_thresh_scale);
    for (i, j, len_cc) in bonds {
        if len_cc <= 0.0001 {
            continue;
        }
        let p0 = frame[i];
        let p1 = frame[j];
        let dir = p1 - p0;
        let dir_n = dir.normalize();
        let ri_sphere = covalent_radius_angstrom(&atoms[i]) * settings.atom_scale;
        let rj_sphere = covalent_radius_angstrom(&atoms[j]) * settings.atom_scale;
        let base = ri_sphere.min(rj_sphere);
        let radius = (base * settings.bond_radius_pct).clamp(0.01, base);
        let rot = Quat::from_rotation_arc(Vec3::Y, dir_n);
        let center = (p0 + p1) * 0.5;
        let half_length = (len_cc * 0.5 - radius).max(0.0);
        let cap = Mesh::from(Capsule3d {
            radius,
            half_length,
        });

        let mut color = settings.uniform_bond_color;
        if alpha < 1.0 {
            let s = color.to_srgba();
            color = Color::srgba(s.red, s.green, s.blue, alpha);
        }

        let mat = cached_overlay_material(
            overlay_assets,
            materials,
            color,
            metallic,
            rough,
            refl,
            emissive,
            alpha < 1.0,
        );

        if is_ghost {
            commands.spawn((
                Mesh3d(meshes.add(cap)),
                MeshMaterial3d(mat),
                Transform {
                    translation: center,
                    rotation: rot,
                    ..default()
                },
                TrajGhostBond,
                RenderLayers::layer(LAYER_MAIN),
            ));
        } else {
            commands.spawn((
                Mesh3d(meshes.add(cap)),
                MeshMaterial3d(mat),
                Transform {
                    translation: center,
                    rotation: rot,
                    ..default()
                },
                TrajFullBond,
                RenderLayers::layer(LAYER_MAIN),
            ));
        }
    }
}

fn cached_overlay_material(
    cache: &mut TrajectoryOverlayAssets,
    materials: &mut Assets<StandardMaterial>,
    color: Color,
    metallic: f32,
    roughness: f32,
    reflectance: f32,
    emissive: LinearRgba,
    transparent: bool,
) -> Handle<StandardMaterial> {
    let color = color.to_srgba();
    let key = OverlayMaterialKey {
        color: [
            color.red.to_bits(),
            color.green.to_bits(),
            color.blue.to_bits(),
            color.alpha.to_bits(),
        ],
        metallic: metallic.to_bits(),
        roughness: roughness.to_bits(),
        reflectance: reflectance.to_bits(),
        emissive: [
            emissive.red.to_bits(),
            emissive.green.to_bits(),
            emissive.blue.to_bits(),
        ],
        transparent,
    };
    cache
        .materials
        .entry(key)
        .or_insert_with(|| {
            materials.add(StandardMaterial {
                base_color: Color::srgba(color.red, color.green, color.blue, color.alpha),
                metallic,
                perceptual_roughness: roughness,
                reflectance,
                emissive,
                alpha_mode: if transparent {
                    AlphaMode::Blend
                } else {
                    AlphaMode::Opaque
                },
                ..default()
            })
        })
        .clone()
}

fn compute_bonds(atoms: &[String], pos: &[Vec3], thresh_scale: f32) -> Vec<(usize, usize, f32)> {
    let n = atoms.len();
    let mut bonds = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            let ri = covalent_radius_angstrom(&atoms[i]);
            let rj = covalent_radius_angstrom(&atoms[j]);
            let cutoff = (ri + rj) * thresh_scale;
            let d = pos[i].distance(pos[j]);
            if d > 0.01 && d <= cutoff {
                bonds.push((i, j, d));
            }
        }
    }
    bonds
}

fn compute_centroid(points: &[Vec3]) -> Option<Vec3> {
    if points.is_empty() {
        return None;
    }
    let mut acc = Vec3::ZERO;
    for &p in points {
        acc += p;
    }
    Some(acc / (points.len() as f32))
}

#[cfg(test)]
mod default_tests {
    use super::*;

    /// A reactive trajectory's content is bonds forming and breaking, so
    /// playback perceives connectivity per frame unless told otherwise.
    /// Freezing it would show the starting molecule's bonds over every later
    /// frame's geometry.
    #[test]
    fn playback_follows_bond_changes_by_default() {
        assert!(!TrajectoryState::default().fixed_bonds);
    }

    #[test]
    fn zero_atom_frames_are_rejected() {
        assert!(parse_multi_xyz("0\ncomment\n").is_err());
        assert!(parse_multi_xyz("1\n\nH 0 0 0\n0\ncomment\n").is_err());
    }

    #[test]
    fn default_playback_stops_at_the_end_in_both_directions() {
        let mut traj = TrajectoryState::default();
        traj.frames = vec![TrajectoryFrame { metadata: Default::default(), atoms: vec!["H".into()], pos: vec![Vec3::ZERO] }; 2];
        assert_eq!(traj.mode, PlaybackMode::Once);
        traj.current_frame = 1;
        traj.playing = true;
        step_frame(&mut traj);
        assert!(!traj.playing);
        assert_eq!(traj.current_frame, 1);
        traj.current_frame = 0;
        traj.direction = -1;
        traj.playing = true;
        step_frame(&mut traj);
        assert!(!traj.playing);
        assert_eq!(traj.current_frame, 0);
    }
}
