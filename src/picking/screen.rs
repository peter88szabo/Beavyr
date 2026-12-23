use std::collections::BTreeSet;

use bevy::prelude::*;

use crate::molecule::Molecule;
use crate::settings::{MolSettings, RepresentationMode};

/// Bevy's projection and cursor position both use logical viewport pixels.
/// The first sphere surface under the pointer wins, even when a smaller
/// atom's projected centre is closer to the pointer behind it. Keep a small
/// point target for thin sticks, wireframes and zoomed-out views.
pub fn find_nearest_visible_atom(
    cam: &Camera,
    cam_xform: &GlobalTransform,
    mol: &Molecule,
    mouse: Vec2,
    hidden: &BTreeSet<usize>,
    settings: &MolSettings,
) -> Option<(usize, Vec2)> {
    let ray = cam.viewport_to_world(cam_xform, mouse).ok()?;
    let mut surface: Option<(usize, f32, Vec2)> = None;
    let mut point: Option<(usize, f32, Vec2)> = None;

    for (i, (&center, symbol)) in mol.pos.iter().zip(&mol.atoms).enumerate() {
        if hidden.contains(&i) || !crate::scene::atom_visible(mol, i, settings) {
            continue;
        }
        let Ok(screen) = cam.world_to_viewport(cam_xform, center) else {
            continue;
        };
        let radius = match settings.representation {
            RepresentationMode::LinesOnly => 0.0,
            RepresentationMode::BackboneTrace if !settings.trace_show_atoms => 0.0,
            RepresentationMode::SticksRounded => settings.stick_radius.clamp(0.01, 1.0),
            _ => crate::scene::atom_display_radius(symbol, settings),
        };
        if let Some(depth) = sphere_depth(&ray, center, radius) {
            if surface.is_none_or(|(_, best, _)| depth < best) {
                surface = Some((i, depth, screen));
            }
        } else if surface.is_none() {
            let distance = screen.distance_squared(mouse);
            if distance <= 18.0 * 18.0 && point.is_none_or(|(_, best, _)| distance < best) {
                point = Some((i, distance, screen));
            }
        }
    }

    surface.or(point).map(|(i, _, screen)| (i, screen))
}

fn sphere_depth(ray: &Ray3d, center: Vec3, radius: f32) -> Option<f32> {
    let offset = center - ray.origin;
    let along = offset.dot(*ray.direction);
    let perpendicular = offset - along * *ray.direction;
    let chord_squared = radius * radius - perpendicular.length_squared();
    if radius <= 0.0 || chord_squared < 0.0 || along < 0.0 {
        return None;
    }
    Some((along - chord_squared.sqrt()).max(0.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use bevy::camera::RenderTargetInfo;

    fn camera(scale: f32) -> Camera {
        let mut camera = Camera::default();
        camera.computed.target_info = Some(RenderTargetInfo {
            physical_size: (Vec2::new(1200.0, 720.0) * scale).as_uvec2(),
            scale_factor: scale,
        });
        camera.computed.clip_from_view =
            Mat4::perspective_infinite_reverse_rh(0.8, 1200.0 / 720.0, 0.1);
        camera
    }

    #[test]
    fn sphere_edges_pick_at_the_same_logical_position_at_any_dpi() {
        let mol = Molecule::from_xyz("1\n\nFe 0 0 -7\n");
        let mut settings = MolSettings::default();
        settings.atom_scale = 0.4;
        for scale in [1.0, 1.25, 1.5, 2.0] {
            let pick = |p| find_nearest_visible_atom(
                &camera(scale), &GlobalTransform::IDENTITY, &mol, p, &BTreeSet::new(), &settings
            );
            let center = Vec2::new(600.0, 360.0);
            assert_eq!(pick(center), Some((0, center)));
            assert_eq!(pick(center + Vec2::X * 40.0), Some((0, center)));
            assert_eq!(pick(center + Vec2::X * 80.0), None);
            assert_eq!(pick(center / 1.25), None);
        }
    }

    #[test]
    fn front_surface_wins_over_occluded_centres_and_ignores_hidden_atoms() {
        let mol = Molecule::from_xyz("2\n\nC 0 0 -8\nFe 0.18 0 -5\n");
        let mut settings = MolSettings::default();
        settings.atom_scale = 0.4;
        let pick = |hidden, settings: &MolSettings| find_nearest_visible_atom(
            &camera(1.5), &GlobalTransform::IDENTITY, &mol, Vec2::new(600.0, 360.0),
            &hidden, settings
        ).map(|(i, _)| i);
        assert_eq!(pick(BTreeSet::new(), &settings), Some(1));
        assert_eq!(pick([1].into(), &settings), Some(0));
        assert_eq!(pick([0, 1].into(), &settings), None);
        settings.representation = RepresentationMode::LinesOnly;
        assert_eq!(pick(BTreeSet::new(), &settings), Some(0));
    }
}
