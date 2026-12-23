//! A single atom has no internal axis to turn. Use polar coordinates at
//! the stationary host, measured against the selected angle reference.
use super::{attach, pick_perpendicular, EditorRotateState, RotateSide, ZAtom};
use bevy::prelude::{Quat, Vec3};

pub(super) struct AtomAdjustment {
    pub host: usize,
    pub atom: usize,
    pub reference: Option<usize>,
}

impl EditorRotateState {
    pub(super) fn placed_atom(&self) -> Option<AtomAdjustment> {
        let &[host, atom, reference] = self.picks.as_slice() else {
            return None;
        };
        if self.moving.as_deref() != Some(&[atom]) || self.chosen_side != Some(RotateSide::B) {
            return None;
        }
        Some(AtomAdjustment {
            host,
            atom,
            reference: (reference != host && reference != atom).then_some(reference),
        })
    }
}

impl AtomAdjustment {
    /// With only a host and a new atom there is no chemical angle. A fixed
    /// perpendicular gives two independent, reproducible direction controls.
    fn axis(&self, base: &[Vec3], direction: Vec3) -> Vec3 {
        self.reference
            .and_then(|i| (base[i] - base[self.host]).try_normalize())
            .unwrap_or_else(|| pick_perpendicular(direction))
    }

    pub fn starting_angle(&self, base: &[Vec3]) -> f32 {
        let direction = (base[self.atom] - base[self.host]).normalize_or_zero();
        direction.angle_between(self.axis(base, direction)).to_degrees()
    }

    pub fn preview(&self, base: &[Vec3], state: &EditorRotateState) -> Option<Vec3> {
        let origin = base[self.host];
        let direction = (base[self.atom] - origin).try_normalize()?;
        let length = state.axis_len_target;
        if !length.is_finite() || length <= 0.0 {
            return None;
        }
        let next = if state.angle_deg == 0.0 && state.bend_angle_deg == state.base_bend_deg {
            // Avoid round-off in an untouched preview (including a drag
            // that returns to the start), and keep pure stretches on-axis.
            if length == state.base_axis_len {
                return Some(base[self.atom]);
            }
            origin + length * direction
        } else {
            let axis = self.axis(base, direction);
            let radial = direction - direction.dot(axis) * axis;
            let radial = if radial.length_squared() < 1e-10 {
                pick_perpendicular(axis)
            } else {
                radial.normalize()
            };
            let azimuth = Quat::from_axis_angle(axis, state.angle_deg.to_radians());
            let (sin, cos) = state.bend_angle_deg.to_radians().sin_cos();
            origin + length * (axis * cos + azimuth * radial * sin)
        };
        next.is_finite().then_some(next)
    }
}

/// Evaluate just the new Z-matrix row, in the coordinates the user sees.
pub(super) fn position(row: &ZAtom, host: &[Vec3]) -> Option<Vec3> {
    let point = |index: usize| host.get(index.checked_sub(1)?).copied();
    let a = point(row.bond_ref?)?;
    let direction = if let Some(angle) = row.angle_ref {
        let b = point(angle)?;
        if a.distance_squared(b) < 1e-12 {
            return None;
        }
        let (c, phi) = match row.dihedral_ref {
            Some(dihedral) => (point(dihedral)?, row.dihedral_deg),
            None => (b, 0.0),
        };
        attach::direction_from_internal(a, b, c, row.angle_deg, phi)
    } else {
        Vec3::X
    };
    let p = a + row.bond_len as f32 * direction;
    (p.is_finite() && a.distance_squared(p) > 1e-12).then_some(p)
}
