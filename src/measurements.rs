// src/measurements.rs
use bevy::prelude::*;

use crate::events::{AtomPicked, MoleculeChangeReason, MoleculeChanged, ToolKind};
use crate::molecule::{covalent_radius_angstrom, Molecule};
use crate::settings::MolSettings;

#[derive(Default, Reflect, GizmoConfigGroup)]
pub struct MeasurementGizmos;

#[derive(Default, Reflect, GizmoConfigGroup)]
pub struct MeasurementHighlightGizmos;

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MeasurePair {
    pub id: u32,
    pub a: usize,
    pub b: usize,
    pub distance: f32, // Å
    pub visible: bool,
    #[allow(dead_code)]
    pub label_on: bool,
}

pub(crate) fn valid_distance(value: f32) -> bool {
    value.is_finite() && value >= 0.0
}

pub(crate) fn valid_angle(value: f32) -> bool {
    value.is_finite() && (0.0..=180.0).contains(&value)
}

pub(crate) fn valid_dihedral(value: f32) -> bool {
    value.is_finite() && (-180.0..=180.0).contains(&value)
}

fn serialize_optional_f32<S>(value: &Option<f32>, serializer: S) -> Result<S::Ok, S::Error>
where
    S: serde::Serializer,
{
    match value {
        Some(value) => serializer.serialize_f32(*value),
        None => serializer.serialize_none(),
    }
}

fn deserialize_optional_f32<'de, D>(deserializer: D) -> Result<Option<f32>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    struct OptionalF32Visitor;

    impl<'de> serde::de::Visitor<'de> for OptionalF32Visitor {
        type Value = Option<f32>;

        fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
            formatter.write_str("a numeric measurement or None")
        }

        fn visit_f32<E>(self, value: f32) -> Result<Self::Value, E>
        where
            E: serde::de::Error,
        {
            Ok(Some(value))
        }

        fn visit_f64<E>(self, value: f64) -> Result<Self::Value, E>
        where
            E: serde::de::Error,
        {
            Ok(Some(value as f32))
        }

        fn visit_i64<E>(self, value: i64) -> Result<Self::Value, E>
        where
            E: serde::de::Error,
        {
            Ok(Some(value as f32))
        }

        fn visit_u64<E>(self, value: u64) -> Result<Self::Value, E>
        where
            E: serde::de::Error,
        {
            Ok(Some(value as f32))
        }

        fn visit_some<D>(self, deserializer: D) -> Result<Self::Value, D::Error>
        where
            D: serde::Deserializer<'de>,
        {
            <f32 as serde::Deserialize>::deserialize(deserializer).map(Some)
        }

        fn visit_none<E>(self) -> Result<Self::Value, E>
        where
            E: serde::de::Error,
        {
            Ok(None)
        }

        fn visit_unit<E>(self) -> Result<Self::Value, E>
        where
            E: serde::de::Error,
        {
            Ok(None)
        }
    }

    deserializer.deserialize_any(OptionalF32Visitor)
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct AngleMeasure {
    pub id: u32,
    pub a: usize,
    pub b: usize,
    pub c: usize,
    #[serde(
        default,
        serialize_with = "serialize_optional_f32",
        deserialize_with = "deserialize_optional_f32"
    )]
    pub degrees: Option<f32>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct DihedralMeasure {
    pub id: u32,
    pub a: usize,
    pub b: usize,
    pub c: usize,
    pub d: usize,
    #[serde(
        default,
        serialize_with = "serialize_optional_f32",
        deserialize_with = "deserialize_optional_f32"
    )]
    pub degrees: Option<f32>,
}

#[derive(Resource, Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct Measurements {
    // ---- Distances ----
    pub pairs: Vec<MeasurePair>,
    pub is_active: bool,        // distance picking active
    pub pending: Option<usize>, // first picked atom (distance)

    // ---- Angles ----
    pub angles: Vec<AngleMeasure>,
    pub angle_active: bool,
    pub pending_angle: Vec<usize>, // will hold up to 2 indices

    // ---- Dihedrals ----
    pub dihedrals: Vec<DihedralMeasure>,
    pub dihedral_active: bool,
    pub pending_dihedral: Vec<usize>, // will hold up to 3 indices

    // Global style for distance lines
    pub color: Color,
    pub line_width: f32,
    pub dash_gap_scale: f32,
    pub dash_line_scale: f32,
    pub show_labels: bool,

    // Picking settings (kept for UI consistency; picker now lives elsewhere)
    #[allow(dead_code)]
    pub pick_radius: f32,
    #[allow(dead_code)]
    pub pick_radius_px: f32,

    // preview highlight of measured items (indices in order A, B, C, D)
    pub preview_highlight: Option<Vec<usize>>,

    next_id: u32,
}

impl Default for Measurements {
    fn default() -> Self {
        Self {
            pairs: Vec::new(),
            is_active: false,
            pending: None,

            angles: Vec::new(),
            angle_active: false,
            pending_angle: Vec::new(),

            dihedrals: Vec::new(),
            dihedral_active: false,
            pending_dihedral: Vec::new(),

            color: Color::srgba(0.0, 0.9, 0.9, 1.0),
            // A thin dashed line reads as a measurement annotation; the old default of 20
            // was thicker than the bonds it was measuring between (4.0, see
            // `MolSettings::line_bond_thickness`) and looked like a solid bar rather than a
            // dimension line.
            line_width: 3.0,
            // Bevy's dashed-line shader gives the dash its own length directly:
            // dash length = line_width * line_scale, gap length = line_width * gap_scale
            // (both in pixels). At 3 px wide this is a 54 px dash on a 117 px gap: a dash
            // long enough to read clearly as a dash rather than a tick, with the same
            // proportion of gap to dash as before.
            dash_gap_scale: 39.0,
            dash_line_scale: 18.0,
            show_labels: true,
            pick_radius: 0.2,
            pick_radius_px: 18.0,

            preview_highlight: None,

            next_id: 1,
        }
    }
}

impl Measurements {
    pub fn validate_for_project(&self, atoms: usize) -> Result<(), String> {
        if self.pairs.iter().any(|p| p.a >= atoms || p.b >= atoms)
            || self.pairs.iter().any(|p| !valid_distance(p.distance))
            || self.angles.iter().any(|p| [p.a,p.b,p.c].iter().any(|i| *i >= atoms))
            || self.dihedrals.iter().any(|p| [p.a,p.b,p.c,p.d].iter().any(|i| *i >= atoms))
            || self.angles.iter().any(|a| a.degrees.is_some_and(|v| !valid_angle(v)))
            || self.dihedrals.iter().any(|d| d.degrees.is_some_and(|v| !valid_dihedral(v)))
            || [self.line_width,self.dash_gap_scale,self.dash_line_scale].iter().any(|v| !v.is_finite() || *v < 0.)
            || self.next_id == u32::MAX
        {
            return Err("Invalid saved measurement indices, values, or style.".into());
        }
        let mut ids=std::collections::BTreeSet::new();
        for id in self.pairs.iter().map(|p|p.id).chain(self.angles.iter().map(|p|p.id)).chain(self.dihedrals.iter().map(|p|p.id)) { if id>=self.next_id || !ids.insert(id){return Err("Invalid saved measurement IDs".into());} }
        Ok(())
    }
    // ---- Distance API ----
    pub fn new_pair(&mut self, a: usize, b: usize, dist: f32) {
        let (ai, bi) = if a <= b { (a, b) } else { (b, a) };
        if self.pairs.iter().any(|p| p.a == ai && p.b == bi) {
            return;
        }
        let id = self.next_id;
        self.next_id += 1;
        self.pairs.push(MeasurePair {
            id,
            a: ai,
            b: bi,
            distance: dist,
            visible: true,
            label_on: true,
        });
    }
    #[allow(dead_code)]
    pub fn remove_pair(&mut self, id: u32) {
        self.pairs.retain(|p| p.id != id);
    }
    pub fn clear(&mut self) {
        self.pairs.clear();
        self.pending = None;
    }

    // ---- Angle API ----
    pub fn add_angle(&mut self, a: usize, b: usize, c: usize, deg: Option<f32>) {
        if self.angles.iter().any(|x| x.a == a && x.b == b && x.c == c) {
            return;
        }
        let id = self.next_id;
        self.next_id += 1;
        self.angles.push(AngleMeasure {
            id,
            a,
            b,
            c,
            degrees: deg,
        });
    }
    pub fn clear_angles(&mut self) {
        self.angles.clear();
        self.pending_angle.clear();
    }

    // ---- Dihedral API ----
    pub fn add_dihedral(&mut self, a: usize, b: usize, c: usize, d: usize, deg: Option<f32>) {
        if self
            .dihedrals
            .iter()
            .any(|x| x.a == a && x.b == b && x.c == c && x.d == d)
        {
            return;
        }
        let id = self.next_id;
        self.next_id += 1;
        self.dihedrals.push(DihedralMeasure {
            id,
            a,
            b,
            c,
            d,
            degrees: deg,
        });
    }
    pub fn clear_dihedrals(&mut self) {
        self.dihedrals.clear();
        self.pending_dihedral.clear();
    }

    /// Drop every measurement and cancel any pick in progress.
    ///
    /// Measurements are stored as bare atom indices, so they are only meaningful
    /// against the structure they were taken on.  Anything that replaces that
    /// structure must call this — a stale index is worse than no measurement,
    /// because it silently resolves to a different atom and keeps reporting a
    /// plausible-looking number.
    ///
    /// `next_id` deliberately keeps counting up so a recycled id can never
    /// collide with UI state still keyed to a deleted row.
    pub fn reset_all(&mut self) {
        self.clear();
        self.clear_angles();
        self.clear_dihedrals();
        self.is_active = false;
        self.angle_active = false;
        self.dihedral_active = false;
        self.preview_highlight = None;
    }
}

/// Discard measurements when a different structure is loaded.
///
/// Keyed on `ParseXyz` rather than on any coordinate change: `SetPos` fires on
/// every trajectory playback frame, and watching a distance evolve across frames
/// is the main reason to measure a trajectory at all.
pub fn clear_measurements_on_structure_load(
    mut evr: MessageReader<MoleculeChanged>,
    mut measurements: ResMut<Measurements>,
) {
    let structure_replaced = evr
        .read()
        .any(|ev| matches!(ev.reason, MoleculeChangeReason::ParseXyz { .. }));

    if structure_replaced {
        measurements.reset_all();
    }
}

/// Configure dashed-line gizmo style (global, uniform for all pairs)
pub fn configure_measurement_gizmos(
    mut cfg_store: ResMut<GizmoConfigStore>,
    measurements: Res<Measurements>,
) {
    {
        let (cfg, _) = cfg_store.config_mut::<MeasurementGizmos>();
        cfg.enabled = true;
        cfg.line.width = measurements.line_width.max(1.0).min(20.0);
        cfg.line.perspective = true;
        cfg.line.style = GizmoLineStyle::Dashed {
            gap_scale: measurements.dash_gap_scale.max(0.05),
            line_scale: measurements.dash_line_scale.max(0.05),
        };
    }
    {
        // The shared picker-highlight style, so this ring and the molecule
        // editor's are the same thing drawn the same way.
        let (cfg, _) = cfg_store.config_mut::<MeasurementHighlightGizmos>();
        crate::picking::HighlightStyle::default().apply(cfg);
    }
}

/// Consume AtomPicked events when any measurement picking mode is active.
/// Priority if multiple toggles are on: dihedral > angle > distance.
pub fn handle_measurement_picking(
    mut ev_picked: MessageReader<AtomPicked>,
    mol: Option<Res<Molecule>>,
    mut measurements: ResMut<Measurements>,
) {
    let Some(mol) = mol else {
        return;
    };
    let any_active =
        measurements.dihedral_active || measurements.angle_active || measurements.is_active;
    if !any_active {
        return;
    }

    for ev in ev_picked.read() {
        // Only react to picks emitted for the Measurements tool
        if !matches!(ev.tool, ToolKind::Measurements) {
            continue;
        }
        let hit_idx = ev.index;

        // Any picking action cancels preview highlight to avoid confusion
        measurements.preview_highlight = None;

        // --- Priority: dihedral > angle > distance
        if measurements.dihedral_active {
            measurements.pending_dihedral.push(hit_idx);
            if measurements.pending_dihedral.len() == 4 {
                let a = measurements.pending_dihedral[0];
                let b = measurements.pending_dihedral[1];
                let c = measurements.pending_dihedral[2];
                let d = measurements.pending_dihedral[3];
                let deg = dihedral_degrees(mol.pos[a], mol.pos[b], mol.pos[c], mol.pos[d]);
                measurements.add_dihedral(a, b, c, d, deg);
                measurements.pending_dihedral.clear();
                measurements.dihedral_active = false; // auto-off when complete
            }
            continue;
        }

        if measurements.angle_active {
            measurements.pending_angle.push(hit_idx);
            if measurements.pending_angle.len() == 3 {
                let a = measurements.pending_angle[0];
                let b = measurements.pending_angle[1];
                let c = measurements.pending_angle[2];
                let deg = angle_degrees(mol.pos[a], mol.pos[b], mol.pos[c]);
                measurements.add_angle(a, b, c, deg);
                measurements.pending_angle.clear();
                measurements.angle_active = false; // auto-off when complete
            }
            continue;
        }

        // Distance
        if measurements.is_active {
            if let Some(first) = measurements.pending {
                if first == hit_idx {
                    measurements.pending = Some(first);
                } else {
                    let dist = mol.pos[first].distance(mol.pos[hit_idx]);
                    measurements.new_pair(first, hit_idx, dist);
                    measurements.pending = None;
                    measurements.is_active = false; // auto-off when complete
                }
            } else {
                measurements.pending = Some(hit_idx);
            }
        }
    }
}

/// Update measured values every frame
pub fn update_measurement_distances(
    mol: Option<Res<Molecule>>,
    mut measurements: ResMut<Measurements>,
) {
    let Some(mol) = mol else {
        return;
    };
    let n = mol.pos.len();

    // distances
    for p in &mut measurements.pairs {
        if p.a < n && p.b < n {
            p.distance = mol.pos[p.a].distance(mol.pos[p.b]);
        }
    }

    // angles
    for a in &mut measurements.angles {
        if a.a < n && a.b < n && a.c < n {
            a.degrees = angle_degrees(mol.pos[a.a], mol.pos[a.b], mol.pos[a.c]);
        }
    }

    // dihedrals
    for d in &mut measurements.dihedrals {
        if d.a < n && d.b < n && d.c < n && d.d < n {
            d.degrees = dihedral_degrees(mol.pos[d.a], mol.pos[d.b], mol.pos[d.c], mol.pos[d.d]);
        }
    }
}

/// Draw gizmos (distance lines + pending highlights + preview highlights)
pub fn draw_measurement_lines(
    builder: Res<crate::molecule_builder::builder_ui::ZMatrixBuilderState>,
    mut gizmos: Gizmos<MeasurementGizmos>,
    mut highlights: Gizmos<MeasurementHighlightGizmos>,
    measurements: Res<Measurements>,
    mol: Option<Res<Molecule>>,
    settings: Res<MolSettings>,
) {
    let Some(mol) = mol else {
        return;
    };
    let n = mol.pos.len();
    if n == 0 {
        return;
    }

    // ---------- Pending highlights ----------
    let mut draw_highlight = |idx: usize, color: Color| {
        if idx < n && mol.pos[idx].is_finite() && !builder.selection.hidden.contains(&idx) {
            let center = mol.pos[idx];
            let base_r = covalent_radius_angstrom(&mol.atoms[idx]) * settings.atom_scale;
            let r = (base_r * 1.25).max(0.15);
            if r.is_finite() {
                highlights.sphere(center, r, color);
            }
        }
    };

    // Colors
    let magenta = Color::srgba(1.0, 0.0, 0.8, 1.0);
    let cyan_blue = Color::srgba(0.0, 0.8, 1.0, 1.0);
    let neon_green = Color::srgba(0.2, 1.0, 0.2, 1.0);
    let yellow = Color::srgba(1.0, 1.0, 0.2, 1.0);

    // Distance pending (first atom)
    if let Some(i) = measurements.pending {
        draw_highlight(i, magenta);
    }

    // Angle pending: first = magenta, second = cyan-blue
    if !measurements.pending_angle.is_empty() {
        if let Some(&i0) = measurements.pending_angle.get(0) {
            draw_highlight(i0, magenta);
        }
        if let Some(&i1) = measurements.pending_angle.get(1) {
            draw_highlight(i1, cyan_blue);
        }
    }

    // Dihedral pending: first = magenta, second = cyan-blue, third = neon-green
    if !measurements.pending_dihedral.is_empty() {
        if let Some(&i0) = measurements.pending_dihedral.get(0) {
            draw_highlight(i0, magenta);
        }
        if let Some(&i1) = measurements.pending_dihedral.get(1) {
            draw_highlight(i1, cyan_blue);
        }
        if let Some(&i2) = measurements.pending_dihedral.get(2) {
            draw_highlight(i2, neon_green);
        }
    }

    // ---------- Preview highlight of existing measurements ----------
    if let Some(ref inds) = measurements.preview_highlight {
        for (k, &idx) in inds.iter().enumerate() {
            let color = match k {
                0 => magenta,
                1 => cyan_blue,
                2 => neon_green,
                _ => yellow, // final atom (or any extra) = yellow
            };
            draw_highlight(idx, color);
        }
    }

    // ---------- Distance lines ----------
    for pair in measurements.pairs.iter().filter(|p| p.visible) {
        if pair.a >= n
            || pair.b >= n
            || builder.selection.hidden.contains(&pair.a)
            || builder.selection.hidden.contains(&pair.b)
        {
            continue;
        }

        let p0 = mol.pos[pair.a];
        let p1 = mol.pos[pair.b];

        let d = p1 - p0;
        let len = d.length();
        if !len.is_finite() || len <= 1e-4 {
            continue;
        }
        let dn = d / len;

        let ri = covalent_radius_angstrom(&mol.atoms[pair.a]) * settings.atom_scale;
        let rj = covalent_radius_angstrom(&mol.atoms[pair.b]) * settings.atom_scale;

        let surface_inset_frac = 0.12;
        let inset_i = (ri * surface_inset_frac).min(ri * 0.9);
        let inset_j = (rj * surface_inset_frac).min(rj * 0.9);

        let a = p0 + dn * (ri - inset_i);
        let b = p1 - dn * (rj - inset_j);
        if !a.is_finite()
            || !b.is_finite()
            || !(b - a).length().is_finite()
            || (b - a).length() <= 1e-4
        {
            continue;
        }

        gizmos.line(a, b, measurements.color);
    }
}

// ---------- helpers (math only) ----------

fn angle_degrees(p1: Vec3, p2: Vec3, p3: Vec3) -> Option<f32> {
    if ![p1, p2, p3].into_iter().all(|p| p.is_finite()) {
        return None;
    }
    let v1 = p1 - p2;
    let v2 = p3 - p2;
    let n1 = v1.length();
    let n2 = v2.length();
    if !n1.is_finite() || !n2.is_finite() || n1 <= 1e-6 || n2 <= 1e-6 {
        return None;
    }
    let c = (v1.dot(v2) / (n1 * n2)).clamp(-1.0, 1.0);
    let degrees = c.acos().to_degrees();
    degrees.is_finite().then_some(degrees)
}

fn dihedral_degrees(p1: Vec3, p2: Vec3, p3: Vec3, p4: Vec3) -> Option<f32> {
    if ![p1, p2, p3, p4].into_iter().all(|p| p.is_finite()) {
        return None;
    }
    // Standard atan2 formulation for torsion angle
    let b1 = p2 - p1;
    let b2 = p3 - p2;
    let b3 = p4 - p3;

    let n1 = b1.cross(b2);
    let n2 = b2.cross(b3);

    let n1_len = n1.length();
    let n2_len = n2.length();
    let b2_len = b2.length();
    if !n1_len.is_finite()
        || !n2_len.is_finite()
        || !b2_len.is_finite()
        || n1_len <= 1e-6
        || n2_len <= 1e-6
        || b2_len <= 1e-6
    {
        return None;
    }

    let m1 = n1.cross(b2 / b2_len);
    let x = n1.dot(n2) / (n1_len * n2_len);
    let y = m1.dot(n2) / (n1_len * n2_len);

    dihedral_atan2_degrees(x, y)
}

fn dihedral_atan2_degrees(x: f32, y: f32) -> Option<f32> {
    if !x.is_finite() || !y.is_finite() || (x == 0.0 && y == 0.0) {
        return None;
    }
    let degrees = y.atan2(x).to_degrees();
    degrees.is_finite().then_some(degrees)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::events::{MoleculeChangeReason, MoleculeChanged};

    fn harness() -> App {
        let mut app = App::new();
        app.add_message::<MoleculeChanged>()
            .init_resource::<Measurements>()
            .add_systems(Update, clear_measurements_on_structure_load);
        app
    }

    fn populate(app: &mut App) {
        let mut m = app.world_mut().resource_mut::<Measurements>();
        m.new_pair(0, 1, 1.5);
        m.add_angle(0, 1, 2, Some(104.5));
        m.add_dihedral(0, 1, 2, 3, Some(60.0));
        m.is_active = true;
        m.pending = Some(7);
        m.pending_angle.push(3);
        m.pending_dihedral.push(4);
        m.preview_highlight = Some(vec![0, 1]);
    }

    fn counts(app: &App) -> (usize, usize, usize) {
        let m = app.world().resource::<Measurements>();
        (m.pairs.len(), m.angles.len(), m.dihedrals.len())
    }

    #[test]
    fn loading_a_structure_clears_every_measurement() {
        let mut app = harness();
        populate(&mut app);
        assert_eq!(counts(&app), (1, 1, 1), "fixture did not populate");

        app.world_mut()
            .write_message(MoleculeChanged::parse_xyz(true));
        app.update();

        let m = app.world().resource::<Measurements>();
        assert_eq!(
            (m.pairs.len(), m.angles.len(), m.dihedrals.len()),
            (0, 0, 0),
            "measurements survived a structure load"
        );
    }

    #[test]
    fn loading_a_structure_also_cancels_in_progress_picking() {
        let mut app = harness();
        populate(&mut app);

        app.world_mut()
            .write_message(MoleculeChanged::parse_xyz(true));
        app.update();

        let m = app.world().resource::<Measurements>();
        assert!(!m.is_active && !m.angle_active && !m.dihedral_active);
        assert_eq!(m.pending, None, "a half-finished pick outlived the load");
        assert!(m.pending_angle.is_empty());
        assert!(m.pending_dihedral.is_empty());
        assert_eq!(m.preview_highlight, None);
    }

    /// The whole point of measuring a trajectory is watching a value change
    /// across frames, so per-frame coordinate updates must NOT clear anything.
    #[test]
    fn advancing_a_trajectory_frame_preserves_measurements() {
        let mut app = harness();
        populate(&mut app);

        for _ in 0..5 {
            app.world_mut().write_message(MoleculeChanged::set_pos());
            app.update();
        }

        assert_eq!(
            counts(&app),
            (1, 1, 1),
            "playback wiped measurements it should have kept"
        );
    }

    #[test]
    fn builder_edits_preserve_measurements() {
        let mut app = harness();
        populate(&mut app);

        app.world_mut().write_message(MoleculeChanged {
            reason: MoleculeChangeReason::BuilderRotate,
        });
        app.update();

        assert_eq!(counts(&app), (1, 1, 1));
    }

    #[test]
    fn degenerate_measurements_are_undefined_not_zero() {
        let zero = Vec3::ZERO;
        assert_eq!(angle_degrees(zero, zero, Vec3::X), None);
        assert_eq!(
            dihedral_degrees(Vec3::X, Vec3::X * 2.0, Vec3::X * 3.0, Vec3::X * 4.0),
            None
        );
        assert_eq!(angle_degrees(Vec3::new(f32::NAN, 0.0, 0.0), zero, Vec3::X), None);

        let right_angle = angle_degrees(Vec3::X, zero, Vec3::Y).unwrap();
        assert!((right_angle - 90.0).abs() < 1.0e-5);
        let zero_angle = angle_degrees(Vec3::X, zero, Vec3::X * 2.0).unwrap();
        assert_eq!(zero_angle, 0.0, "a real zero angle is not undefined");

        assert_eq!(dihedral_atan2_degrees(0.0, 0.0), None);
        assert_eq!(dihedral_atan2_degrees(1.0, 0.0), Some(0.0));
        let half_turn = dihedral_atan2_degrees(-1.0, 0.0).unwrap();
        assert!((half_turn.abs() - 180.0).abs() < 1.0e-5);
        let planar_zero = dihedral_degrees(
            Vec3::new(0.0, 1.0, 0.0),
            zero,
            Vec3::X,
            Vec3::new(1.0, 1.0, 0.0),
        )
        .unwrap();
        assert_eq!(planar_zero, 0.0);

        let mut measurements = Measurements::default();
        measurements.add_angle(0, 1, 2, Some(f32::NAN));
        assert!(measurements.validate_for_project(3).is_err());
    }

    #[test]
    fn impossible_angle_and_dihedral_ranges_are_rejected() {
        for value in [-0.01, 180.01, f32::NAN, f32::INFINITY] {
            let mut measurements = Measurements::default();
            measurements.add_angle(0, 1, 2, Some(value));
            assert!(measurements.validate_for_project(3).is_err(), "angle {value}");
        }
        for value in [-180.01, 180.01, 540.0, f32::NAN, f32::NEG_INFINITY] {
            let mut measurements = Measurements::default();
            measurements.add_dihedral(0, 1, 2, 3, Some(value));
            assert!(measurements.validate_for_project(4).is_err(), "dihedral {value}");
        }
        let mut boundaries = Measurements::default();
        boundaries.add_angle(0, 1, 2, Some(0.0));
        boundaries.add_angle(0, 2, 1, Some(180.0));
        boundaries.add_dihedral(0, 1, 2, 3, Some(-180.0));
        boundaries.add_dihedral(1, 0, 2, 3, Some(180.0));
        assert!(boundaries.validate_for_project(4).is_ok());
    }

    #[test]
    fn invalid_distances_are_rejected_by_project_validation() {
        let mut measurements = Measurements::default();
        measurements.new_pair(0, 1, f32::NAN);
        assert!(measurements.validate_for_project(2).is_err());
        measurements.pairs[0].distance = f32::INFINITY;
        assert!(measurements.validate_for_project(2).is_err());
        measurements.pairs[0].distance = -1.0;
        assert!(measurements.validate_for_project(2).is_err());
        measurements.pairs[0].distance = 0.0;
        assert!(measurements.validate_for_project(2).is_ok());
    }

    #[test]
    fn measurement_ron_accepts_existing_values_and_undefined_values() {
        let existing: AngleMeasure =
            ron::from_str("(id:1,a:0,b:1,c:2,degrees:104.5)").unwrap();
        assert_eq!(existing.degrees, Some(104.5));
        let encoded_existing = ron::ser::to_string(&existing).unwrap();
        assert!(!encoded_existing.contains("Some"), "{encoded_existing}");
        let decoded_existing: AngleMeasure = ron::from_str(&encoded_existing).unwrap();
        assert_eq!(decoded_existing.degrees, Some(104.5));
        let explicit_some: AngleMeasure =
            ron::from_str("(id:3,a:0,b:1,c:2,degrees:Some(104.5))").unwrap();
        assert_eq!(explicit_some.degrees, Some(104.5));
        let missing: AngleMeasure = ron::from_str("(id:4,a:0,b:1,c:2)").unwrap();
        assert_eq!(missing.degrees, None);
        let legacy_dihedral: DihedralMeasure =
            ron::from_str("(id:1,a:0,b:1,c:2,d:3,degrees:60.0)").unwrap();
        assert_eq!(legacy_dihedral.degrees, Some(60.0));
        let missing_dihedral: DihedralMeasure =
            ron::from_str("(id:2,a:0,b:1,c:2,d:3)").unwrap();
        assert_eq!(missing_dihedral.degrees, None);

        let undefined: AngleMeasure =
            ron::from_str("(id:2,a:0,b:1,c:2,degrees:None)").unwrap();
        assert_eq!(undefined.degrees, None);
        let encoded = ron::ser::to_string(&undefined).unwrap();
        let decoded: AngleMeasure = ron::from_str(&encoded).unwrap();
        assert_eq!(decoded.degrees, None);
    }
}
