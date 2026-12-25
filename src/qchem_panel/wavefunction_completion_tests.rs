use super::*;
use crate::{
    molecule::Molecule,
    orbitals::{molden::parse_molden, OrbitalState},
    trajectory::TrajectoryState,
};
const MOLDEN: &str = include_str!("../../tests/fixtures/tracking_water_a.molden");
struct Directory(PathBuf);
impl Directory {
    fn new() -> Self {
        let p = std::env::temp_dir().join(format!(
            "beavyr-qc-wave-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&p).unwrap();
        Self(p)
    }
}
impl Drop for Directory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn geometry() -> Molecule {
    let d = parse_molden(MOLDEN).unwrap();
    Molecule {
        atoms: d.atoms,
        pos: d.positions,
        ..Molecule::empty()
    }
}
fn output(dir: &Path, job: JobType) -> QcRunOutput {
    let path = dir.join("wave.molden");
    fs::write(&path, MOLDEN).unwrap();
    QcRunOutput {
        scan: None,
        job,
        program: QcProgram::PySCF,
        log: "finished".into(),
        trajectory_text: None,
        hessian_path: None,
        molden_path: Some(path),
        saveable: vec![],
        kept_dir: Some(dir.to_owned()),
        energetics: Default::default(),
        scf: vec![],
        converged: Some(true),
    }
}
fn complete(output: QcRunOutput, mol: Molecule, requested: bool, cancelled: bool) -> App {
    complete_configured(output, mol, requested, cancelled, |_| {})
}

fn complete_configured(
    output: QcRunOutput,
    mol: Molecule,
    requested: bool,
    cancelled: bool,
    configure: impl FnOnce(&mut App),
) -> App {
    let pool = AsyncComputeTaskPool::get_or_init(bevy::tasks::TaskPool::default);
    let worker = pool.spawn(async move { Ok(output) });
    let start = Instant::now();
    while !worker.is_finished() && start.elapsed() < Duration::from_secs(5) {
        std::thread::sleep(Duration::from_millis(1));
    }
    assert!(worker.is_finished());
    let task = QcRunTask {
        task: Some(worker),
        wavefunction_requested: requested,
        cancel: Some(Arc::new(AtomicBool::new(cancelled))),
        ..Default::default()
    };
    let mut app = App::new();
    app.insert_resource(task)
        .insert_resource(mol)
        .init_resource::<crate::qchem_panel::QcPanelState>()
        .init_resource::<crate::ui_layout::UiLayout>()
        .init_resource::<TrajectoryState>()
        .init_resource::<crate::settings::MolSettings>()
        .init_resource::<crate::qchem_interfaces::xtb_optimize::XtbOptimizationTask>()
        .init_resource::<crate::qchem_interfaces::xtb_optimize::XtbPanelState>()
        .init_resource::<crate::qchem_interfaces::xtb_freq::XtbFreqPanelState>()
        .init_resource::<crate::qchem_interfaces::xtb_freq::XtbFrequencyTask>()
        .init_resource::<crate::uvvis::UvVisState>()
        .init_resource::<OrbitalState>()
        .init_resource::<crate::trajectory_wavefunctions::State>()
        .add_message::<crate::events::MoleculeChanged>()
        .add_systems(Update, poll_qc_run);
    app.world_mut()
        .resource_mut::<crate::trajectory_wavefunctions::State>()
        .follow = true;
    app.world_mut().resource_mut::<OrbitalState>().show_surface = false;
    configure(&mut app);
    app.update();
    app
}
#[test]
fn single_point_opens_surface_and_replaces_old_trajectory_follow() {
    let dir = Directory::new();
    let app = complete(
        output(&dir.0, JobType::SinglePoint),
        geometry(),
        true,
        false,
    );
    let w = app.world();
    let orbital = w.resource::<OrbitalState>();
    assert!(orbital.data.is_some() && orbital.show_surface && orbital.selected.is_some());
    assert!(
        w.resource::<crate::ui_layout::UiLayout>().open[crate::ui_layout::Tab::Surface.index()]
    );
    assert!(
        !w.resource::<crate::trajectory_wavefunctions::State>()
            .follow
    );
    assert!(!w.resource::<QcRunTask>().last_is_error);
}
#[test]
fn optimization_wavefunction_keeps_the_final_matching_geometry() {
    for job in [JobType::Optimize, JobType::OptimizeThenFrequencies] {
        let dir = Directory::new();
        let final_mol = geometry();
        let mut initial = final_mol.clone();
        initial.pos[1].x += 0.2;
        let frame = |m: &Molecule| crate::trajectory::TrajectoryFrame {
            atoms: m.atoms.clone(),
            pos: m.pos.clone(),
            metadata: Default::default(),
        };
        let frames = vec![frame(&initial), frame(&final_mol)];
        let mut out = output(&dir.0, job);
        out.trajectory_text = Some(crate::trajectory_data::xyz(&frames, [0, 1]));
        let app = complete(out, initial, true, false);
        let w = app.world();
        assert_eq!(w.resource::<TrajectoryState>().current_frame, 1);
        assert!(!w.resource::<TrajectoryState>().playing);
        assert!(wavefunction_output::matches(
            w.resource::<OrbitalState>().data.as_ref().unwrap(),
            &w.resource::<Molecule>().atoms,
            &w.resource::<Molecule>().pos
        ));
    }
}
#[test]
fn opt_freq_keeps_the_optimization_path_at_its_equilibrium_frame() {
    use crate::qchem_interfaces::{hessian_io, xtb_freq::XtbFrequencyTask};
    use crate::ui_layout::{Tab, UiLayout};

    let dir = Directory::new();
    let final_mol = geometry();
    let mut initial = final_mol.clone();
    initial.pos[1].x += 0.2;
    let frame = |m: &Molecule| crate::trajectory::TrajectoryFrame {
        atoms: m.atoms.clone(),
        pos: m.pos.clone(),
        metadata: Default::default(),
    };
    let frames = [frame(&initial), frame(&final_mol)];
    let n = 3 * final_mol.atoms.len();
    let hessian = hessian_io::HessianData {
        atoms: final_mol.atoms.clone(),
        masses_amu: final_mol
            .atoms
            .iter()
            .map(|symbol| crate::molecule::atomic_mass_amu(symbol).unwrap())
            .collect(),
        coords_bohr: final_mol
            .pos
            .iter()
            .flat_map(|p| p.to_array().map(|x| f64::from(x) / hessian_io::BOHR))
            .collect(),
        hessian: ndarray::Array2::eye(n),
        frequency_scale_factor: None,
        ir_intensities: Vec::new(),
    };
    let path = dir.0.join("final.hess");
    hessian_io::save(&path, &hessian).unwrap();
    for program in [QcProgram::So3lr, QcProgram::PySCF] {
        let mut out = output(&dir.0, JobType::OptimizeThenFrequencies);
        out.program = program;
        out.molden_path = None;
        out.hessian_path = Some(path.clone());
        out.trajectory_text = Some(crate::trajectory_data::xyz(&frames, [0, 1]));
        let app = complete(out, initial.clone(), false, false);
        let world = app.world();
        let freq = world.resource::<XtbFrequencyTask>();
        assert!(freq.result.is_some(), "{:?}", freq.last_message);
        // The UI consumes pending_geometry by clearing the player for a new file.
        assert!(freq.pending_geometry.is_none());
        let traj = world.resource::<TrajectoryState>();
        assert_eq!(traj.frames.len(), 2);
        assert_eq!(traj.current_frame, 1);
        assert!(!traj.playing);
        assert_eq!(world.resource::<Molecule>().pos, traj.frames[1].pos);
        assert!(world.resource::<UiLayout>().open[Tab::Trajectory.index()]);
        assert!(world.resource::<UiLayout>().open[Tab::Vibrations.index()]);
    }
}

#[test]
fn frequency_replacement_applies_equilibrium_to_a_displaced_molecule() {
    use crate::qchem_interfaces::{hessian_io, xtb_freq};
    use crate::trajectory::PlaybackMode;

    let dir = Directory::new();
    let equilibrium = geometry();
    let mut displaced = equilibrium.clone();
    displaced.pos[0].x += 0.75;
    let n = 3 * equilibrium.atoms.len();
    let hessian = hessian_io::HessianData {
        atoms: equilibrium.atoms.clone(),
        masses_amu: equilibrium
            .atoms
            .iter()
            .map(|symbol| crate::molecule::atomic_mass_amu(symbol).unwrap())
            .collect(),
        coords_bohr: equilibrium
            .pos
            .iter()
            .flat_map(|position| position.to_array().map(|x| f64::from(x) / hessian_io::BOHR))
            .collect(),
        hessian: ndarray::Array2::eye(n),
        frequency_scale_factor: None,
        ir_intensities: Vec::new(),
    };
    let path = dir.0.join("replacement.hess");
    hessian_io::save(&path, &hessian).unwrap();
    let mut out = output(&dir.0, JobType::Frequencies);
    out.molden_path = None;
    out.hessian_path = Some(path);
    out.trajectory_text = None;
    out.converged = None;

    let app = complete_configured(out, displaced, false, false, |app| {
        app.world_mut()
            .resource_mut::<xtb_freq::XtbFreqPanelState>()
            .selected_mode = Some(0);
        let mut trajectory = TrajectoryState::default();
        trajectory.mode = PlaybackMode::Loop;
        trajectory.playing = true;
        app.insert_resource(trajectory);
    });
    let world = app.world();
    let frequency = world.resource::<xtb_freq::XtbFrequencyTask>();
    let result = frequency.result.as_ref().unwrap();
    assert_eq!(world.resource::<Molecule>().pos, result.coords_angstrom);
    assert!(frequency.pending_geometry.is_none());
    assert!(world
        .resource::<xtb_freq::XtbFreqPanelState>()
        .selected_mode
        .is_none());
    let trajectory = world.resource::<TrajectoryState>();
    assert!(!trajectory.playing);
    assert_eq!(trajectory.frames.len(), 1);
    assert_eq!(world.resource::<Molecule>().pos, trajectory.frames[0].pos);
}

#[test]
fn failed_hessian_completion_preserves_the_previous_viewer_and_result() {
    use crate::qchem_interfaces::{hessian_io, xtb_freq};
    use crate::ui_layout::{Tab, UiLayout};

    let dir = Directory::new();
    let previous_mol = geometry();
    let n = 3 * previous_mol.atoms.len();
    let previous_hessian = hessian_io::HessianData {
        atoms: previous_mol.atoms.clone(),
        masses_amu: previous_mol
            .atoms
            .iter()
            .map(|symbol| crate::molecule::atomic_mass_amu(symbol).unwrap())
            .collect(),
        coords_bohr: previous_mol
            .pos
            .iter()
            .flat_map(|position| position.to_array().map(|x| f64::from(x) / hessian_io::BOHR))
            .collect(),
        hessian: ndarray::Array2::eye(n),
        frequency_scale_factor: None,
        ir_intensities: Vec::new(),
    };
    let previous_path = dir.0.join("previous.hess");
    hessian_io::save(&previous_path, &previous_hessian).unwrap();
    let previous_coords: Vec<f64> = previous_mol
        .pos
        .iter()
        .flat_map(|position| position.to_array().map(f64::from))
        .collect();
    let mut previous_panel = xtb_freq::XtbFreqPanelState::default();
    previous_panel.frequency_scale = 0.97;
    let mut previous_task = xtb_freq::XtbFrequencyTask::default();
    assert!(xtb_freq::load_calculation_hessian(
        &previous_path,
        &previous_mol.atoms,
        &previous_coords,
        1,
        &mut previous_panel,
        &mut previous_task,
    ));
    previous_task.pending_geometry = None;
    previous_panel.thermo_window_open = true;
    let expected_frequencies = previous_task
        .result
        .as_ref()
        .unwrap()
        .frequencies_cm1
        .clone();

    let mut replacement_mol = previous_mol.clone();
    replacement_mol.pos[0].x += 0.5;
    let frame = |molecule: &Molecule| crate::trajectory::TrajectoryFrame {
        atoms: molecule.atoms.clone(),
        pos: molecule.pos.clone(),
        metadata: Default::default(),
    };
    let frames = [frame(&previous_mol), frame(&replacement_mol)];
    let bad_path = dir.0.join("broken.hess");
    fs::write(&bad_path, "not a Hessian\n").unwrap();
    let mut out = output(&dir.0, JobType::OptimizeThenFrequencies);
    out.molden_path = None;
    out.hessian_path = Some(bad_path);
    out.trajectory_text = Some(crate::trajectory_data::xyz(&frames, [0, 1]));

    let app = complete_configured(
        out,
        previous_mol.clone(),
        false,
        false,
        move |app| {
            app.insert_resource(previous_panel);
            app.insert_resource(previous_task);
            app.world_mut()
                .resource_mut::<UiLayout>()
                .open[Tab::Vibrations.index()] = true;
        },
    );
    let world = app.world();
    assert_eq!(world.resource::<Molecule>().pos, previous_mol.pos);
    assert!(world.resource::<TrajectoryState>().frames.is_empty());
    let frequency = world.resource::<xtb_freq::XtbFrequencyTask>();
    assert_eq!(
        frequency.result.as_ref().unwrap().frequencies_cm1,
        expected_frequencies
    );
    let panel = world.resource::<xtb_freq::XtbFreqPanelState>();
    assert_eq!(panel.frequency_scale, 0.97);
    assert!(panel.thermo_window_open);
    assert!(world.resource::<UiLayout>().open[Tab::Vibrations.index()]);
    assert!(world.resource::<QcRunTask>().last_is_error);
    assert!(world
        .resource::<QcRunTask>()
        .last_message
        .as_deref()
        .unwrap()
        .contains("preserved"));
}

#[test]
fn missing_empty_or_malformed_trajectories_are_not_reported_as_success() {
    for trajectory in [
        None,
        Some(String::new()),
        Some("not an XYZ trajectory\n".into()),
        Some("0\ncomment\n".into()),
    ] {
        let dir = Directory::new();
        let initial = geometry();
        let mut out = output(&dir.0, JobType::Optimize);
        out.molden_path = None;
        out.trajectory_text = trajectory;
        out.converged = Some(true);
        let app = complete(out, initial.clone(), false, false);
        let world = app.world();
        assert!(world.resource::<QcRunTask>().last_is_error);
        assert_eq!(world.resource::<Molecule>().pos, initial.pos);
        assert!(world.resource::<TrajectoryState>().frames.is_empty());
    }
}

#[test]
fn missing_or_invalid_wavefunctions_are_reported_and_changed_structure_is_preserved() {
    let dir = Directory::new();
    let mut out = output(&dir.0, JobType::SinglePoint);
    out.molden_path = None;
    let app = complete(out, geometry(), true, false);
    assert!(app.world().resource::<QcRunTask>().last_is_error);
    let out = output(&dir.0, JobType::SinglePoint);
    fs::write(out.molden_path.as_ref().unwrap(), "broken").unwrap();
    let app = complete(out, geometry(), true, false);
    assert!(app.world().resource::<QcRunTask>().last_is_error);
    let mut edited = geometry();
    edited.pos[0].x += 1.;
    let app = complete(
        output(&dir.0, JobType::SinglePoint),
        edited.clone(),
        true,
        false,
    );
    assert_eq!(app.world().resource::<Molecule>().pos, edited.pos);
    assert!(app.world().resource::<OrbitalState>().data.is_none());
}
#[test]
fn cancelled_completion_does_not_load_wavefunction() {
    let dir = Directory::new();
    let app = complete(output(&dir.0, JobType::SinglePoint), geometry(), true, true);
    assert!(app.world().resource::<OrbitalState>().data.is_none());
    assert!(app.world().resource::<QcRunTask>().last.is_none());
}
#[test]
fn xtb_and_behemoth_request_their_native_molden_flag() {
    for (p, flag) in [
        (QcProgram::Xtb, "--molden"),
        (QcProgram::Behemoth, "--wf2molden"),
    ] {
        let mut c = std::process::Command::new("unused");
        wavefunction_output::request(&mut c, p);
        assert_eq!(
            c.get_args().collect::<Vec<_>>(),
            [std::ffi::OsStr::new(flag)]
        );
    }
}
#[test]
#[ignore = "requires BEAVYR_TEST_XTB pointing to an installed executable"]
fn native_xtb_wavefunctions_load_for_energy_and_optimization() {
    let binary = PathBuf::from(std::env::var("BEAVYR_TEST_XTB").unwrap());
    for job in [JobType::SinglePoint, JobType::Optimize] {
        let dir = Directory::new();
        let m = geometry();
        let coords = m
            .pos
            .iter()
            .flat_map(|p| p.to_array().map(f64::from))
            .collect::<Vec<_>>();
        let mut config = MethodConfig::default();
        config.nproc = 1;
        let out = run_cancellable(
            QcProgram::Xtb,
            None,
            job,
            &binary,
            &dir.0,
            &m.atoms,
            &coords,
            0,
            1,
            &config,
            Default::default(),
            true,
            None,
            &AtomicBool::new(false),
            &Mutex::new(None),
        )
        .unwrap();
        assert!(out.molden_path.as_ref().unwrap().is_file());
        let app = complete(out, m, true, false);
        assert!(
            !app.world().resource::<QcRunTask>().last_is_error,
            "{:?}",
            app.world().resource::<QcRunTask>().last_message
        );
        assert!(app.world().resource::<OrbitalState>().data.is_some());
        assert!(!app.world().resource::<TrajectoryState>().playing);
    }
}
