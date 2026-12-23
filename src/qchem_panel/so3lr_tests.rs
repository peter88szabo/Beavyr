use super::*;
use crate::qchem_interfaces::{
    job::{
        scan,
        search::{Coordinates, Driver},
    },
    so3lr::Model,
};

const WATER: [f64; 9] = [0., 0., 0., 1.02, 0., 0., -0.25, 0.96, 0.];

fn dir() -> PathBuf {
    create_xtb_run_dir(&std::env::temp_dir()).unwrap()
}

fn water() -> [String; 3] {
    ["O", "H", "H"].map(String::from)
}

#[test]
fn fire_plot_preserves_the_initial_frame_and_records_the_actual_calculator() {
    use crate::qchem_interfaces::xtb_optimize::{
        energy_history_window, history_from_beavyr_trajectory,
    };
    use bevy_egui::egui;
    let text = "1\ncycle 0 E = -10.0 Eh\nH 0 0 0\n1\ncycle 1 E = -10.1 Eh\nH 1 0 0\n";
    let history = history_from_beavyr_trajectory(text);
    assert_eq!(history.len(), 2);
    assert_eq!((history[0].iteration, history[1].iteration), (0, 1));
    assert_eq!(
        history_from_beavyr_trajectory(&text.replace("cycle 0 ", "cycle 1 "))[0].iteration,
        1
    );
    let ctx = egui::Context::default();
    let draw = || {
        ctx.run_ui(Default::default(), |ui| {
            energy_history_window(ui.ctx(), &mut true, Some(QcProgram::So3lr), &history, true);
        })
    };
    draw().textures_delta.clear();
    let mut frame = draw();
    frame.textures_delta.clear();
    let labels: Vec<_> = frame
        .shapes
        .iter()
        .filter_map(|s| match &s.shape {
            egui::Shape::Text(t) => Some(t.galley.text()),
            _ => None,
        })
        .collect();
    assert!(
        labels.contains(&"SO3LR / Tauri · Energy history"),
        "{labels:?}"
    );
    assert!(labels
        .iter()
        .any(|label| label.contains("stopped before convergence")));
    assert_eq!(labels.iter().filter(|&&s| s == "0").count(), 1);
    assert_eq!(labels.iter().filter(|&&s| s == "1").count(), 1);
}

#[test]
fn validates_each_checkpoint_and_removes_placeholders_from_python_input() {
    let mut config = MethodConfig::default();
    let atoms = ["X", "Fe", "Cl"].map(String::from);
    for model in Model::ALL {
        config.so3lr.model = model;
        assert!(model.validate(&water()).is_ok());
        assert!(model.validate(&["X".into()]).is_err());
        assert!(model.validate(&["Rn".into()]).is_err());
        let script = so3lr::script_text(JobType::Gradient, 1, 1, &config, &atoms, &WATER);
        if model == Model::Original {
            assert!(script.unwrap_err().contains("Fe"));
        } else {
            assert!(model.validate(&["At".into()]).is_ok());
            let script = script.unwrap();
            assert!(script.contains(&format!("MODEL = {:?}", model.keyword())));
            assert!(script.contains("NUMBERS = [26, 17]"));
            assert!(script.contains("POSITIONS_ANGSTROM = [1.02, 0.0, 0.0, -0.25, 0.96, 0.0]"));
            assert!(script.contains("CHARGE = 1\nMULTIPLICITY = 1"));
        }
    }
}

#[test]
fn settings_round_trip_and_old_jobs_get_defaults() {
    let mut config = MethodConfig::default();
    config.so3lr.model = Model::TauriS2602;
    config.so3lr.fire_max_steps = 32;
    config.so3lr.fire_force = 0.003;
    config.search.driver = Driver::Beavyr;
    let text = ron::to_string(&config).unwrap();
    assert_eq!(ron::from_str::<MethodConfig>(&text).unwrap(), config);
    let old = text.replacen(
        &format!("so3lr:{},", ron::to_string(&config.so3lr).unwrap()),
        "",
        1,
    );
    assert_ne!(old, text);
    let legacy: MethodConfig = ron::from_str(&old).unwrap();
    assert_eq!(legacy.so3lr, Default::default());
    assert_eq!(legacy.search.driver, Driver::Beavyr);
}

#[test]
fn invalid_limits_or_missing_final_values_do_not_look_successful() {
    let mut config = MethodConfig::default();
    for force in [0., -0.1, f64::NAN, f64::INFINITY] {
        config.so3lr.fire_force = force;
        assert!(so3lr::script_text(JobType::Optimize, 0, 1, &config, &water(), &WATER).is_err());
    }
    config.so3lr.fire_force = 0.01;
    config.so3lr.fire_max_steps = 0;
    assert!(so3lr::script_text(JobType::Optimize, 0, 1, &config, &water(), &WATER).is_err());
    assert!(so3lr::script_text(JobType::SinglePoint, 0, 1, &config, &water(), &WATER).is_ok());
    assert!(so3lr::energy("SO3LR energy (Eh) = -0.5\nSO3LR energy (Eh) = nan").is_err());
    assert!(so3lr::energy("SO3LR energy (Eh) = inf").is_err());
    assert!(so3lr::convergence("SO3LR FIRE converged = maybe").is_err());
    assert!(so3lr::convergence("").is_err());
}

#[test]
fn unconverged_fire_retains_the_trajectory_and_skips_any_hessian() {
    let root = dir();
    let xyz = "3\ncycle 0 E = -0.4 Eh\nO 0 0 0\nH 1.02 0 0\nH -0.25 0.96 0\n";
    for file in [so3lr::FINAL, so3lr::TRAJECTORY] {
        fs::write(root.join(file), xyz).unwrap();
    }
    fs::write(root.join(so3lr::HESSIAN), "unusable").unwrap();
    let log = "SO3LR FIRE converged = no\nSO3LR energy (Eh) = -0.4\n";
    let out = results(
        JobType::OptimizeThenFrequencies,
        &root,
        &water(),
        log.into(),
    )
    .unwrap();
    assert_eq!(out.converged, Some(false));
    assert_eq!(out.trajectory_text.as_deref(), Some(xyz));
    assert!(out.hessian_path.is_none());
    assert!(!out
        .saveable
        .iter()
        .any(|(label, _)| label.contains("Hessian")));
    fs::write(root.join(so3lr::TRAJECTORY), xyz.replace("-0.4", "nan")).unwrap();
    assert!(results(JobType::Optimize, &root, &water(), log.into()).is_err());
    fs::write(root.join(so3lr::TRAJECTORY), xyz).unwrap();
    fs::write(root.join(so3lr::FINAL), xyz.replace("O ", "S ")).unwrap();
    assert!(results(JobType::Optimize, &root, &water(), log.into()).is_err());
    fs::remove_dir_all(root).unwrap();
}

#[test]
fn unsupported_jobs_and_orbitals_are_rejected_before_launch() {
    for (job, orbitals) in [(JobType::Mecp, false), (JobType::SinglePoint, true)] {
        let path = dir();
        let response = run_cancellable(
            QcProgram::So3lr,
            Some(QcMethod::So3lr),
            job,
            Path::new(""),
            &path,
            &water(),
            &WATER,
            0,
            1,
            &MethodConfig::default(),
            Default::default(),
            orbitals,
            None,
            &AtomicBool::new(false),
            &Mutex::new(None),
        );
        assert!(response.is_err());
        assert_eq!(fs::read_dir(&path).unwrap().count(), 0);
        fs::remove_dir_all(path).unwrap();
    }
}

// Exercise the same entry point as the calculator panel. These opt-in tests
// use the configured interpreter and real weights. Run with one test thread.
fn calculate(
    job: JobType,
    mut cfg: MethodConfig,
    atoms: &[String],
    xyz: &[f64],
    charge: i32,
    spin: i32,
) -> QcRunOutput {
    let root = dir();
    cfg.nproc = 4;
    let slot = Mutex::new(None);
    let out = run_cancellable(
        QcProgram::So3lr,
        Some(QcMethod::So3lr),
        job,
        Path::new(""),
        &root,
        atoms,
        xyz,
        charge,
        spin,
        &cfg,
        Default::default(),
        false,
        None,
        &AtomicBool::new(false),
        &slot,
    )
    .unwrap_or_else(|e| panic!("{}: {e}", root.display()));
    assert!(slot.lock().unwrap().is_none());
    assert!(out.saveable.iter().all(|(_, p)| p.is_file()));
    println!(
        "{} {job:?} {:?} {:?} {}",
        cfg.so3lr.model.keyword(),
        out.energetics.final_energy_hartree,
        out.converged,
        root.display()
    );
    out
}

fn check_water_minimum(out: &QcRunOutput) {
    assert_eq!(out.converged, Some(true), "{}", out.log);
    let trajectory =
        crate::trajectory::parse_multi_xyz(out.trajectory_text.as_ref().unwrap()).unwrap();
    assert!(trajectory.len() > 1);
    assert!(trajectory.iter().all(|frame| frame.atoms == water()));
    let e = out.energetics.final_energy_hartree.unwrap();
    assert!((e + 0.423966).abs() < 0.00001);
    if out.job.produces_frequencies() {
        let data = hessian_io::load(out.hessian_path.as_ref().unwrap(), None).unwrap();
        assert_eq!(data.atoms, water());
        let modes = crate::normalmode::normal_modes(
            &data.masses_amu,
            &data.hessian,
            false,
            &data.coords_bohr,
        )
        .unwrap();
        assert_eq!(modes.positive_indices.len(), 3);
        assert!(modes.negative_indices.is_empty());
    }
}

#[test]
#[ignore = "requires SO3LR 0.2.1 and the Tauri models"]
fn installed_fire_optimization_and_forced_stop() {
    let mut cfg = MethodConfig::default();
    let job = JobType::OptimizeThenFrequencies;
    let out = calculate(job, cfg.clone(), &water(), &WATER, 0, 1);
    check_water_minimum(&out);
    fs::remove_dir_all(out.kept_dir.unwrap()).unwrap();
    cfg.so3lr.fire_max_steps = 1;
    let stopped = calculate(job, cfg, &water(), &WATER, 0, 1);
    assert_eq!(stopped.converged, Some(false));
    assert!(stopped.hessian_path.is_none());
    assert!(stopped.log.contains("Frequencies skipped"));
    fs::remove_dir_all(stopped.kept_dir.unwrap()).unwrap();
}

#[test]
#[ignore = "requires SO3LR 0.2.1 and the Tauri models"]
fn installed_beavyr_minima_and_modes() {
    use crate::qchem_interfaces::job::search::MinimumAlgorithm::*;
    use Coordinates::*;
    for (coordinates, algorithm) in [
        (Primitive, Bfgs),
        (Cartesian, Bfgs),
        (Pulay, Bfgs),
        (Cartesian, Bb1),
        (Cartesian, Bb2),
        (Cartesian, SteepestDescent),
        (Primitive, SteepestDescent),
        (Pulay, SteepestDescent),
    ] {
        let mut cfg = MethodConfig::default();
        cfg.search.driver = Driver::Beavyr;
        cfg.search.minimum.coordinates = coordinates;
        cfg.search.minimum.algorithm = algorithm;
        println!("Beavyr {coordinates:?} {algorithm:?}");
        let job = if coordinates == Primitive && algorithm == Bfgs {
            JobType::OptimizeThenFrequencies
        } else {
            JobType::Optimize
        };
        let out = calculate(job, cfg, &water(), &WATER, 0, 1);
        check_water_minimum(&out);
        fs::remove_dir_all(out.kept_dir.unwrap()).unwrap();
    }
}

#[test]
#[ignore = "requires SO3LR 0.2.1, the Tauri models and an optimized build"]
fn installed_potassium_crown_from_the_builder() {
    use crate::molecule_builder::{coordination, crown};
    let mut mol = crate::molecule::Molecule::empty();
    coordination::place(
        &mut mol,
        None,
        &coordination::Template {
            geometry: coordination::Geometry::Crown(crown::Plan {
                units: 6,
                copies: 1,
                guest: crown::Guest::Element("K"),
            }),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(mol.atoms.len(), 43);
    let xyz: Vec<_> = mol
        .pos
        .iter()
        .flat_map(|p| p.as_dvec3().to_array())
        .collect();
    let mut cfg = MethodConfig::default();
    cfg.search.driver = Driver::Beavyr;
    cfg.search.minimum.max_cycles = 50;
    let out = calculate(JobType::Optimize, cfg, &mol.atoms, &xyz, 1, 1);
    assert_eq!(out.converged, Some(true), "{}", out.log);
    let energy = out.energetics.final_energy_hartree.unwrap();
    assert!((energy + 7.39560).abs() < 0.0001, "{energy} Eh");
    let frames = crate::trajectory::parse_multi_xyz(out.trajectory_text.as_ref().unwrap()).unwrap();
    assert!(frames.len() > 2);
    for pair in frames.windows(2) {
        assert_eq!(pair[0].atoms, mol.atoms);
        assert!(pair[0]
            .pos
            .iter()
            .zip(&pair[1].pos)
            .all(|(p, q)| p.distance(*q) < 0.22));
    }
    let dir = out.kept_dir.unwrap();
    let energies: Vec<f64> = fs::read_to_string(dir.join("search.csv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| line.split_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(energies.len(), frames.len());
    assert!(energies.windows(2).all(|pair| pair[1] <= pair[0]));
    fs::remove_dir_all(dir).unwrap();
}

#[test]
#[ignore = "requires SO3LR 0.2.1 and the Tauri models"]
fn installed_all_models_run_native_fire() {
    for model in Model::ALL {
        let mut cfg = MethodConfig::default();
        cfg.so3lr.model = model;
        let out = calculate(JobType::Optimize, cfg, &water(), &WATER, 0, 1);
        assert_eq!(out.converged, Some(true), "{}", out.log);
        let energies = crate::qchem_interfaces::behemoth::parse_trajectory_energies(
            out.trajectory_text.as_ref().unwrap(),
        );
        assert!(energies.len() > 2 && energies.last() < energies.first());
        assert!(
            (out.energetics.final_energy_hartree.unwrap() - energies.last().unwrap()).abs() < 1e-10
        );
        fs::remove_dir_all(out.kept_dir.unwrap()).unwrap();
    }
}

#[test]
#[ignore = "requires SO3LR 0.2.1 and the Tauri models"]
fn installed_ase_energy_and_hessian_in_atomic_units() {
    let cfg = MethodConfig::default();
    let e = calculate(JobType::SinglePoint, cfg.clone(), &water(), &WATER, 0, 1);
    let out = calculate(JobType::Hessian, cfg, &water(), &WATER, 0, 1);
    let hess = out
        .saveable
        .iter()
        .find(|(name, _)| name.contains("Hessian"))
        .unwrap();
    let data = hessian_io::load(&hess.1, None).unwrap();
    let factor = 0.529177210903_f64.powi(2) / 27.211386245988;
    // Independent ASE double-precision Hessian, cross-checked by displacing O.
    assert!((data.hessian[[0, 0]] - 39.99414076 * factor).abs() < 1e-7);
    assert!((data.hessian[[0, 3]] + 32.24753696 * factor).abs() < 1e-7);
    assert!((data.coords_bohr[3] - WATER[3] / 0.529177210903).abs() < 1e-7);
    assert!(
        (e.energetics.final_energy_hartree.unwrap() - out.energetics.final_energy_hartree.unwrap())
            .abs()
            < 1e-9
    );
    fs::remove_dir_all(e.kept_dir.unwrap()).unwrap();
    fs::remove_dir_all(out.kept_dir.unwrap()).unwrap();
}

#[test]
#[ignore = "requires SO3LR 0.2.1 and the Tauri models"]
fn installed_gradients_for_all_models_and_an_iron_complex() {
    for model in Model::ALL {
        let mut cfg = MethodConfig::default();
        cfg.so3lr.model = model;
        let out = calculate(JobType::Gradient, cfg, &water(), &WATER, 0, 1);
        let root = out.kept_dir.unwrap();
        let (energy, g) = gradient::read(QcProgram::So3lr, &root, 3, &out.log).unwrap();
        assert!(g.iter().all(|v| v.is_finite()));
        assert_eq!(g.len(), 9);
        if model == Model::TauriM2606 {
            // Independent ASE reference (eV, eV/Å) for the coordinates above.
            assert!((energy + 11.423788125117342 / 27.211386245988).abs() < 1e-8);
            assert!((g[0] + 2.16349662 * 0.529177210903 / 27.211386245988).abs() < 1e-7);
        }
        fs::remove_dir_all(root).unwrap();
    }
    let atoms = ["Fe", "Cl", "Cl", "Cl", "Cl"].map(String::from);
    let xyz = [
        0., 0., 0., 1.3, 1.3, 1.3, -1.3, -1.3, 1.3, -1.3, 1.3, -1.3, 1.3, -1.3, -1.3,
    ];
    let out = calculate(
        JobType::Gradient,
        MethodConfig::default(),
        &atoms,
        &xyz,
        -1,
        6,
    );
    assert!(out.log.contains("Charge -1  multiplicity 6"));
    fs::remove_dir_all(out.kept_dir.unwrap()).unwrap();
}

#[test]
#[ignore = "requires SO3LR 0.2.1 and the Tauri models"]
fn installed_constrained_and_rigid_scans() {
    for mode in [scan::Mode::Rigid, scan::Mode::Relaxed] {
        let mut cfg = MethodConfig::default();
        cfg.scan.mode = mode;
        cfg.scan.atoms = "1 2".into();
        cfg.scan.start = 0.95;
        cfg.scan.end = 1.05;
        cfg.scan.points = 3;
        let out = calculate(JobType::Scan, cfg, &water(), &WATER, 0, 1);
        let report = out.scan.unwrap();
        assert!(report.complete, "{}", report.message);
        assert_eq!(report.points.len(), 3);
        assert!(report
            .points
            .iter()
            .all(|p| p.energy.is_finite() && (p.actual - p.target).abs() < 1e-4));
        fs::remove_dir_all(out.kept_dir.unwrap()).unwrap();
    }
}

#[test]
#[ignore = "requires SO3LR 0.2.1 and the Tauri models"]
fn installed_transition_state_search() {
    let mut cfg = MethodConfig::default();
    cfg.search.ts.coordinate_mode =
        crate::optimizer::transition_state::TransitionStateCoordinateMode::Cartesian;
    cfg.search.ts.max_cycles = 30;
    let atoms = ["N", "H", "H", "H"].map(String::from);
    let xyz = [
        0., 0., 0., 1., 0., 0., -0.5, 0.8660254, 0., -0.5, -0.8660254, 0.,
    ];
    let out = calculate(JobType::TransitionState, cfg, &atoms, &xyz, 0, 1);
    println!("{}", out.log);
    assert_eq!(out.converged, Some(true));
    assert!(out.log.contains("Negative modes: 1"));
    fs::remove_dir_all(out.kept_dir.unwrap()).unwrap();
}
