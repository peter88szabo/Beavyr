use super::*;
use std::os::unix::fs::PermissionsExt;

#[test]
#[ignore = "requires the configured Python environment with PySCF and geometric"]
fn real_pyscf_preserves_actual_optimization_convergence() {
    use crate::qchem_interfaces::pyscf_run;

    let config = MethodConfig {
        functional: "hf".into(),
        basis: "sto-3g".into(),
        nproc: 1,
        ..Default::default()
    };
    let atoms = vec!["O".into(), "H".into(), "H".into()];
    let positions = [0.0, 0.0, 0.0, 0.0, 0.0, 0.96, 0.92, 0.0, -0.24];
    let directory = std::env::temp_dir().join(format!(
        "beavyr-real-pyscf-convergence-{}",
        std::process::id()
    ));

    for job in [JobType::Optimize, JobType::OptimizeThenFrequencies] {
        let script = pyscf_run::script_text(
            job,
            0,
            1,
            &config,
            ExcitedStateOptions::default(),
            false,
            &atoms,
            &positions,
        );
        for expected in [false, true] {
            let workdir = directory.join(format!(
                "{job:?}-{}",
                if expected { "converged" } else { "iteration-limited" }
            ));
            fs::create_dir_all(&workdir).unwrap();
            let input = if expected {
                script.clone()
            } else {
                let input = script.replace(
                    "kernel(mf, callback=record, **geometry_tolerances)",
                    "kernel(mf, callback=record, maxsteps=1, **geometry_tolerances)",
                );
                assert_ne!(input, script, "the test must limit the real optimizer");
                input
            };
            let result = run_pyscf(
                job,
                QcMethod::Hf,
                &workdir,
                &atoms,
                &positions,
                0,
                1,
                &config,
                ExcitedStateOptions::default(),
                false,
                Some(&input),
                &AtomicBool::new(false),
                &Mutex::new(None),
            );

            if job == JobType::OptimizeThenFrequencies && !expected {
                let error = result.err().expect("failed optimization must not return frequencies");
                assert!(error.contains("frequencies were not calculated"), "{error}");
                assert!(!pyscf_run::job_files(&workdir).hessian.exists());
                println!("Real PySCF {job:?} correctly stopped before the Hessian");
                continue;
            }

            let output = result
                .unwrap_or_else(|error| panic!("{error}; inspect {}", workdir.display()));
            assert_eq!(output.converged, Some(expected));
            assert!(output.energetics.final_energy_hartree.unwrap().is_finite());
            assert!(!output.trajectory_text.as_deref().unwrap().is_empty());
            let files = pyscf_run::job_files(&workdir);
            let final_geometry = fs::read_to_string(&files.geometry).unwrap();
            assert!(final_geometry.contains(if expected {
                "optimised geometry"
            } else {
                "unconverged geometry"
            }));
            if job == JobType::OptimizeThenFrequencies {
                assert!(output.hessian_path.as_ref().is_some_and(|path| path.exists()));
            }
            println!(
                "Real PySCF {job:?} convergence: {expected}; energy {:.12} Hartree",
                output.energetics.final_energy_hartree.unwrap()
            );
        }
    }
    fs::remove_dir_all(directory).unwrap();
}

#[test]
fn pyscf_optimization_preserves_false_true_and_missing_geometry_status() {
    const CHILD: &str = "BEAVYR_PYSCF_COMPLETION_TEST";
    let directory =
        std::env::temp_dir().join(format!("beavyr-pyscf-completion-{}", std::process::id()));
    if std::env::var_os(CHILD).is_none() {
        fs::create_dir_all(&directory).unwrap();
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "qchem_panel::run::pyscf_completion_tests::pyscf_optimization_preserves_false_true_and_missing_geometry_status", "--nocapture", "--test-threads=1"])
            .env(CHILD, "1")
            .env("XDG_CONFIG_HOME", directory.join("config"))
            .output().unwrap();
        fs::remove_dir_all(&directory).unwrap();
        assert!(
            output.status.success(),
            "{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        return;
    }

    fs::create_dir_all(&directory).unwrap();
    let binary = directory.join("selected python");
    let config = crate::qchem_interfaces::config::config_path_for(QcProgram::Xtb)
        .unwrap()
        .with_file_name("python_pyscf.ron");
    fs::create_dir_all(config.parent().unwrap()).unwrap();
    fs::write(
        config,
        format!(
            "(interpreter: {:?}, activation: \"\", shell: \"/bin/bash\")",
            binary.to_str().unwrap()
        ),
    )
    .unwrap();
    let run = |job, workdir: &Path| {
        fs::create_dir_all(workdir).unwrap();
        run_pyscf(
            job,
            QcMethod::Dft,
            workdir,
            &["H".into(), "H".into()],
            &[0.0, 0.0, 0.0, 0.0, 0.0, 0.74],
            0,
            1,
            &MethodConfig::default(),
            ExcitedStateOptions::default(),
            false,
            None,
            &AtomicBool::new(false),
            &Mutex::new(None),
        )
    };
    for (marker, expected) in [
        ("0", Some(false)),
        ("1", Some(true)),
        ("", None),
        ("invalid", None),
    ] {
        let status = if marker.is_empty() {
            String::new()
        } else {
            format!("printf 'BEAVYR_GEOMETRY_CONVERGED {marker}\\n'\n")
        };
        fs::write(&binary, format!("#!/bin/sh\nprintf '2\\ncycle 1 E = -1.1 Eh\\nH 0 0 0\\nH 0 0 0.74\\n' > trajectory.xyz\nprintf '$hessian\\n 1 0 0 0 0 0\\n 0 1 0 0 0 0\\n 0 0 1 0 0 0\\n 0 0 0 1 0 0\\n 0 0 0 0 1 0\\n 0 0 0 0 0 1\\n$end\\n' > hessian.txt\n{status}printf 'SCF converged\\nenergy -1.1\\n'\n")).unwrap();
        fs::set_permissions(&binary, fs::Permissions::from_mode(0o700)).unwrap();
        let workdir = directory.join(format!("run-{marker}"));
        for job in [JobType::Optimize, JobType::OptimizeThenFrequencies] {
            let output = run(job, &workdir);
            if job == JobType::OptimizeThenFrequencies && expected == Some(false) {
                let error = output.err().expect("a sentinel Hessian must not legitimize a failed optimization");
                assert!(error.contains("did not converge"), "{error}");
                assert!(error.contains("Hessian and frequencies"), "{error}");
                continue;
            }
            if let Some(converged) = expected {
                let output = output.unwrap_or_else(|e| panic!("{e}"));
                assert_eq!(output.converged, Some(converged));
                assert_eq!(output.energetics.final_energy_hartree, Some(-1.1));
                assert!(output.trajectory_text.is_some());
                if job == JobType::OptimizeThenFrequencies {
                    assert!(output.hessian_path.is_some());
                }
            } else {
                assert!(output
                    .err()
                    .unwrap()
                    .contains("without a valid geometry-optimization convergence status"));
            }
        }
        let output = run(JobType::SinglePoint, &workdir).unwrap();
        assert_eq!(
            output.converged, None,
            "SCF-only jobs have no geometry convergence status"
        );
        assert!(output.hessian_path.is_none(), "a stale Hessian must not leak into a single point");
    }
    fs::remove_dir_all(directory).unwrap();
}

#[test]
fn pyscf_missing_or_nonfinite_outputs_are_errors() {
    const CHILD: &str = "BEAVYR_PYSCF_ARTIFACT_TEST";
    let directory = std::env::temp_dir().join(format!(
        "beavyr-pyscf-artifacts-{}",
        std::process::id()
    ));
    if std::env::var_os(CHILD).is_none() {
        fs::create_dir_all(&directory).unwrap();
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "qchem_panel::run::pyscf_completion_tests::pyscf_missing_or_nonfinite_outputs_are_errors",
                "--nocapture",
                "--test-threads=1",
            ])
            .env(CHILD, "1")
            .env("XDG_CONFIG_HOME", directory.join("config"))
            .output()
            .unwrap();
        fs::remove_dir_all(&directory).unwrap();
        assert!(
            output.status.success(),
            "{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        return;
    }

    fs::create_dir_all(&directory).unwrap();
    let binary = directory.join("selected python");
    let config = crate::qchem_interfaces::config::config_path_for(QcProgram::Xtb)
        .unwrap()
        .with_file_name("python_pyscf.ron");
    fs::create_dir_all(config.parent().unwrap()).unwrap();
    fs::write(
        config,
        format!(
            "(interpreter: {:?}, activation: \"\", shell: \"/bin/bash\")",
            binary.to_str().unwrap()
        ),
    )
    .unwrap();
    fs::write(
        &binary,
        "#!/bin/sh\nmode=$(cat mode)\ncase \"$mode\" in\n  none) ;;\n  nan) printf 'energy NaN\\n' ;;\n  optimize) printf 'BEAVYR_GEOMETRY_CONVERGED 1\\nenergy -1.1\\n' ;;\n  gradient) printf 'energy -1.1\\n'; printf '$grad\\n 0 0 0 H\\n 0 0 0.74 H\\n 0.01 0.02 0.03\\n -0.01 -0.02 -0.03\\n$end\\n' > pyscf.grad ;;\n  hessian) printf 'energy -1.1\\n'; printf '$hessian\\n 1 0 0 0 0 0\\n 0 1 0 0 0 0\\n 0 0 1 0 0 0\\n 0 0 0 1 0 0\\n 0 0 0 0 1 0\\n 0 0 0 0 0 1\\n$end\\n' > hessian.txt ;;\n  *) printf 'energy -1.1\\n' ;;\nesac\n",
    )
    .unwrap();
    fs::set_permissions(&binary, fs::Permissions::from_mode(0o700)).unwrap();

    let run = |name: &str, job: JobType, wavefunction: bool, mode: &str| {
        let workdir = directory.join(name);
        fs::create_dir_all(&workdir).unwrap();
        fs::write(workdir.join("mode"), mode).unwrap();
        run_pyscf(
            job,
            QcMethod::Dft,
            &workdir,
            &["H".into(), "H".into()],
            &[0.0, 0.0, 0.0, 0.0, 0.0, 0.74],
            0,
            1,
            &MethodConfig::default(),
            ExcitedStateOptions::default(),
            wavefunction,
            None,
            &AtomicBool::new(false),
            &Mutex::new(None),
        )
    };

    for (name, job, wavefunction, mode, expected) in [
        ("missing-energy", JobType::SinglePoint, false, "none", "no finite energy"),
        ("nan-energy", JobType::SinglePoint, false, "nan", "no finite energy"),
        ("missing-gradient", JobType::Gradient, false, "energy", "no gradient"),
        ("missing-hessian", JobType::Hessian, false, "energy", "no Hessian"),
        ("missing-frequency-hessian", JobType::Frequencies, false, "energy", "no Hessian"),
        ("missing-spectrum", JobType::TdDft, false, "energy", "no excited-state spectrum"),
        ("missing-molden", JobType::SinglePoint, true, "energy", "no Molden wavefunction"),
        ("missing-trajectory", JobType::Optimize, false, "optimize", "no optimization trajectory"),
    ] {
        let error = run(name, job, wavefunction, mode)
            .err()
            .unwrap_or_else(|| panic!("{name} unexpectedly succeeded"));
        assert!(error.contains(expected), "{name}: {error}");
    }

    for (name, job, producing_mode, expected) in [
        ("reuse-gradient", JobType::Gradient, "gradient", "no gradient"),
        ("reuse-hessian", JobType::Hessian, "hessian", "no Hessian"),
    ] {
        run(name, job, false, producing_mode)
            .unwrap_or_else(|error| panic!("first {name} run failed: {error}"));
        let error = run(name, job, false, "energy")
            .err()
            .expect("an energy-only second run inherited a stale artifact");
        assert!(error.contains(expected), "{name}: {error}");
    }
    assert!(!directory.join("reuse-gradient").join(crate::qchem_interfaces::pyscf_run::GRADIENT_FILE).exists());
    assert!(!directory.join("reuse-hessian").join(crate::qchem_interfaces::pyscf_run::HESSIAN_FILE).exists());
    fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn pyscf_runner_preserves_method_and_handwritten_input() {
    const CHILD: &str = "BEAVYR_PYSCF_METHOD_RUNNER_TEST";
    let directory = std::env::temp_dir().join(format!(
        "beavyr-pyscf-method-runner-{}",
        std::process::id()
    ));
    if std::env::var_os(CHILD).is_none() {
        fs::create_dir_all(&directory).unwrap();
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "qchem_panel::run::pyscf_completion_tests::pyscf_runner_preserves_method_and_handwritten_input",
                "--nocapture",
                "--test-threads=1",
            ])
            .env(CHILD, "1")
            .env("XDG_CONFIG_HOME", directory.join("config"))
            .output()
            .unwrap();
        fs::remove_dir_all(&directory).unwrap();
        assert!(
            output.status.success(),
            "{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        return;
    }

    fs::create_dir_all(&directory).unwrap();
    let binary = directory.join("selected python");
    let config = crate::qchem_interfaces::config::config_path_for(QcProgram::Xtb)
        .unwrap()
        .with_file_name("python_pyscf.ron");
    fs::create_dir_all(config.parent().unwrap()).unwrap();
    fs::write(
        config,
        format!(
            "(interpreter: {:?}, activation: \"\", shell: \"/bin/bash\")",
            binary.to_str().unwrap()
        ),
    )
    .unwrap();
    fs::write(
        &binary,
        "#!/bin/sh\ncp \"$1\" captured.py\nprintf 'energy -1.1\\nnatoms 3\\n'\n",
    )
    .unwrap();
    fs::set_permissions(&binary, fs::Permissions::from_mode(0o700)).unwrap();

    let atoms = vec!["O".into(), "H".into(), "H".into()];
    let positions = [0.0, 0.0, 0.0, 0.0, 0.0, 0.96, 0.92, 0.0, -0.24];
    for method in [QcMethod::Hf, QcMethod::Dft, QcMethod::Mp2] {
        let workdir = directory.join(format!("{method:?}"));
        fs::create_dir_all(&workdir).unwrap();
        let config = MethodConfig {
            functional: "b3lyp".into(),
            basis: "sto-3g".into(),
            nproc: 1,
            ..Default::default()
        };
        let output = run_pyscf(
            JobType::SinglePoint,
            method,
            &workdir,
            &atoms,
            &positions,
            0,
            1,
            &config,
            ExcitedStateOptions::default(),
            false,
            None,
            &AtomicBool::new(false),
            &Mutex::new(None),
        )
        .unwrap();
        assert_eq!(output.energetics.final_energy_hartree, Some(-1.1));
        assert_eq!(config.functional, "b3lyp");
        let script = fs::read_to_string(workdir.join("captured.py")).unwrap();
        match method {
            QcMethod::Hf => {
                assert!(script.contains("scf.RHF"), "{script}");
                assert!(!script.contains("dft.RKS"), "{script}");
            }
            QcMethod::Dft => {
                assert!(script.contains("dft.RKS"), "{script}");
                assert!(script.contains("mf.xc = \"b3lyp\""), "{script}");
            }
            QcMethod::Mp2 => {
                assert!(script.contains("correlation = mp.MP2(mf)"), "{script}");
                assert!(script.contains("energy = float(correlation.e_tot)"), "{script}");
                assert!(!script.contains("dft.RKS"), "{script}");
            }
            _ => unreachable!(),
        }
    }

    let workdir = directory.join("handwritten");
    fs::create_dir_all(&workdir).unwrap();
    let sentinel = "# hand-written sentinel\n";
    run_pyscf(
        JobType::SinglePoint,
        QcMethod::Hf,
        &workdir,
        &atoms,
        &positions,
        0,
        1,
        &MethodConfig::default(),
        ExcitedStateOptions::default(),
        false,
        Some(sentinel),
        &AtomicBool::new(false),
        &Mutex::new(None),
    )
    .unwrap();
    assert_eq!(
        fs::read_to_string(workdir.join("captured.py")).unwrap(),
        sentinel
    );
    fs::remove_dir_all(directory).unwrap();
}

#[test]
#[ignore = "requires BEAVYR_TEST_PYSCF and an isolated XDG_CONFIG_HOME"]
fn real_pyscf_direct_method_selection() {
    let interpreter = std::env::var("BEAVYR_TEST_PYSCF")
        .expect("set BEAVYR_TEST_PYSCF to the science-environment interpreter");
    assert!(Path::new(&std::env::var("XDG_CONFIG_HOME").unwrap())
        .starts_with(std::env::temp_dir()));
    crate::qchem_interfaces::python_env::launch::save(
        "pyscf",
        crate::qchem_interfaces::python_env::launch::Settings {
            interpreter: interpreter.clone(),
            ..Default::default()
        },
    )
    .unwrap();

    let root = std::env::temp_dir().join(format!(
        "beavyr-real-pyscf-methods-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let atoms = vec!["O".into(), "H".into(), "H".into()];
    let positions = [0.0, 0.0, 0.0, 0.0, 0.0, 0.96, 0.92, 0.0, -0.24];
    let config = MethodConfig {
        functional: "b3lyp".into(),
        basis: "sto-3g".into(),
        memory_mb: 1000,
        nproc: 1,
        ..Default::default()
    };
    let mut energies = Vec::new();
    for method in [QcMethod::Hf, QcMethod::Dft, QcMethod::Mp2] {
        let workdir = root.join(format!("{method:?}"));
        let output = run_cancellable(
            QcProgram::PySCF,
            Some(method),
            JobType::SinglePoint,
            Path::new(&interpreter),
            &workdir,
            &atoms,
            &positions,
            0,
            1,
            &config,
            ExcitedStateOptions::default(),
            false,
            None,
            &AtomicBool::new(false),
            &Mutex::new(None),
        )
        .unwrap_or_else(|error| panic!("{method:?} failed: {error}; inspect {}", workdir.display()));
        let energy = output.energetics.final_energy_hartree.unwrap();
        assert!(energy.is_finite());
        energies.push((method, energy));
        assert_eq!(config.functional, "b3lyp");
        let script = fs::read_to_string(
            workdir.join(crate::qchem_interfaces::pyscf_run::SCRIPT_FILE),
        )
        .unwrap();
        match method {
            QcMethod::Hf => {
                assert!(script.contains("scf.RHF"), "{script}");
                assert!(!script.contains("dft.RKS"), "{script}");
            }
            QcMethod::Dft => {
                assert!(script.contains("dft.RKS"), "{script}");
                assert!(script.contains("mf.xc = \"b3lyp\""), "{script}");
            }
            QcMethod::Mp2 => {
                assert!(script.contains("correlation = mp.MP2(mf)"), "{script}");
                assert!(!script.contains("dft.RKS"), "{script}");
            }
            _ => unreachable!(),
        }
    }
    for (index, (_, energy)) in energies.iter().enumerate() {
        for (_, other) in energies.iter().skip(index + 1) {
            assert!((energy - other).abs() > 1.0e-6, "{energies:?}");
        }
    }

    let mp2_energy = energies
        .iter()
        .find(|(method, _)| *method == QcMethod::Mp2)
        .unwrap()
        .1;
    let gradient_dir = root.join("Mp2Gradient");
    let gradient = run_cancellable(
        QcProgram::PySCF,
        Some(QcMethod::Mp2),
        JobType::Gradient,
        Path::new(&interpreter),
        &gradient_dir,
        &atoms,
        &positions,
        0,
        1,
        &config,
        ExcitedStateOptions::default(),
        false,
        None,
        &AtomicBool::new(false),
        &Mutex::new(None),
    )
    .unwrap_or_else(|error| panic!("MP2 gradient failed: {error}"));
    assert!((gradient.energetics.final_energy_hartree.unwrap() - mp2_energy).abs() < 1.0e-8);
    let gradient_text = fs::read_to_string(
        gradient_dir.join(crate::qchem_interfaces::pyscf_run::GRADIENT_FILE),
    )
    .unwrap();
    let analytic = crate::qchem_interfaces::hessian_file::parse_turbomole_gradient(
        &gradient_text,
        atoms.len(),
    )
    .unwrap();
    assert!(analytic.iter().all(|value| value.is_finite()));

    // Check the actual MP2 gradient, not just the script that claims to write
    // it. The same correlated script is used by relaxed scans and local searches.
    let step = 0.001; // angstrom
    let energy_at = |label: &str, coordinates: &[f64; 9]| {
        run_cancellable(
            QcProgram::PySCF,
            Some(QcMethod::Mp2),
            JobType::SinglePoint,
            Path::new(&interpreter),
            &root.join(label),
            &atoms,
            coordinates,
            0,
            1,
            &config,
            ExcitedStateOptions::default(),
            false,
            None,
            &AtomicBool::new(false),
            &Mutex::new(None),
        )
        .unwrap_or_else(|error| panic!("{label} failed: {error}"))
        .energetics
        .final_energy_hartree
        .unwrap()
    };
    let mut plus = positions;
    let mut minus = positions;
    plus[5] += step;
    minus[5] -= step;
    let plus_energy = energy_at("Mp2FiniteDifferencePlus", &plus);
    let minus_energy = energy_at("Mp2FiniteDifferenceMinus", &minus);
    let finite_difference = (plus_energy - minus_energy) / (2.0 * step) * 0.529_177_210_903;
    assert!(
        (analytic[5] - finite_difference).abs() < 2.0e-5,
        "MP2 dE/dz analytic {:.10} Eh/bohr vs finite difference {:.10} Eh/bohr",
        analytic[5],
        finite_difference
    );

    let error = run_cancellable(
        QcProgram::PySCF,
        Some(QcMethod::Mp2),
        JobType::Hessian,
        Path::new(&interpreter),
        &root.join("UnsupportedMp2Hessian"),
        &atoms,
        &positions,
        0,
        1,
        &config,
        ExcitedStateOptions::default(),
        false,
        None,
        &AtomicBool::new(false),
        &Mutex::new(None),
    )
    .err()
    .unwrap();
    assert!(error.contains("single-point energies and gradients"), "{error}");
    println!("PySCF direct method energies: {energies:?}");
    fs::remove_dir_all(root).unwrap();
}
