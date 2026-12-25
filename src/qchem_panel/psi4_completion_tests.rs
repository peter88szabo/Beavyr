use super::*;
use std::os::unix::fs::PermissionsExt;

fn invoke(
    program: QcProgram,
    job: JobType,
    binary: &Path,
    workdir: &Path,
    hand_written: Option<&str>,
) -> Result<QcRunOutput, String> {
    run_psi4(
        program,
        QcMethod::Hf,
        job,
        binary,
        workdir,
        &["H".into(), "H".into()],
        &[0.0, 0.0, 0.0, 0.0, 0.0, 0.74],
        0,
        1,
        &MethodConfig::default(),
        ExcitedStateOptions::default(),
        false,
        hand_written,
        &AtomicBool::new(false),
        &Mutex::new(None),
    )
}

#[test]
fn psi4_routes_require_convergence_before_returning_a_combined_hessian() {
    const CHILD: &str = "BEAVYR_PSI4_COMPLETION_TEST";
    const ROOT: &str = "BEAVYR_PSI4_COMPLETION_ROOT";
    let test = "qchem_panel::run::psi4_completion_tests::psi4_routes_require_convergence_before_returning_a_combined_hessian";
    if std::env::var_os(CHILD).is_none() {
        let root = std::env::temp_dir().join(format!(
            "beavyr-psi4-completion-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", test, "--nocapture", "--test-threads=1"])
            .env(CHILD, "1")
            .env(ROOT, &root)
            .env("XDG_CONFIG_HOME", root.join("config"))
            .output()
            .unwrap();
        let status = output.status;
        let stdout = String::from_utf8_lossy(&output.stdout);
        let stderr = String::from_utf8_lossy(&output.stderr);
        let _ = fs::remove_dir_all(&root);
        assert!(status.success(), "{stdout}\n{stderr}");
        return;
    }

    let root = PathBuf::from(std::env::var_os(ROOT).unwrap());
    let binary = root.join("selected psi4");
    let config = crate::qchem_interfaces::config::config_path_for(QcProgram::Xtb)
        .unwrap()
        .with_file_name("python_psi4.ron");
    fs::create_dir_all(config.parent().unwrap()).unwrap();
    fs::write(
        config,
        format!(
            "(interpreter: {:?}, activation: \"\", shell: \"/bin/bash\")",
            binary.to_str().unwrap()
        ),
    )
    .unwrap();

    for program in [QcProgram::Psi4, QcProgram::Psi4Py] {
        for case in [
            "false",
            "native-false",
            "missing",
            "malformed",
            "true",
            "error-banner",
        ] {
            let status = match case {
                "false" => "printf 'BEAVYR_GEOMETRY_CONVERGED 0\\n'\n",
                "native-false" => {
                    "printf 'Could not converge geometry optimization in 1 iterations.\\n'\n"
                }
                "malformed" => "printf 'BEAVYR_GEOMETRY_CONVERGED perhaps\\n'\n",
                "true" => "printf 'BEAVYR_GEOMETRY_CONVERGED 1\\n'\n",
                "error-banner" => {
                    "printf 'Traceback (most recent call last):\\nPsi4 encountered an error\\n' >&2\n"
                }
                _ => "",
            };
            fs::write(
                &binary,
                format!(
                    r#"#!/bin/sh
cat > trajectory.xyz <<'EOF'
2
cycle 1 E = -1.1 Eh
H 0 0 0
H 0 0 0.74
EOF
cp trajectory.xyz final.xyz
cat > hessian.txt <<'EOF'
$hessian
 1 0 0 0 0 0
 0 1 0 0 0 0
 0 0 1 0 0 0
 0 0 0 1 0 0
 0 0 0 0 1 0
 0 0 0 0 0 1
$end
EOF
cat > psi4.out <<'EOF'
energy -1.1
EOF
{status}printf 'BEAVYR_PSI4_COMPLETED\n'
exit 0
"#
                ),
            )
            .unwrap();
            fs::set_permissions(&binary, fs::Permissions::from_mode(0o700)).unwrap();

            let workdir = root.join(format!("{program:?}-{case}"));
            fs::create_dir_all(&workdir).unwrap();
            // These stale files must not supply either status or a Hessian.
            fs::write(workdir.join("psi4.out"), "BEAVYR_GEOMETRY_CONVERGED 1\n").unwrap();
            fs::write(workdir.join("hessian.txt"), "stale\n").unwrap();
            let custom = (case != "true").then_some("# hand-written input stays verbatim\n");
            let job = if case == "error-banner" {
                JobType::Frequencies
            } else {
                JobType::OptimizeThenFrequencies
            };
            let output = invoke(program, job, &binary, &workdir, custom);
            if let Some(text) = custom {
                let files = crate::qchem_interfaces::psi4_run::job_files(&workdir);
                let path = if program == QcProgram::Psi4 {
                    files.input
                } else {
                    files.script
                };
                assert_eq!(fs::read_to_string(path).unwrap(), text);
            }

            match case {
                "true" => {
                    let output = output.unwrap_or_else(|error| panic!("{program:?} {case}: {error}"));
                    assert_eq!(output.converged, Some(true));
                    assert!(output.hessian_path.is_some());
                    assert!(output
                        .saveable
                        .iter()
                        .any(|(label, _)| label.contains("Hessian")));
                }
                "false" | "native-false" => {
                    let error = output
                        .err()
                        .expect("zero-exit nonconvergence must not return a Hessian");
                    assert!(error.contains("did not converge"), "{program:?} {case}: {error}");
                    let direct = invoke(
                        program,
                        JobType::Optimize,
                        &binary,
                        &workdir,
                        custom,
                    )
                    .unwrap_or_else(|error| panic!("partial optimization was lost: {error}"));
                    assert_eq!(direct.converged, Some(false));
                    assert!(direct.hessian_path.is_none());
                    assert!(!direct
                        .saveable
                        .iter()
                        .any(|(label, _)| label.contains("Hessian")));
                }
                "error-banner" => {
                    let error = output
                        .err()
                        .expect("a zero-exit Psi4 error banner must invalidate current output files");
                    assert!(error.contains("reported an error"), "{program:?} {case}: {error}");
                }
                _ => {
                    let error = output
                        .err()
                        .expect("missing or malformed status must fail closed");
                    assert!(
                        error.contains("without a valid geometry-optimization convergence status"),
                        "{program:?} {case}: {error}"
                    );
                }
            }
        }
    }
}
