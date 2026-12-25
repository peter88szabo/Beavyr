//! Headless command-line tasks: `beavyr <task> [options]`.
//!
//! The viewer is the main way in, but a search that takes minutes or hours is better started from
//! a shell or a batch script, with no window and no display. Each task here calls the same code
//! the panels call -- [`crate::conformer::search`], [`crate::conformer::tstrail::run`] -- so a
//! result from the command line is the result the GUI gives for the same settings, and the level
//! names are the panel's own labels.
//!
//! A task is recognised by the first argument alone, before Bevy is built: `beavyr confsearch ...`
//! never opens a window. Anything else falls through to the viewer exactly as before, so
//! `beavyr molecule.xyz` is unchanged.
//!
//! New tasks are added by giving them a module with `run(&[String]) -> Result<(), String>` and a
//! `help()`, and a line in [`TASKS`].

mod args;
mod common;
mod confsearch;
mod ts_confsearch;

/// The tasks, in the order the help lists them: name, one-line description.
pub const TASKS: [(&str, &str); 2] = [
    (
        "confsearch",
        "heuristic conformer search from a starting structure (Conformer Search panel)",
    ),
    (
        "ts-confsearch",
        "transition-state conformers: TStrail from a reactant, or a constrained search from a TS",
    ),
];

/// Runs the task named by the first argument, if there is one, and returns the process exit code.
/// `None` means the arguments are not a task and the viewer should start as usual.
pub fn dispatch(argv: &[String]) -> Option<i32> {
    let task = argv.first()?.as_str();
    let rest = &argv[1..];
    let result = match task {
        "confsearch" => confsearch::run(rest),
        "ts-confsearch" => ts_confsearch::run(rest),
        _ => return None,
    };
    Some(match result {
        Ok(()) => 0,
        Err(problem) => {
            eprintln!("beavyr {task}: {problem}");
            1
        }
    })
}

/// The lines `beavyr --help` adds for the tasks.
pub fn help_lines() -> String {
    let mut out = String::from("Command-line tasks (no window; `beavyr TASK --help` for options):\n\n");
    for (name, what) in TASKS {
        out.push_str(&format!("    beavyr {name:<14} {what}\n"));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn argv(list: &[&str]) -> Vec<String> {
        list.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn files_and_flags_fall_through_to_the_viewer() {
        assert_eq!(dispatch(&argv(&[])), None);
        assert_eq!(dispatch(&argv(&["molecule.xyz"])), None);
        assert_eq!(dispatch(&argv(&["--help"])), None);
    }

    #[test]
    fn task_help_succeeds_and_bad_options_fail() {
        assert_eq!(dispatch(&argv(&["confsearch", "--help"])), Some(0));
        assert_eq!(dispatch(&argv(&["ts-confsearch", "--help"])), Some(0));
        assert_eq!(dispatch(&argv(&["confsearch", "--levle", "gfn2"])), Some(1));
        assert_eq!(dispatch(&argv(&["confsearch"])), Some(1)); // --input missing
        assert_eq!(
            dispatch(&argv(&["ts-confsearch", "--method", "neb", "--input", "x.xyz"])),
            Some(1)
        );
    }

    #[test]
    fn every_task_is_listed_in_help() {
        let help = help_lines();
        for (name, _) in TASKS {
            assert!(help.contains(name), "{name} missing from help");
        }
    }
}
