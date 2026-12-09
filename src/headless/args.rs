//! A small option parser for the headless tasks.
//!
//! No argument-parsing crate, for the same reason as [`crate::cli`]: the dependency list is short
//! on purpose, and what is needed here is `--name value`, `--name=value`, bare flags and repeated
//! options. Every task names the options it accepts, so a mistyped one is reported rather than
//! silently ignored -- a conformer search that ran with the wrong level for twenty minutes because
//! `--levle` was dropped is worse than an error.

/// Parsed options, in the order given.
#[derive(Debug, Default)]
pub struct Args {
    items: Vec<(String, Option<String>)>,
}

impl Args {
    /// Splits `argv` into options. `valued` are the options that take a value, `flags` those that
    /// do not. Names are given without the leading `--`. `-h` and `--help` are always accepted.
    pub fn parse(argv: &[String], valued: &[&str], flags: &[&str]) -> Result<Self, String> {
        let mut items = Vec::new();
        let mut iter = argv.iter();
        while let Some(arg) = iter.next() {
            if arg == "-h" || arg == "--help" {
                items.push(("help".to_string(), None));
                continue;
            }
            let Some(body) = arg.strip_prefix("--") else {
                return Err(format!(
                    "unexpected argument {arg:?}: options start with -- (try --help)"
                ));
            };
            let (name, inline) = match body.split_once('=') {
                Some((name, value)) => (name, Some(value.to_string())),
                None => (body, None),
            };
            if valued.contains(&name) {
                let value = match inline {
                    Some(value) => value,
                    None => iter
                        .next()
                        .cloned()
                        .ok_or_else(|| format!("--{name} needs a value"))?,
                };
                items.push((name.to_string(), Some(value)));
            } else if flags.contains(&name) {
                if inline.is_some() {
                    return Err(format!("--{name} takes no value"));
                }
                items.push((name.to_string(), None));
            } else {
                return Err(format!("unknown option --{name} (try --help)"));
            }
        }
        Ok(Self { items })
    }

    /// The last value given for `name`, if any.
    pub fn value(&self, name: &str) -> Option<&str> {
        self.items
            .iter()
            .rev()
            .find(|(n, _)| n == name)
            .and_then(|(_, v)| v.as_deref())
    }

    /// Every value given for `name`, in order -- for options that may be repeated.
    pub fn values(&self, name: &str) -> Vec<&str> {
        self.items
            .iter()
            .filter(|(n, _)| n == name)
            .filter_map(|(_, v)| v.as_deref())
            .collect()
    }

    /// Whether the flag `name` was given.
    pub fn flag(&self, name: &str) -> bool {
        self.items.iter().any(|(n, _)| n == name)
    }

    /// A value parsed as `T`, or `default` when the option was not given.
    pub fn parsed<T: std::str::FromStr>(&self, name: &str, default: T) -> Result<T, String> {
        match self.value(name) {
            None => Ok(default),
            Some(text) => text
                .trim()
                .parse()
                .map_err(|_| format!("--{name}: {text:?} is not a valid value")),
        }
    }
}

/// Parses one-based atom numbers written `13,6` (or `13-6`) into zero-based indices.
///
/// One-based because that is how every program a chemist uses numbers atoms -- ORCA, the XYZ
/// line count, Beavyr's own labels -- and a zero-based index on a command line would be an
/// off-by-one waiting to happen.
pub fn atom_list(text: &str, expected: usize, natoms: usize) -> Result<Vec<usize>, String> {
    let parts: Vec<&str> = text
        .split([',', '-', ' '])
        .filter(|s| !s.is_empty())
        .collect();
    if parts.len() != expected {
        return Err(format!(
            "{text:?}: expected {expected} atom numbers separated by commas"
        ));
    }
    let mut out = Vec::with_capacity(expected);
    for part in parts {
        let number: usize = part
            .parse()
            .map_err(|_| format!("{text:?}: {part:?} is not an atom number"))?;
        if number == 0 || number > natoms {
            return Err(format!(
                "{text:?}: atom {number} does not exist (atoms are numbered 1 to {natoms})"
            ));
        }
        out.push(number - 1);
    }
    let mut sorted = out.clone();
    sorted.sort_unstable();
    sorted.dedup();
    if sorted.len() != out.len() {
        return Err(format!("{text:?}: an atom is named twice"));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn argv(list: &[&str]) -> Vec<String> {
        list.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn values_flags_and_repeats() {
        let args = Args::parse(
            &argv(&["--input", "a.xyz", "--fix-bond=1,2", "--fix-bond", "3,4", "--random"]),
            &["input", "fix-bond"],
            &["random"],
        )
        .unwrap();
        assert_eq!(args.value("input"), Some("a.xyz"));
        assert_eq!(args.values("fix-bond"), vec!["1,2", "3,4"]);
        assert!(args.flag("random"));
        assert!(!args.flag("help"));
    }

    #[test]
    fn unknown_and_missing_values_are_errors() {
        assert!(Args::parse(&argv(&["--levle", "x"]), &["level"], &[]).is_err());
        assert!(Args::parse(&argv(&["--level"]), &["level"], &[]).is_err());
        assert!(Args::parse(&argv(&["stray"]), &["level"], &[]).is_err());
        assert!(Args::parse(&argv(&["--random=1"]), &[], &["random"]).is_err());
    }

    #[test]
    fn atom_numbers_are_one_based_and_checked() {
        assert_eq!(atom_list("13,6", 2, 19).unwrap(), vec![12, 5]);
        assert_eq!(atom_list("1-2-3", 3, 3).unwrap(), vec![0, 1, 2]);
        assert!(atom_list("0,1", 2, 5).is_err());
        assert!(atom_list("1,6", 2, 5).is_err());
        assert!(atom_list("2,2", 2, 5).is_err());
        assert!(atom_list("1,2,3", 2, 5).is_err());
    }
}
