//! Command-line argument checks shared by `run_evap` and `run_cond`.

/// Splits `args` (without the program name) into the case directory and the
/// options. The directory may come anywhere; an unknown option, a missing
/// directory or a second directory is an error, so that a typo such as
/// `--nowrite` is not silently ignored. `flags` lists the accepted bare
/// flags, `prefixes` the accepted `--name=` prefixes.
pub fn split_args(args: &[String], flags: &[&str], prefixes: &[&str]) -> Result<String, String> {
    let mut dir = None;
    for a in args {
        if a.starts_with("--") {
            let known = flags.contains(&a.as_str()) || prefixes.iter().any(|p| a.starts_with(p));
            if !known {
                return Err(format!("unknown option '{a}'"));
            }
        } else if dir.replace(a.clone()).is_some() {
            return Err(format!("more than one case directory given ('{a}')"));
        }
    }
    dir.ok_or_else(|| "missing CASE_DIR".to_string())
}

#[cfg(test)]
mod tests {
    use super::split_args;

    fn v(a: &[&str]) -> Vec<String> {
        a.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn options_anywhere_and_typos_rejected() {
        let f = ["--no-write"];
        let p = ["--air-f="];
        assert_eq!(split_args(&v(&["--no-write", "case"]), &f, &p).unwrap(), "case");
        assert_eq!(split_args(&v(&["case", "--air-f=auto"]), &f, &p).unwrap(), "case");
        assert!(split_args(&v(&["case", "--nowrite"]), &f, &p).is_err());
        assert!(split_args(&v(&["a", "b"]), &f, &p).is_err());
        assert!(split_args(&v(&["--no-write"]), &f, &p).is_err());
    }
}
