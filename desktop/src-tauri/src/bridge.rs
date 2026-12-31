//! LS-DYNA itself performs private dump recovery. OpenExplicit receives an
//! ASCII keyword include containing the transferred geometry and histories.
use crate::solver::{command, input};
use serde::Serialize;
use std::{
    fs,
    io::{self, BufRead, BufReader},
    path::{Path, PathBuf},
    process::{Command, Stdio},
};

fn keyword_path(path: &Path) -> io::Result<&str> {
    path.to_str()
        .filter(|s| !s.contains(['\n', '\r', '$', '&']))
        .ok_or_else(|| io::Error::other("Unsupported character in keyword include path"))
}

const STAGE_HEADER: &str = "$ OpenExplicit Desktop dynain stage v1";

fn stage_text(model: &str, state: &str) -> String {
    format!("*KEYWORD\n{STAGE_HEADER}\n*INCLUDE\n{model}\n*INCLUDE\n{state}\n*END\n")
}

// Start stage 3+ from the original topology and the newest state. Nesting
// generated wrappers would load multiple *NODE and history overrides. Only
// unwrap an exact generated wrapper, preserving any user-authored additions.
fn stage_model(deck: &Path) -> io::Result<PathBuf> {
    if fs::metadata(deck)?.len() <= 65536 {
        let bytes = fs::read(deck)?;
        if let Ok(text) = std::str::from_utf8(&bytes) {
            let mut lines = text.lines();
            if lines.nth(1) == Some(STAGE_HEADER) {
                if let (Some(model), Some(state)) = (lines.nth(1), lines.nth(1)) {
                    if Path::new(model).is_absolute() && text == stage_text(model, state) {
                        return input(model);
                    }
                }
            }
        }
    }
    Ok(deck.into())
}

pub fn chain(directory: &Path, deck: &Path, dynain: &Path) -> io::Result<PathBuf> {
    let path = directory.join("next-stage.k");
    let model = stage_model(deck)?;
    fs::write(
        &path,
        stage_text(keyword_path(&model)?, keyword_path(dynain)?),
    )?;
    Ok(path)
}

#[derive(Serialize)]
pub struct Bridge {
    directory: PathBuf,
    script: PathBuf,
    stage: PathBuf,
    dynain: PathBuf,
}

// NCYCLE is an execution-line option. ENDCYC is column two on
// *CONTROL_TERMINATION. An MPP d3full requires a full model restart.
fn extraction_deck(full: bool, model: &Path, psid: u32) -> io::Result<String> {
    let mut text =
        String::from("*KEYWORD\n$ OpenExplicit ASCII extraction. Launch with NCYCLE=1\n");
    if full {
        let parent = model
            .parent()
            .ok_or_else(|| io::Error::other("Missing model directory"))?;
        text.push_str(&format!(
            "*INCLUDE_PATH\n{}\n*INCLUDE\n{}\n*STRESS_INITIALIZATION\n",
            keyword_path(parent)?,
            keyword_path(model)?
        ));
    } else {
        text.push_str("*CONTROL_TERMINATION\n$   ENDTIM    ENDCYC\n1.0E20,1\n");
    }
    if psid > 99_999_999 {
        return Err(io::Error::other("Invalid springback part-set ID"));
    }
    text.push_str(&format!(
        "*INTERFACE_SPRINGBACK_LSDYNA\n$ PSID, NSHV\n{psid},100\n*END\n"
    ));
    Ok(text)
}

fn sh_quote(value: &str) -> String {
    format!("'{}'", value.replace('\'', "'\\''"))
}

fn script(directory: &Path, exe: &str, args: &[String]) -> io::Result<PathBuf> {
    let argv = std::iter::once(exe).chain(args.iter().map(String::as_str));
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let path = directory.join("extract.sh");
        let command = argv.map(sh_quote).collect::<Vec<_>>().join(" ");
        fs::write(
            &path,
            format!("#!/bin/sh\nset -eu\ncd \"$(dirname \"$0\")\"\n{command}\ntest -s dynain\n"),
        )?;
        fs::set_permissions(&path, fs::Permissions::from_mode(0o700))?;
        Ok(path)
    }
    #[cfg(windows)]
    {
        let path = directory.join("extract.cmd");
        let mut command = String::new();
        for arg in argv {
            if arg.contains(['\r', '\n', '"']) {
                return Err(io::Error::other("Invalid Windows script path"));
            }
            command.push_str(&format!("\"{}\" ", arg.replace('%', "%%")));
        }
        fs::write(&path, format!("@echo off\r\nsetlocal DisableDelayedExpansion\r\nchcp 65001 >nul\r\ncd /d \"%~dp0\" || exit /b 1\r\n{command} || exit /b 1\r\nif not exist dynain exit /b 1\r\n"))?;
        Ok(path)
    }
}

pub fn generate(
    directory: PathBuf,
    dump: &Path,
    deck: &Path,
    executable: &str,
    run: bool,
    psid: u32,
) -> io::Result<Bridge> {
    let dump = input(dump)?;
    let deck = input(deck)?;
    let name = dump
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_ascii_lowercase();
    let full = name.starts_with("d3full");
    if !full && !name.starts_with("d3dump") {
        return Err(io::Error::other("Select a d3dump* or d3full* restart file"));
    }
    let exe = if executable.trim().is_empty() {
        "ls-dyna"
    } else {
        executable
    };
    let flag = if full { "n" } else { "r" };
    let args = [
        "i=extract.k".to_owned(),
        format!("{flag}={}", dump.display()),
        "NCYCLE=1".to_owned(),
        "ENDTIME=1.0E20".to_owned(),
    ];
    fs::write(
        directory.join("extract.k"),
        extraction_deck(full, &deck, psid)?,
    )?;
    let script = script(&directory, exe, &args)?;
    let dynain = directory.join("dynain");
    let stage = chain(&directory, &deck, &dynain)?;
    if run {
        let log = fs::File::create(directory.join("extraction.log"))?;
        let status = command(exe)
            .args(args)
            .current_dir(&directory)
            .stdout(log.try_clone()?)
            .stderr(log)
            .status()
            .map_err(|e| io::Error::other(format!("{exe}: {e}. Script: {}", script.display())))?;
        if !status.success() || !dynain.is_file() || fs::metadata(&dynain)?.len() == 0 {
            return Err(io::Error::other(format!(
                "LS-DYNA {status}, expected ASCII dynain. Review extraction.log and script in {}",
                directory.display()
            )));
        }
    }
    Ok(Bridge {
        directory,
        script,
        stage,
        dynain,
    })
}

// Use the user's OpenSSH agent/configuration and known_hosts. No passwords,
// extra SSH arguments or arbitrary remote shell command come from the webview.
pub struct Remote {
    host: String,
    folder: String,
}

fn checked(cmd: &mut Command) -> io::Result<()> {
    let output = cmd.output()?;
    if !output.status.success() {
        return Err(io::Error::other(format!(
            "{:?} {}: {}",
            cmd.get_program(),
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        )));
    }
    Ok(())
}

impl Remote {
    pub fn new(host: &str, directory: &Path) -> io::Result<Self> {
        if host.is_empty()
            || host.starts_with('-')
            || !host
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b".-_@".contains(&b))
        {
            return Err(io::Error::other("Use an SSH alias or user@host"));
        }
        // Only a host-generated basename travels across the SSH boundary.
        let name = directory.file_name().unwrap_or_default().to_string_lossy();
        if !name.starts_with("oe-") || !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-')
        {
            return Err(io::Error::other("Invalid remote run directory"));
        }
        Ok(Self {
            host: host.into(),
            folder: name.into_owned(),
        })
    }

    fn ssh(&self) -> Command {
        let mut cmd = command("ssh");
        cmd.args([
            "-T",
            "-o",
            "BatchMode=yes",
            "-o",
            "ConnectTimeout=15",
            &self.host,
        ]);
        cmd
    }

    pub fn launch(&self, deck: &Path, args: &[String]) -> io::Result<Command> {
        let file = fs::File::open(deck)?;
        let mut reader = BufReader::new(file);
        let mut line = Vec::new();
        while reader.read_until(b'\n', &mut line)? != 0 {
            if line
                .strip_prefix(b"\xef\xbb\xbf")
                .unwrap_or(&line)
                .trim_ascii_start()
                .get(..8)
                .is_some_and(|s| s.eq_ignore_ascii_case(b"*INCLUDE"))
            {
                return Err(io::Error::other(
                    "SSH uploads one self-contained deck. Resolve *INCLUDE locally before sending.",
                ));
            }
            line.clear();
        }
        let mut cmd = self.ssh();
        let args = args
            .iter()
            .map(|v| sh_quote(v))
            .collect::<Vec<_>>()
            .join(" ");
        let dir = &self.folder;
        cmd.arg(format!("set -e; umask 077; mkdir {dir}; cd {dir}; cat > model.k; mkdir results; cd results; exec openexplicit {args}"))
            .stdin(Stdio::from(fs::File::open(deck)?));
        Ok(cmd)
    }

    pub fn sense(&self, token: &str) -> io::Result<()> {
        checked(self.ssh().arg(format!("cd {}/results && test ! -e control && printf '%s\\n' {} > control.new && mv control.new control",self.folder,sh_quote(token))))
    }

    pub fn fetch(&self, directory: &Path) -> io::Result<()> {
        // The remote results tree contains only requested formats, solver
        // defaults and sense-switch files. The source deck is outside it.
        let source = format!("{}:{}/results", self.host, self.folder);
        checked(command("scp").current_dir(directory).args([
            "-B",
            "-r",
            "-o",
            "ConnectTimeout=15",
            &source,
            ".",
        ]))
        .map_err(|e| io::Error::other(format!("{e}. Outputs retained at {source}")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver::run_directory;

    #[test]
    fn one_cycle_script_and_stage_for_both_dump_kinds() -> io::Result<()> {
        let root = run_directory(&std::env::temp_dir())?;
        let base = root.join("base model.k");
        fs::write(&base, "*KEYWORD\n*END\n")?;
        for (name, flag, full) in [("d3dump01", "r=", false), ("d3full02", "n=", true)] {
            let dump = root.join(name);
            fs::write(&dump, b"unused")?;
            let bridge = generate(run_directory(&root)?, &dump, &base, "LS DYNA", false, 338)?;
            let deck = fs::read_to_string(bridge.directory.join("extract.k"))?;
            assert!(deck.contains("*INTERFACE_SPRINGBACK_LSDYNA"));
            assert!(deck.contains("NCYCLE=1"));
            assert!(deck.contains("338,100"));
            assert_eq!(deck.contains("*STRESS_INITIALIZATION"), full);
            assert_eq!(deck.contains("*CONTROL_TERMINATION"), !full);
            assert_eq!(deck.contains("1.0E20,1"), !full);
            assert_eq!(deck.contains("base model.k"), full);
            let script = fs::read_to_string(bridge.script)?;
            assert!(script.contains("NCYCLE=1"));
            assert!(script.contains(&format!("{flag}{}", dump.display())));
            let stage = fs::read_to_string(bridge.stage)?;
            assert_eq!(stage.matches("*INCLUDE").count(), 2);
            assert!(stage.contains("base model.k") && stage.contains("dynain"));
            assert!(!bridge.dynain.exists());
        }
        fs::remove_dir_all(root)
    }

    #[test]
    fn ssh_rejects_missing_deck_dependencies_and_host_options() -> io::Result<()> {
        let root = run_directory(&std::env::temp_dir())?;
        for host in ["", "-t", "gpu host", "a;b"] {
            assert!(Remote::new(host, &root).is_err());
        }
        let remote = Remote::new("user@gpu-lab", &root)?;
        let deck = root.join("test.k");
        fs::write(&deck, "*KEYWORD\n  *include\npart.k\n*END\n")?;
        assert!(remote.launch(&deck, &[]).is_err());
        fs::write(&deck, "*KEYWORD\n*END\n")?;
        let cmd = remote.launch(&deck, &["--ipc-jsonl".into(), "-".into()])?;
        assert_eq!(cmd.get_program(), "ssh");
        assert!(cmd
            .get_args()
            .last()
            .unwrap()
            .to_string_lossy()
            .contains("exec openexplicit '--ipc-jsonl' '-'"));
        assert_eq!(sh_quote("it's one"), "'it'\\''s one'");
        fs::remove_dir_all(root)
    }

    #[test]
    #[cfg(unix)]
    fn posix_extraction_script_passes_exact_paths_and_checks_output() -> io::Result<()> {
        use std::os::unix::fs::PermissionsExt;
        let root = run_directory(&std::env::temp_dir())?;
        let exe = root.join("mock solver's executable");
        let deck = root.join("model.k");
        let dump = root.join("d3dump01");
        fs::write(&deck, "*KEYWORD\n*END\n")?;
        fs::write(&dump, b"dump")?;
        // Surrogate executable checks the script's working directory and
        // argument boundaries. No LS-DYNA binary is needed for this test.
        fs::write(
            &exe,
            r#"#!/bin/sh
set -eu
test -f extract.k
test "$1" = "i=extract.k"
test "$2" = "r=$EXPECTED_DUMP"
test "$3" = "NCYCLE=1"
printf '*KEYWORD\n*END\n' > dynain
"#,
        )?;
        fs::set_permissions(&exe, fs::Permissions::from_mode(0o700))?;
        let result = generate(
            run_directory(&root)?,
            &dump,
            &deck,
            exe.to_str().unwrap(),
            false,
            0,
        )?;
        assert!(command("sh")
            .arg(&result.script)
            .env("EXPECTED_DUMP", &dump)
            .status()?
            .success());
        assert!(result.dynain.is_file());
        fs::remove_dir_all(root)
    }

    #[test]
    #[cfg(unix)]
    fn remote_command_uploads_verbatim_and_keeps_outputs_separate() -> io::Result<()> {
        use std::os::unix::fs::PermissionsExt;
        let root = run_directory(&std::env::temp_dir())?;
        let deck = root.join("model with spaces.k");
        let solver = root.join("openexplicit");
        fs::write(&deck, "*KEYWORD\n$ user's deck\n*END\n")?;
        fs::write(
            &solver,
            r#"#!/bin/sh
set -eu
test "$1" = --deck
test "$3" = --ipc-jsonl
test "$4" = -
cp "$2" result.test
"#,
        )?;
        fs::set_permissions(&solver, fs::Permissions::from_mode(0o700))?;
        let remote = Remote::new("user@lab", &root)?;
        let ssh = remote.launch(
            &deck,
            &[
                "--deck".into(),
                "../model.k".into(),
                "--ipc-jsonl".into(),
                "-".into(),
            ],
        )?;
        // Execute just the POSIX command from ssh's argv, locally.
        let status = command("sh")
            .current_dir(&root)
            .arg("-c")
            .arg(ssh.get_args().last().unwrap())
            .stdin(fs::File::open(&deck)?)
            .env("PATH", format!("{}:/usr/bin:/bin", root.display()))
            .status()?;
        assert!(status.success());
        let outputs = root.join(&remote.folder).join("results");
        assert!(!outputs.join("model.k").exists());
        assert_eq!(fs::read(outputs.join("result.test"))?, fs::read(deck)?);
        fs::remove_dir_all(root)
    }
}
