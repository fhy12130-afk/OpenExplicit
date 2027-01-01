//! The CLI owns all model state. Only bounded text records cross into the webview.
use crate::bridge::{self, Remote};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::{
    env, fs,
    io::{self, BufRead, BufReader, Read, Write},
    path::{Path, PathBuf},
    process::{Command, ExitStatus, Stdio},
    sync::{
        atomic::{AtomicBool, AtomicUsize, Ordering},
        Arc, Mutex,
    },
    thread,
    time::{Duration, SystemTime, UNIX_EPOCH},
};
use tauri::Manager;

#[derive(Deserialize, Clone)]
#[serde(rename_all = "camelCase")]
pub struct RunRequest {
    id: String,
    deck: PathBuf,
    pub solver: String,
    backend: String,
    threads: u32,
    precision: String,
    assembly: String,
    subcycle: Option<u8>,
    outputs: Vec<String>,
    steps: Option<u32>,
    tend: Option<f64>,
    implicit_solver: Option<String>,
    post_modal: Option<u32>,
    checkpoint: Option<String>,
    dynain: Option<String>,
    gmsh_config: Option<String>,
    ssh_host: Option<String>,
}

#[derive(PartialEq, Debug)]
pub enum DeckFormat {
    LsDyna,
    Abaqus,
    Gmsh,
}

pub fn deck_format(path: &Path) -> Option<DeckFormat> {
    match path.extension()?.to_str()?.to_ascii_lowercase().as_str() {
        "k" | "key" | "dyn" => Some(DeckFormat::LsDyna),
        "inp" => Some(DeckFormat::Abaqus),
        "msh" => Some(DeckFormat::Gmsh),
        _ => None,
    }
}

#[derive(Serialize, Debug)]
pub struct RunResult {
    directory: PathBuf,
    stopped: bool,
    code: i32,
}

pub fn command(exe: impl AsRef<Path>) -> Command {
    // A relative path such as ../build/openexplicit must still resolve when
    // the subprocess changes to an isolated job directory. Bare names use PATH.
    let path = exe.as_ref();
    let mut cmd = if path.is_relative() && path.components().count() > 1 {
        Command::new(std::path::absolute(path).unwrap_or_else(|_| path.into()))
    } else {
        Command::new(path)
    };
    cmd.stdin(Stdio::null());
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        cmd.creation_flags(0x08000000); // CREATE_NO_WINDOW
    }
    cmd
}

pub fn locate(custom: &str, resources: Option<PathBuf>) -> PathBuf {
    if !custom.trim().is_empty() {
        return custom.into();
    }
    let cli = if cfg!(windows) {
        "openexplicit.exe"
    } else {
        "openexplicit"
    };
    let sibling = env::current_exe().ok().map(|p| p.with_file_name(cli));
    resources
        .map(|dir| dir.join(cli))
        .filter(|p| p.is_file())
        .or_else(|| sibling.filter(|p| p.is_file()))
        .unwrap_or_else(|| cli.into())
}

pub fn query(exe: &Path, args: &[&str]) -> io::Result<Value> {
    let output = command(exe)
        .args(args)
        .output()
        .map_err(|e| io::Error::other(format!("{}: {e}", exe.display())))?;
    let blocked = args.first() == Some(&"--check-deck") && output.status.code() == Some(2);
    if !output.status.success() && !blocked {
        return Err(io::Error::other(format!(
            "{}: {}",
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        )));
    }
    parse_report(exe, &output.stdout)
}

fn parse_report(exe: &Path, stdout: &[u8]) -> io::Result<Value> {
    serde_json::from_slice(stdout)
        .map_err(|e| io::Error::other(format!("{}: invalid CLI JSON ({e})", exe.display())))
}

#[derive(Serialize)]
pub struct MeshInspection {
    report: Value,
    initial_vtu: PathBuf,
}

// Keep a distinct frame per inspection. Switching jobs must never point the
// earlier report at a subsequently regenerated VTU with different EIDs.
#[derive(Default)]
pub struct TemporaryPreviews(Mutex<Vec<PathBuf>>);

fn discard_preview(path: &Path) {
    let _ = fs::remove_file(path);
    if let Some(parent) = path.parent() {
        let _ = fs::remove_dir(parent);
    }
}

impl Drop for TemporaryPreviews {
    fn drop(&mut self) {
        for path in self.0.get_mut().unwrap() {
            discard_preview(path);
        }
    }
}

fn mesh_report(value: Value) -> io::Result<Value> {
    let numeric = |row: &Value, fields: &[&str]| fields.iter().all(|&key| row[key].is_number());
    let valid = numeric(
        &value,
        &[
            "total_elements",
            "inverted_count",
            "poor_jacobian_count",
            "high_aspect_count",
            "min_dt_s",
            "median_dt_s",
            "cfl_ratio_median_to_min",
        ],
    ) && value["wave_speed_source"].is_string()
        && value["top_cfl_bottlenecks"].as_array().is_some_and(|rows| {
            rows.len() <= 10
                && rows.iter().all(|row| {
                    row["kind"].is_string()
                        && row["eid"].as_u64().is_some_and(|id| id <= u32::MAX as u64)
                        && numeric(
                            row,
                            &[
                                "rank",
                                "part_id",
                                "dt_cfl_s",
                                "min_jacobian",
                                "aspect_ratio",
                                "slowdown_vs_median",
                            ],
                        )
                })
        })
        && value["dt2ms_recommendations"]
            .as_array()
            .is_some_and(|rows| {
                rows.iter().all(|row| {
                    numeric(
                        row,
                        &[
                            "mass_budget_pct",
                            "recommended_dt2ms_s",
                            "predicted_speedup",
                            "actual_added_mass_pct",
                            "scaled_element_count",
                        ],
                    )
                })
            });
    if !valid {
        return Err(io::Error::other("Invalid --mesh-quality JSON from solver"));
    }
    Ok(value)
}

fn inspect(
    exe: &Path,
    deck: &str,
    root: &Path,
    config: Option<&str>,
) -> io::Result<MeshInspection> {
    let path = run_directory(root)?.join("initial.vtu");
    let output = path.to_string_lossy();
    let mut args = vec![
        "--mesh-quality",
        deck,
        "--json",
        "--export-initial-vtu",
        &output,
    ];
    if let Some(config) = option(config) {
        args.extend(["--gmsh-config", config]);
    }
    let result = query(exe, &args).and_then(mesh_report).and_then(|report| {
        if fs::metadata(&path)?.len() == 0 {
            return Err(io::Error::other("Solver returned an empty initial VTU"));
        }
        Ok(MeshInspection {
            report,
            initial_vtu: path.clone(),
        })
    });
    if result.is_err() {
        discard_preview(&path);
    }
    result
}

#[tauri::command]
pub async fn inspect_mesh_quality(
    app: tauri::AppHandle,
    solver: String,
    deck_path: String,
    output_dir: Option<PathBuf>,
    gmsh_config: Option<String>,
) -> crate::Response<MeshInspection> {
    let _permit = crate::PREFLIGHT
        .acquire()
        .await
        .map_err(|e| e.to_string())?;
    crate::blocking(move || {
        let temp = env::temp_dir();
        let result = inspect(
            &crate::locate(&app, &solver),
            &deck_path,
            output_dir.as_deref().unwrap_or(&temp),
            gmsh_config.as_deref(),
        )?;
        if output_dir.is_none() {
            app.state::<TemporaryPreviews>()
                .0
                .lock()
                .unwrap()
                .push(result.initial_vtu.clone());
        }
        Ok(result)
    })
    .await
}

pub fn input(path: impl AsRef<Path>) -> io::Result<PathBuf> {
    // canonicalize() on Windows adds a verbatim prefix that some solvers reject.
    let path = std::path::absolute(path)?;
    if !path.is_file() {
        return Err(io::Error::other(format!(
            "File not found: {}",
            path.display()
        )));
    }
    Ok(path)
}

pub fn run_directory(root: &Path) -> io::Result<PathBuf> {
    let time = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_err(io::Error::other)?;
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let unique = NEXT.fetch_add(1, Ordering::Relaxed);
    let dir = root.join(format!(
        "oe-{}-{}-{unique}",
        time.as_nanos(),
        std::process::id()
    ));
    fs::create_dir_all(root)?;
    fs::create_dir(&dir)?; // never reuse an output directory
    Ok(dir)
}

fn option(s: Option<&str>) -> Option<&str> {
    s.filter(|s| !s.trim().is_empty())
}

impl RunRequest {
    fn args(&self, deck: &Path, remote: bool) -> io::Result<Vec<String>> {
        let solver = self.implicit_solver.as_deref().unwrap_or("auto");
        if (!remote && !matches!(self.backend.as_str(), "cpu" | "gpu" | "cuda" | "metal"))
            || (remote && self.backend != "ssh")
            || !matches!(self.precision.as_str(), "fp32" | "fp64")
            || !matches!(self.assembly.as_str(), "gather" | "atomic")
            || !matches!(solver, "auto" | "ldl" | "pcg")
        {
            return Err(io::Error::other("Invalid solver settings"));
        }
        if self.backend == "metal" && (self.precision != "fp32" || self.post_modal.is_some()) {
            return Err(io::Error::other(
                "Apple Metal requires FP32 explicit analysis without post-modal modes",
            ));
        }
        let mut args = Vec::new();
        let mut pair = |key: &str, value: &str| {
            args.push(key.to_owned());
            args.push(value.to_owned());
        };
        pair("--deck", &deck.to_string_lossy());
        if deck_format(deck) == Some(DeckFormat::Gmsh) {
            let config = option(self.gmsh_config.as_deref())
                .ok_or_else(|| io::Error::other("Gmsh solve requires a JSON configuration"))?;
            pair("--gmsh-config", &input(config)?.to_string_lossy());
        }
        let backend = match self.backend.as_str() {
            "ssh" => "gpu",
            "gpu" if self.subcycle.unwrap_or(0) > 0 => "cuda",
            backend => backend,
        };
        pair("--backend", backend);
        pair("--threads", &self.threads.to_string());
        pair("--prec", &self.precision);
        pair("--assembly", &self.assembly);
        if let Some(n) = self.subcycle.filter(|&n| n != 0) {
            if !matches!(n, 2 | 4 | 8 | 16)
                || !matches!(backend, "cpu" | "cuda")
                || self.assembly != "gather"
                || self.post_modal.is_some()
            {
                return Err(io::Error::other(
                    "Subcycling requires CPU or CUDA Gather, no post-modal analysis and 2, 4, 8 or 16",
                ));
            }
            pair("--subcycle", &n.to_string());
        }
        pair("--implicit-solver", solver);
        pair("--ipc-jsonl", "-");
        pair("--control-file", "control");
        pair("--json", "summary.json");
        if let Some(n) = self.steps.filter(|&n| n > 0) {
            pair("--steps", &n.to_string());
        } else if let Some(t) = self.tend {
            if t <= 0.0 || !t.is_finite() {
                return Err(io::Error::other("End time must be positive"));
            }
            pair("--steps", "0");
            pair("--tend", &t.to_string());
        }
        if let Some(n) = self.post_modal.filter(|&n| n > 0) {
            pair("--post-modal", &n.to_string());
        }
        if let Some(file) = option(self.checkpoint.as_deref()) {
            if remote {
                return Err(io::Error::other(
                    "SSH requires a self-contained deck without a local checkpoint",
                ));
            }
            pair("--load-ckpt", &input(file)?.to_string_lossy());
        }
        for format in &self.outputs {
            match format.as_str() {
                "d3plot" => pair("--d3plot", "d3plot"),
                "binout" => pair("--binout", "binout0000"),
                "ascii" => pair("--lsdyna-ascii-dir", "ascii"),
                "vtu" => {
                    pair("--vtu", "last.vtu");
                    pair("--pvd", "states.pvd");
                }
                "csv" => {
                    pair("--csv", "history.csv");
                    pair("--db-dir", "tables");
                }
                "dynain" => pair("--save-dynain", "dynain"),
                _ => return Err(io::Error::other("Unknown output format")),
            }
        }
        Ok(args)
    }
}

fn parse_ipc(line: &[u8]) -> Option<Value> {
    let v: Value = serde_json::from_slice(line).ok()?;
    if !matches!(
        v.get("event")?.as_str()?,
        "init" | "progress" | "sense_switch" | "done"
    ) || !v.get("sense_switch")?.is_string()
        || !v.get("stopped")?.is_boolean()
    {
        return None;
    }
    for key in [
        "step",
        "time_s",
        "tend_s",
        "dt_s",
        "pct",
        "ke_j",
        "ie_j",
        "te_j",
        "eroded_solids",
        "ns_per_elem_cycle",
    ] {
        v.get(key)?.as_f64()?;
    }
    Some(v)
}

fn atomic_switch(path: &Path, token: &str) -> io::Result<()> {
    // The engine renames the pending command before acting on it. Don't replace
    // a command that it has not yet claimed, even on platforms that allow it.
    if path.try_exists()? {
        return Err(io::Error::other("Previous sense switch is still pending"));
    }
    let temp = path.with_extension("new");
    let mut output = fs::File::create_new(&temp)?;
    let result = (|| {
        writeln!(output, "{token}")?;
        output.sync_all()?;
        drop(output);
        fs::rename(&temp, path)
    })();
    if result.is_err() {
        let _ = fs::remove_file(temp);
    }
    result
}

enum Target {
    Local(PathBuf),
    Ssh(Remote),
    Extraction,
}

struct Running {
    id: String,
    target: Target,
    cancelled: AtomicBool,
    posting: Mutex<()>,
}

/// The queue is scheduled by React; the host also enforces exclusivity for
/// duplicate clicks, a reloaded webview and the LS-DYNA extraction process.
#[derive(Default)]
pub struct Slot(Mutex<Option<Arc<Running>>>);

struct Lease<'a> {
    slot: &'a Slot,
    active: Arc<Running>,
}

impl Drop for Lease<'_> {
    fn drop(&mut self) {
        self.slot.0.lock().unwrap().take();
    }
}

impl Slot {
    pub fn busy(&self) -> bool {
        self.0.lock().unwrap().is_some()
    }

    fn claim(&self, id: &str, target: Target) -> io::Result<Lease<'_>> {
        let mut entry = self.0.lock().unwrap();
        if entry.is_some() {
            return Err(io::Error::other("A solver is already running"));
        }
        let running = Arc::new(Running {
            id: id.into(),
            target,
            cancelled: AtomicBool::new(false),
            posting: Mutex::new(()),
        });
        *entry = Some(running.clone());
        Ok(Lease {
            slot: self,
            active: running,
        })
    }

    pub fn extract<T>(&self, f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
        let _lease = self.claim("", Target::Extraction)?;
        f()
    }

    fn active(&self, id: &str) -> io::Result<Arc<Running>> {
        self.0
            .lock()
            .unwrap()
            .as_ref()
            .filter(|active| active.id == id)
            .cloned()
            .ok_or_else(|| io::Error::other("Job is no longer active"))
    }

    pub fn send(&self, id: &str, token: &str) -> io::Result<()> {
        if !matches!(token, "pause" | "resume" | "sw1" | "sw2" | "sw3" | "stop") {
            return Err(io::Error::other("Invalid sense switch"));
        }
        let running = self.active(id)?;
        let _posting = running.posting.lock().unwrap();
        match &running.target {
            Target::Local(path) => atomic_switch(path, token),
            Target::Ssh(ssh) => ssh.sense(token),
            Target::Extraction => Err(io::Error::other("No OpenExplicit job active")),
        }
    }

    pub fn cancel(&self, id: &str) -> io::Result<()> {
        let running = self.active(id)?;
        if !matches!(running.target, Target::Local(_)) {
            return Err(io::Error::other("Use graceful stop for remote jobs"));
        }
        running.cancelled.store(true, Ordering::Relaxed);
        Ok(())
    }
}

fn pump(
    pipe: impl Read,
    source: &str,
    id: &str,
    stopped: &AtomicBool,
    emit: &impl Fn(Value),
) -> io::Result<()> {
    let mut reader = BufReader::new(pipe);
    let mut line = Vec::new();
    loop {
        line.clear();
        // Logs can contain malformed UTF-8 and very long lines. Keep draining
        // both pipes even when the job fails or there is no IPC telemetry.
        if reader.by_ref().take(65536).read_until(b'\n', &mut line)? == 0 {
            return Ok(());
        }
        if source == "stderr" && line.last() == Some(&b'\n') {
            if let Some(ipc) = parse_ipc(&line) {
                if ipc["stopped"] == true {
                    stopped.store(true, Ordering::Relaxed);
                }
                emit(json!({"id":id, "ipc":ipc}));
                continue;
            }
        }
        let text = String::from_utf8_lossy(&line);
        emit(json!({"id":id, "source":source, "line":text.trim_end_matches(['\n','\r'])}));
    }
}

fn stream(
    mut cmd: Command,
    active: &Running,
    emit: &(impl Fn(Value) + Sync),
) -> io::Result<(ExitStatus, bool)> {
    let mut child = cmd
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| io::Error::other(format!("{:?}: {e}", cmd.get_program())))?;
    let out = child.stdout.take().unwrap();
    let err = child.stderr.take().unwrap();
    let stopped = AtomicBool::new(false);
    let status = thread::scope(|scope| -> io::Result<ExitStatus> {
        let stdout = scope.spawn(|| pump(out, "stdout", &active.id, &stopped, emit));
        let stderr = scope.spawn(|| pump(err, "stderr", &active.id, &stopped, emit));
        let status = loop {
            if let Some(status) = child.try_wait()? {
                break status;
            }
            if active.cancelled.load(Ordering::Relaxed) {
                let _ = child.kill();
                break child.wait()?;
            }
            thread::sleep(Duration::from_millis(40));
        };
        stdout
            .join()
            .map_err(|_| io::Error::other("stdout reader failed"))??;
        stderr
            .join()
            .map_err(|_| io::Error::other("stderr reader failed"))??;
        Ok(status)
    })?;
    Ok((
        status,
        stopped.into_inner() || active.cancelled.load(Ordering::Relaxed),
    ))
}

pub fn execute(
    slot: &Slot,
    root: &Path,
    exe: &Path,
    request: RunRequest,
    remote: bool,
    emit: impl Fn(Value) + Sync,
) -> io::Result<RunResult> {
    let deck = input(&request.deck)?;
    let dynain = option(request.dynain.as_deref());
    if (remote || dynain.is_some()) && deck_format(&deck) != Some(DeckFormat::LsDyna) {
        return Err(io::Error::other(
            "SSH and dynain chaining require an LS-DYNA deck",
        ));
    }
    let directory = run_directory(root)?;
    let (cmd, target) = if remote {
        if dynain.is_some() {
            return Err(io::Error::other("SSH requires a self-contained deck"));
        }
        let ssh = Remote::new(request.ssh_host.as_deref().unwrap_or(""), &directory)?;
        let args = request.args(Path::new("../model.k"), true)?;
        let cmd = ssh.launch(&deck, &args)?;
        (cmd, Target::Ssh(ssh))
    } else {
        let deck = match dynain {
            Some(file) => bridge::chain(&directory, &deck, &input(file)?)?,
            None => deck,
        };
        let mut cmd = command(exe);
        cmd.current_dir(&directory)
            .args(request.args(&deck, false)?);
        (cmd, Target::Local(directory.join("control")))
    };
    let lease = slot.claim(&request.id, target)?;
    emit(json!({"id":request.id,"directory":directory}));
    let (status, stopped) = stream(cmd, &lease.active, &emit)?;
    if let Target::Ssh(ssh) = &lease.active.target {
        if status.code() != Some(255) {
            emit(json!({"id":request.id,"source":"stdout","line":"Fetching outputs via SCP…"}));
            ssh.fetch(&directory)?;
        }
    }
    Ok(RunResult {
        directory,
        stopped,
        code: status.code().unwrap_or(-1),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn multi_format_decks_and_gmsh_config() -> io::Result<()> {
        for ext in ["k", "KEY", "Dyn"] {
            assert_eq!(
                deck_format(&Path::new("model").with_extension(ext)),
                Some(DeckFormat::LsDyna)
            );
        }
        assert_eq!(
            deck_format(Path::new("Example.InP")),
            Some(DeckFormat::Abaqus)
        );
        let deck = Path::new("beam.MSH");
        assert_eq!(deck_format(deck), Some(DeckFormat::Gmsh));
        assert_eq!(deck_format(Path::new("beam.oe.json")), None);
        let mut request: RunRequest = serde_json::from_value(json!({
            "id":"m18","deck":deck,"solver":"","backend":"cpu",
            "precision":"fp64","assembly":"gather","threads":0,"outputs":[]
        }))?;
        assert!(request.args(deck, false).is_err());
        let root = run_directory(&env::temp_dir())?;
        let config = root.join("beam config.json");
        fs::write(&config, "{}")?;
        request.gmsh_config = Some(config.to_string_lossy().into());
        let args = request.args(deck, false)?;
        assert!(args
            .windows(2)
            .any(|p| p[0] == "--gmsh-config" && Path::new(&p[1]) == config));
        fs::remove_dir_all(root)
    }

    #[test]
    fn subcycle_cli_is_optional_and_validated() -> io::Result<()> {
        let deck = Path::new("graded.k");
        let mut request: RunRequest = serde_json::from_value(json!({
            "id":"m19","deck":deck,"solver":"","backend":"cpu",
            "precision":"fp64","assembly":"gather","threads":0,"outputs":[]
        }))?;
        assert!(!request.args(deck, false)?.iter().any(|s| s == "--subcycle"));
        for backend in ["cpu", "gpu", "cuda"] {
            request.backend = backend.into();
            for n in [2, 4, 8, 16] {
                request.subcycle = Some(n);
                let args = request.args(deck, false)?;
                let expected = if backend == "cpu" { "cpu" } else { "cuda" };
                assert!(args
                    .windows(2)
                    .any(|p| p[0] == "--backend" && p[1] == expected));
                assert!(args
                    .windows(2)
                    .any(|p| p[0] == "--subcycle" && p[1] == n.to_string()));
            }
        }
        request.subcycle = Some(3);
        assert!(request.args(deck, false).is_err());
        request.subcycle = Some(8);
        request.assembly = "atomic".into();
        assert!(request.args(deck, false).is_err());
        request.assembly = "gather".into();
        request.precision = "fp32".into();
        request.backend = "metal".into();
        assert!(request.args(deck, false).is_err());
        Ok(())
    }

    #[test]
    fn inspect_mesh_quality_json_preserves_warnings_and_ranks() -> io::Result<()> {
        let value = parse_report(
            Path::new("openexplicit"),
            br#"{
            "total_elements":2,"inverted_count":1,"poor_jacobian_count":1,"high_aspect_count":0,
            "wave_speed_source":"reference_steel","min_dt_s":0.0001,"median_dt_s":0.0001,
            "cfl_ratio_median_to_min":1,"dt2ms_recommendations":[
                {"mass_budget_pct":1,"recommended_dt2ms_s":-0.0001,"predicted_speedup":1,
                 "actual_added_mass_pct":0,"scaled_element_count":0}],
            "top_cfl_bottlenecks":[{"rank":1,"eid":812,"part_id":7,"kind":"tet4","dt_cfl_s":1e-4,
                "min_jacobian":1,"aspect_ratio":1,"slowdown_vs_median":1}]
        }"#,
        )?;
        let mut report = mesh_report(value)?;
        assert_eq!(report["inverted_count"], 1);
        assert_eq!(report["top_cfl_bottlenecks"][0]["eid"], 812);
        assert_eq!(
            report["dt2ms_recommendations"][0]["recommended_dt2ms_s"],
            -0.0001
        );
        report["top_cfl_bottlenecks"][0]["eid"] = Value::Null;
        assert!(mesh_report(report).is_err());
        Ok(())
    }

    #[test]
    fn inspect_mesh_quality_sidecar_and_true_scale_vtu() -> io::Result<()> {
        let Some(cli) = env::var_os("OPENEXPLICIT_TEST_CLI") else {
            return Ok(());
        };
        let exe = input(cli)?;
        let root = run_directory(&env::temp_dir())?;
        let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let config = examples.join("m18_gmsh_beam_config.json");
        let config = config.to_str().unwrap();
        for (file, cfg, source) in [
            ("m9_impact.k", None, "deck_materials"),
            ("m18_abaqus_cantilever.inp", None, "deck_materials"),
            ("m18_gmsh_beam_v4.msh", None, "reference_steel"),
            ("m18_gmsh_beam_v4.msh", Some(config), "deck_materials"),
        ] {
            let inspection = inspect(&exe, examples.join(file).to_str().unwrap(), &root, cfg)?;
            let report = &inspection.report;
            assert_eq!(report["wave_speed_source"], source);
            let eid = report["top_cfl_bottlenecks"][0]["eid"].as_u64().unwrap() as u32;
            let preview = tauri::async_runtime::block_on(crate::vtu_preview::read_vtu_preview(
                inspection.initial_vtu.to_string_lossy().into(),
                Some(vec![eid]),
            ))
            .map_err(io::Error::other)?;
            let value = serde_json::to_value(preview)?;
            assert_eq!(value["ranges"][2], json!([0., 0.]));
            assert!(value["faces"]
                .as_array()
                .unwrap()
                .iter()
                .any(|f| f["element"] == eid));
        }
        fs::remove_dir_all(root)
    }

    #[test]
    fn metal_hardware_json_and_fp32_launch() -> io::Result<()> {
        let report = parse_report(
            Path::new("openexplicit"),
            br#"{"cuda_available":false,"metal_available":true,"gpus":[
                {"index":0,"backend":"metal","name":"Apple M5","vram_total_mb":10923,
                 "unified_memory":true,"max_threads_per_group":1024}]}"#,
        )?;
        let gpu = &report["gpus"][0];
        assert_eq!(report["metal_available"], true);
        assert_eq!(gpu["unified_memory"], true);
        assert_eq!(gpu["max_threads_per_group"], 1024);
        assert_eq!(gpu["vram_total_mb"], 10923);
        let mut request: RunRequest = serde_json::from_value(json!({
            "id":"m17","deck":"hex8.k","solver":"","backend":gpu["backend"],
            "precision":"fp32","assembly":"atomic","threads":0,"outputs":[]
        }))?;
        let deck = Path::new("hex8.k");
        let args = request.args(deck, false)?;
        assert!(args.windows(2).any(|p| p == ["--backend", "metal"]));
        assert!(args.windows(2).any(|p| p == ["--prec", "fp32"]));
        assert!(request.args(deck, true).is_err());
        request.precision = "fp64".into();
        assert!(request.args(deck, false).is_err());
        Ok(())
    }

    #[test]
    fn atomic_switches_are_exclusive_and_claimable() -> io::Result<()> {
        let slot = Slot::default();
        let root = run_directory(&env::temp_dir())?;
        let path = root.join("control");
        let lease = slot.claim("job", Target::Local(path.clone()))?;
        assert!(slot.busy());
        assert!(slot.extract(|| Ok(())).is_err());
        assert!(slot.send("other", "pause").is_err());
        assert!(slot.send("job", "sw4").is_err());
        for token in ["pause", "resume", "sw1", "sw2", "sw3", "stop"] {
            slot.send("job", token)?;
            assert!(!path.with_extension("new").exists());
            assert!(slot.send("job", "stop").is_err());
            assert_eq!(fs::read_to_string(&path)?, format!("{token}\n"));
            fs::remove_file(&path)?;
        }
        slot.cancel("job")?;
        assert!(lease.active.cancelled.load(Ordering::Relaxed));
        drop(lease);
        assert!(!slot.busy());
        assert!(slot.send("job", "pause").is_err());
        slot.extract(|| Ok(()))?;
        fs::remove_dir(root)
    }

    #[test]
    fn ipc_skips_partial_and_malformed_json_without_losing_logs() -> io::Result<()> {
        let event = json!({"event":"sense_switch","step":42,"time_s":0.1,"tend_s":1.,"dt_s":0.001,
            "pct":10.,"ke_j":2.,"ie_j":3.,"te_j":5.,"eroded_solids":7,
            "ns_per_elem_cycle":4.,"sense_switch":"stop","stopped":true});
        assert_eq!(parse_ipc(event.to_string().as_bytes()), Some(event.clone()));
        assert!(parse_ipc(br#"{"event":"progress"}"#).is_none());
        assert!(parse_ipc(br#"{"event":"init","step":12"#).is_none());
        let bytes = format!("diagnostic\n{{oops\n{event}\r\n{event}");
        let stopped = AtomicBool::new(false);
        let messages = Mutex::new(Vec::new());
        pump(bytes.as_bytes(), "stderr", "job", &stopped, &|v| {
            messages.lock().unwrap().push(v)
        })?;
        let messages = messages.into_inner().unwrap();
        assert_eq!(messages.len(), 4);
        assert_eq!(messages[0]["line"], "diagnostic");
        assert_eq!(messages[2]["ipc"], event);
        assert!(messages[3].get("ipc").is_none());
        assert!(stopped.into_inner());
        Ok(())
    }

    #[test]
    #[cfg(unix)]
    fn nonzero_child_exit_drains_both_pipes() -> io::Result<()> {
        let slot = Slot::default();
        let lease = slot.claim("test", Target::Local("unused".into()))?;
        let mut cmd = command("sh");
        cmd.args(["-c", "echo message; echo failure >&2; exit 9"]);
        let messages = Mutex::new(Vec::new());
        let (status, stopped) = stream(cmd, &lease.active, &|v| messages.lock().unwrap().push(v))?;
        assert_eq!(status.code(), Some(9));
        assert!(!stopped);
        let messages = messages.into_inner().unwrap();
        assert!(messages
            .iter()
            .any(|v| v["line"] == "message" && v["source"] == "stdout"));
        assert!(messages
            .iter()
            .any(|v| v["line"] == "failure" && v["source"] == "stderr"));
        Ok(())
    }

    #[test]
    fn staged_sidecar_integration() -> io::Result<()> {
        let exe = env::var_os("OPENEXPLICIT_TEST_CLI")
            .map(PathBuf::from)
            .unwrap_or_else(|| locate("", Some(PathBuf::from("resources"))));
        // Standalone front-end development doesn't require a staged sidecar.
        if !exe.is_file() && env::var_os("OPENEXPLICIT_TEST_CLI").is_none() {
            return Ok(());
        }
        let exe = input(exe)?;
        let root = run_directory(&env::temp_dir())?;
        let deck = root.join("impact demo.k");
        fs::write(&deck, include_str!("../../../examples/m9_impact.k"))?;
        let exe_report = query(&exe, &["--detect-hardware", "--json"])?;
        assert!(exe_report["cpu_cores"].as_u64().unwrap() > 0);
        let blocked = root.join("blocked.k");
        fs::write(&blocked, "*KEYWORD\n*MAT_999\n1\n*END\n")?;
        let report = query(&exe, &["--check-deck", blocked.to_str().unwrap(), "--json"])?;
        assert_eq!(report["unsupported_blockers"][0]["line"], 2);
        let request: RunRequest = serde_json::from_value(json!({
            "id":"m9", "deck":deck, "solver":"", "backend":"cpu","precision":"fp64",
            "assembly":"gather","threads":2, "implicitSolver":"auto",
            "outputs":["d3plot","binout","ascii","vtu","csv","dynain"]
        }))?;
        let slot = Slot::default();
        // The directory event is emitted after acquiring the lease and before
        // spawning the solver. Publish a real preposted stop in that window.
        let halted = execute(&slot, &root, &exe, request.clone(), false, |v| {
            if v.get("directory").is_some() {
                slot.send("m9", "stop").unwrap();
            }
        })?;
        assert!(halted.stopped && halted.code == 0);
        assert!(!halted.directory.join("control").exists());
        let messages = Mutex::new(Vec::new());
        let result = execute(&slot, &root, &exe, request.clone(), false, |v| {
            messages.lock().unwrap().push(v)
        })?;
        let messages = messages.into_inner().unwrap();
        assert_eq!(result.code, 0, "{messages:?}");
        assert!(messages.iter().any(|v| v["ipc"]["event"] == "progress"));
        assert!(messages.iter().any(|v| v["ipc"]["event"] == "done"));
        for name in [
            "last.vtu",
            "states.pvd",
            "history.csv",
            "tables/glstat.csv",
            "d3plot",
            "binout0000",
            "ascii/glstat",
            "dynain",
        ] {
            assert!(result.directory.join(name).is_file(), "{name}");
        }
        let stage = bridge::chain(&root, &deck, &result.directory.join("dynain"))?;
        let report = query(&exe, &["--check-deck", stage.to_str().unwrap(), "--json"])?;
        assert_eq!(report["unsupported_blockers"], json!([]));
        let mut next = request;
        next.deck = stage;
        next.steps = Some(1);
        next.outputs = vec!["dynain".to_owned()];
        for _ in 2..=3 {
            let completed = execute(&slot, &root, &exe, next.clone(), false, |v| {
                if v["source"] == "stderr" {
                    eprintln!("{}", v["line"]);
                }
            })?;
            assert_eq!(completed.code, 0);
            next.deck = bridge::chain(
                &completed.directory,
                &next.deck,
                &completed.directory.join("dynain"),
            )?;
        }
        fs::remove_dir_all(root)
    }
}
