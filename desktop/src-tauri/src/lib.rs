mod bridge;
mod compare;
mod d3plot_preview;
mod doe;
mod png_export;
mod solver;
mod templates;
mod vtu_preview;

use serde::Serialize;
use serde_json::Value;
use solver::{RunRequest, RunResult, Slot};
use std::{
    io,
    path::{Path, PathBuf},
};
use tauri::{AppHandle, Emitter, Manager};
use tokio::sync::Semaphore;

type Response<T> = Result<T, String>;

// Serialize both preflight commands to bound memory during directory imports.
static PREFLIGHT: Semaphore = Semaphore::const_new(1);

async fn blocking<T: Send + 'static>(
    work: impl FnOnce() -> io::Result<T> + Send + 'static,
) -> Response<T> {
    tauri::async_runtime::spawn_blocking(work)
        .await
        .map_err(|e| e.to_string())?
        .map_err(|e| e.to_string())
}

fn runs(app: &AppHandle) -> io::Result<PathBuf> {
    let dir = app
        .path()
        .document_dir()
        .or_else(|_| app.path().app_local_data_dir())
        .map_err(io::Error::other)?;
    Ok(dir.join("OpenExplicit").join("Runs"))
}

fn locate(app: &AppHandle, solver: &str) -> PathBuf {
    solver::locate(solver, app.path().resource_dir().ok())
}

#[tauri::command]
async fn detect_hardware(app: AppHandle, solver: String) -> Response<Value> {
    blocking(move || solver::query(&locate(&app, &solver), &["--detect-hardware", "--json"])).await
}

#[tauri::command]
async fn check_deck(
    app: AppHandle,
    solver: String,
    path: String,
    gmsh_config: Option<String>,
) -> Response<Value> {
    let _permit = PREFLIGHT.acquire().await.map_err(|e| e.to_string())?;
    blocking(move || {
        let mut args = vec!["--check-deck", &path, "--json"];
        if let Some(config) = gmsh_config.as_deref() {
            args.extend(["--gmsh-config", config]);
        }
        solver::query(&locate(&app, &solver), &args)
    })
    .await
}

#[tauri::command]
async fn peek_lines(
    app: AppHandle,
    solver: String,
    path: String,
    line: u32,
    radius: u32,
) -> Response<Value> {
    blocking(move || {
        solver::query(
            &locate(&app, &solver),
            &["--peek-lines", &format!("{path}:{line}:{radius}")],
        )
    })
    .await
}

fn files(
    mut pending: Vec<PathBuf>,
    mut visit: impl FnMut(PathBuf) -> io::Result<()>,
) -> io::Result<()> {
    while let Some(path) = pending.pop() {
        // The solver may claim a control file or finish an atomic write while
        // the artifact tab enumerates the directory.
        let kind = match path.symlink_metadata() {
            Ok(meta) => meta.file_type(),
            Err(e) if e.kind() == io::ErrorKind::NotFound => continue,
            Err(e) => return Err(e),
        };
        if kind.is_dir() {
            for entry in path.read_dir()? {
                let entry = entry?;
                if !entry.file_name().to_string_lossy().starts_with('.') {
                    pending.push(entry.path());
                }
            }
        } else if kind.is_file() {
            visit(path)?;
        }
    }
    Ok(())
}

#[tauri::command]
async fn collect_decks(paths: Vec<PathBuf>) -> Response<Vec<PathBuf>> {
    blocking(move || {
        let mut decks = Vec::new();
        files(paths, |path| {
            if solver::deck_format(&path).is_some() {
                decks.push(std::path::absolute(path)?);
            }
            Ok(())
        })?;
        decks.sort();
        decks.dedup();
        Ok(decks)
    })
    .await
}

async fn execute(app: AppHandle, request: RunRequest, remote: bool) -> Response<RunResult> {
    blocking(move || {
        let exe = locate(&app, &request.solver);
        solver::execute(
            &app.state::<Slot>(),
            &runs(&app)?,
            &exe,
            request,
            remote,
            |event| {
                let _ = app.emit("solver-event", event);
            },
        )
    })
    .await
}

#[tauri::command]
async fn start_job(app: AppHandle, request: RunRequest) -> Response<RunResult> {
    execute(app, request, false).await
}

#[tauri::command]
async fn run_remote_ssh_job(app: AppHandle, request: RunRequest) -> Response<RunResult> {
    execute(app, request, true).await
}

#[tauri::command]
async fn send_sense_switch(app: AppHandle, id: String, token: String) -> Response<()> {
    blocking(move || app.state::<Slot>().send(&id, &token)).await
}

#[tauri::command]
fn cancel_job(app: AppHandle, id: String) -> Response<()> {
    app.state::<Slot>().cancel(&id).map_err(|e| e.to_string())
}

#[derive(Serialize)]
struct Artifact {
    name: String,
    path: PathBuf,
    size: u64,
}

#[tauri::command]
async fn list_artifacts(directory: PathBuf) -> Response<Vec<Artifact>> {
    blocking(move || {
        let mut artifacts = Vec::new();
        files(vec![directory.clone()], |path| {
            let name = path
                .strip_prefix(&directory)
                .map_err(io::Error::other)?
                .to_string_lossy()
                .replace('\\', "/");
            if name != "control" && !name.starts_with("control.") {
                if let Ok(meta) = path.metadata() {
                    artifacts.push(Artifact {
                        name,
                        path,
                        size: meta.len(),
                    });
                }
            }
            Ok(())
        })?;
        artifacts.sort_by(|a, b| a.name.cmp(&b.name));
        Ok(artifacts)
    })
    .await
}

fn launch(tool: &str, executable: &str, path: &Path) -> io::Result<()> {
    let executable = executable.trim();
    let mut cmd = match tool {
        "folder" => {
            #[cfg(target_os = "macos")]
            let opener = "open";
            #[cfg(target_os = "linux")]
            let opener = "xdg-open";
            #[cfg(windows)]
            let opener = "explorer.exe";
            let mut cmd = solver::command(opener);
            let folder = if path.is_dir() {
                path
            } else {
                path.parent()
                    .ok_or_else(|| io::Error::other("Missing parent folder"))?
            };
            cmd.arg(folder);
            cmd
        }
        "paraview" | "lsprepost" => {
            let exe = if executable.is_empty() {
                if tool == "paraview" {
                    "paraview"
                } else {
                    "lsprepost"
                }
            } else {
                executable
            };
            let mut cmd = if cfg!(target_os = "macos") && exe.ends_with(".app") {
                let mut open = solver::command("open");
                open.args(["-a", exe]);
                open
            } else {
                solver::command(exe)
            };
            cmd.arg(solver::input(path)?);
            cmd
        }
        _ => return Err(io::Error::other("Unknown viewer")),
    };
    let mut child = cmd
        .spawn()
        .map_err(|e| io::Error::other(format!("{tool}: {e}")))?;
    std::thread::spawn(move || {
        let _ = child.wait();
    });
    Ok(())
}

#[tauri::command]
async fn open_external_tool(tool: String, executable: String, path: PathBuf) -> Response<()> {
    blocking(move || launch(&tool, &executable, &path)).await
}

#[tauri::command]
async fn chain_dynain(app: AppHandle, deck: PathBuf, dynain: PathBuf) -> Response<PathBuf> {
    blocking(move || {
        bridge::chain(
            &solver::run_directory(&runs(&app)?)?,
            &solver::input(deck)?,
            &solver::input(dynain)?,
        )
    })
    .await
}

#[tauri::command]
async fn generate_d3dump_bridge(
    app: AppHandle,
    dump: PathBuf,
    deck: PathBuf,
    executable: String,
    run: bool,
    psid: Option<u32>,
) -> Response<bridge::Bridge> {
    blocking(move || {
        let action = || {
            bridge::generate(
                solver::run_directory(&runs(&app)?)?,
                &dump,
                &deck,
                &executable,
                run,
                psid.unwrap_or_default(),
            )
        };
        if run {
            app.state::<Slot>().extract(action)
        } else {
            action()
        }
    })
    .await
}

pub fn run() {
    tauri::Builder::default()
        .plugin(tauri_plugin_dialog::init())
        .plugin(tauri_plugin_shell::init())
        .manage(Slot::default())
        .manage(solver::TemporaryPreviews::default())
        .on_window_event(|window, event| {
            if let tauri::WindowEvent::CloseRequested { api, .. } = event {
                if window.state::<Slot>().busy() {
                    api.prevent_close();
                    let _ = window.emit("solver-busy", ());
                }
            }
        })
        .invoke_handler(tauri::generate_handler![
            detect_hardware,
            check_deck,
            solver::inspect_mesh_quality,
            peek_lines,
            collect_decks,
            start_job,
            send_sense_switch,
            cancel_job,
            list_artifacts,
            vtu_preview::read_vtu_preview_with_options,
            d3plot_preview::inspect_d3plot,
            d3plot_preview::read_d3plot_frame,
            png_export::save_png_export,
            compare::read_curve_file,
            compare::export_curve,
            doe::scan_deck_parameters,
            doe::generate_doe_sweep,
            doe::export_doe_summary,
            templates::write_generated_deck,
            open_external_tool,
            generate_d3dump_bridge,
            run_remote_ssh_job,
            chain_dynain,
        ])
        .run(tauri::generate_context!())
        .expect("OpenExplicit Desktop initialization failed");
}
