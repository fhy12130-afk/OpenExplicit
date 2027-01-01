//! Persist the same UTF-8 deck the user reviewed. Each queue entry owns a
//! fresh directory, even when generating the same template repeatedly.
use std::{
    fs,
    io::{self, Write},
    path::{Path, PathBuf},
    time::{SystemTime, UNIX_EPOCH},
};

fn save(root: &Path, slug: &str, extension: &str, deck: &str) -> io::Result<PathBuf> {
    if !root.is_absolute()
        || slug.is_empty()
        || slug.len() > 64
        || !slug
            .bytes()
            .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == b'-')
        || !matches!(extension, "k" | "inp")
        || deck.trim().is_empty()
        || deck.contains('\0')
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Invalid template path or deck",
        ));
    }

    let stamp = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_err(io::Error::other)?
        .as_nanos();
    let directory = root.join(format!("{slug}-{stamp}"));
    fs::create_dir_all(root)?;
    fs::create_dir(&directory)?;
    let path = directory.join(format!("{slug}.{extension}"));
    let result = fs::File::create_new(&path).and_then(|mut file| {
        let result = file
            .write_all(deck.as_bytes())
            .and_then(|_| file.sync_all());
        if result.is_err() {
            drop(file);
            let _ = fs::remove_file(&path);
        }
        result
    });
    if result.is_err() {
        let _ = fs::remove_dir(&directory);
    }
    result.map(|_| path)
}

#[tauri::command]
pub async fn write_generated_deck(
    app: tauri::AppHandle,
    output_root: Option<PathBuf>,
    slug: String,
    extension: String,
    deck: String,
) -> crate::Response<PathBuf> {
    crate::blocking(move || {
        let root = match output_root {
            Some(path) => path,
            None => crate::runs(&app)?.join("Templates"),
        };
        save(&root, &slug, &extension, &deck)
    })
    .await
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver;
    use serde::Deserialize;
    use serde_json::{json, Value};
    use std::{collections::HashSet, env, sync::Mutex};

    #[test]
    fn distinct_generated_files_and_safe_names() -> io::Result<()> {
        let root = solver::run_directory(&env::temp_dir())?;
        let content = "*KEYWORD\n*END\n";
        let first = save(&root, "rc-column", "k", content)?;
        let next = save(&root, "rc-column", "k", "other")?;
        assert_ne!(first.parent(), next.parent());
        assert_eq!(fs::read_to_string(first)?, content);
        for slug in ["", ".", "..", "../escape", "a/b", r"a\b", "a:b"] {
            assert!(save(&root, slug, "k", content).is_err());
        }
        assert!(save(&root, "riks", "k.exe", content).is_err());
        assert!(save(&root, "riks", "inp", " \n").is_err());
        fs::remove_dir_all(root)
    }

    #[derive(Deserialize)]
    struct GeneratedDeck {
        slug: String,
        extension: String,
        deck: String,
        nodes: usize,
        elements: usize,
        errors: Vec<String>,
    }

    fn cli() -> io::Result<PathBuf> {
        if let Some(exe) = env::var_os("OPENEXPLICIT_TEST_CLI") {
            return solver::input(exe);
        }
        let filename = format!("openexplicit{}", env::consts::EXE_SUFFIX);
        ["../../build", "../../build/Release", "resources"]
            .iter()
            .find_map(|folder| solver::input(Path::new(folder).join(&filename)).ok())
            .ok_or_else(|| {
                io::Error::other(
                    "Build openexplicit or set OPENEXPLICIT_TEST_CLI before cargo test",
                )
            })
    }

    // Exercise the actual queue command, including the default export options.
    fn solve(
        exe: &Path,
        root: &Path,
        path: &Path,
        backend: &str,
        precision: &str,
    ) -> io::Result<Value> {
        let request = serde_json::from_value(json!({
            "id":"studio", "deck":path, "solver":"", "backend":backend, "precision":precision,
            "assembly":"gather", "threads":2, "outputs":["vtu","csv","dynain"]
        }))?;
        let events = Mutex::new(Vec::new());
        let result = solver::execute(
            &solver::Slot::default(),
            root,
            exe,
            request,
            false,
            |event| {
                if event["ipc"]["event"] == "done" || event["source"] == "stderr" {
                    events.lock().unwrap().push(event);
                }
            },
        )?;
        let result = serde_json::to_value(result)?;
        let events = events.into_inner().unwrap();
        assert_eq!(result["code"], 0, "{path:?}: {events:?}");
        assert_eq!(result["stopped"], false);
        assert!(
            events
                .iter()
                .any(|e| e["ipc"]["event"] == "done" && e["ipc"]["stopped"] == false),
            "{path:?}: {events:?}"
        );
        let run = Path::new(result["directory"].as_str().unwrap());
        let summary = fs::read(run.join("summary.json"))?;
        Ok(serde_json::from_slice(&summary)?)
    }

    #[test]
    fn generated_templates_pass_real_preflight_and_solve() -> io::Result<()> {
        let exe = cli()?;
        let hardware = solver::query(&exe, &["--detect-hardware", "--json"])?;
        let output = solver::command("node")
            .current_dir("..")
            .args(["--experimental-strip-types", "--input-type=module", "-e",
                "import {templateVariants} from './src/templates.ts'; console.log(JSON.stringify(templateVariants()));"])
            .output()?;
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let variants: Vec<GeneratedDeck> = serde_json::from_slice(&output.stdout)?;
        assert_eq!(variants.len(), 24);
        let root = solver::run_directory(&env::temp_dir())?;
        let mut seen = HashSet::new();
        for variant in &variants {
            let GeneratedDeck {
                slug,
                extension,
                deck,
                nodes,
                elements,
                errors,
            } = variant;
            assert!(errors.is_empty(), "{slug}.{extension}: {errors:?}");
            let path = save(&root, slug, extension, deck)?;
            let check = solver::command(&exe)
                .arg("--check-deck")
                .arg(&path)
                .arg("--json")
                .output()?;
            assert_eq!(
                check.status.code(),
                Some(0),
                "{path:?}: {} {}",
                String::from_utf8_lossy(&check.stderr),
                String::from_utf8_lossy(&check.stdout)
            );
            let report: Value = serde_json::from_slice(&check.stdout)?;
            assert_eq!(report["unsupported_blockers"], json!([]), "{path:?}");
            assert_eq!(report["counts"]["nodes"], *nodes, "{path:?}");
            assert_eq!(report["counts"]["elements"], *elements, "{path:?}");
            let initial = path.with_extension("vtu");
            let quality = solver::query(
                &exe,
                &[
                    "--mesh-quality",
                    path.to_str().unwrap(),
                    "--json",
                    "--export-initial-vtu",
                    initial.to_str().unwrap(),
                ],
            )?;
            assert_eq!(quality["inverted_count"], 0, "{path:?}");
            assert!(initial.metadata()?.len() > 0);
            let summary = solve(&exe, &root, &path, "cpu", "fp64")?;
            if slug == "rc-column" {
                assert_eq!(summary["deformable_solid_count"], *elements);
                assert_eq!(summary["ext_history_bytes"], 0);
                assert_eq!(summary["time_s"], summary["tend_s"]);
                // Exercise both concrete materials and both loading paths.
                // Do not accept a silent CPU fallback on a reported GPU.
                for backend in ["cpu", "metal", "cuda"] {
                    if backend == "cpu" || hardware[format!("{backend}_available")] == true {
                        let run = solve(&exe, &root, &path, backend, "fp32")?;
                        assert_eq!(run["backend"], backend);
                        assert_eq!(run["prec"], "fp32");
                        assert_eq!(run["time_s"], summary["tend_s"]);
                        assert_eq!(run["material"], summary["material"]);
                    }
                }
            }
            if summary["solver_phase"] == "modal" {
                assert!(!summary["frequencies_hz"].as_array().unwrap().is_empty());
            } else {
                assert!(summary["steps"].as_u64().unwrap() > 0, "{path:?}");
            }
            if slug == "taylor" {
                assert!(summary["max_solid_epsp"].as_f64().unwrap() > 0.);
            }
            seen.insert((slug.as_str(), extension.as_str()));
        }
        for name in [
            "rc-column",
            "cantilever",
            "taylor",
            "lrb",
            "fire-column",
            "riks",
        ] {
            assert!(seen.contains(&(name, "k")), "Missing {name}.k");
        }
        for name in ["cantilever", "riks"] {
            assert!(seen.contains(&(name, "inp")), "Missing {name}.inp");
        }
        fs::remove_dir_all(root)
    }
}
