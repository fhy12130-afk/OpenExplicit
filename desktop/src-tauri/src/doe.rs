//! Numeric parameters on the root deck. Keep includes on disk in their original
//! scopes and write only the selected literal spans into each generated deck.
use crate::solver::{self, DeckFormat};
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeMap,
    fs::{self, File},
    io::{self, BufWriter, Write},
    ops::Range,
    path::{Path, PathBuf},
};

const LIMIT: usize = 100;
const SUMMARY: &str = "doe_summary.csv";

#[derive(Serialize)]
pub struct DeckParam {
    name: String,
    kind: char,
    value: f64,
    line: usize,
    raw: String,
    #[serde(skip)]
    span: Range<usize>,
}

#[derive(Deserialize)]
pub struct DoeAxis {
    name: String,
    values: Vec<f64>,
}

#[derive(Serialize)]
pub struct DoeCase {
    deck_path: PathBuf,
    output_root: PathBuf,
    parameters: BTreeMap<String, f64>,
    case_count: usize,
}

struct Deck {
    text: String,
    params: Vec<DeckParam>,
}

// LS-DYNA accepts multiple pairs per card, with either commas or 10+10 byte
// fields. Convert fixed-width parameters to free fields before substitutions so
// longer replacements cannot shift or truncate an adjacent field.
fn pairs(card: &str, inp: bool) -> Vec<(&str, &str)> {
    if inp {
        card.split(',').filter_map(|s| s.split_once('=')).collect()
    } else if card.contains(',') {
        let mut tokens = card.split(',');
        std::iter::from_fn(|| Some((tokens.next()?, tokens.next()?))).collect()
    } else if card.is_ascii() && card.len() > 10 {
        (0..card.len())
            .step_by(20)
            .filter_map(|i| {
                let pair = &card[i..card.len().min(i + 20)];
                (pair.len() > 10).then(|| pair.split_at(10))
            })
            .collect()
    } else {
        Vec::new()
    }
}

fn unquote(s: &str) -> &str {
    if s.len() > 1 && s.starts_with(['"', '\'']) && s.as_bytes().first() == s.as_bytes().last() {
        &s[1..s.len() - 1]
    } else {
        s
    }
}

// Abaqus has no *INCLUDE_PATH. Keep INPUT relative to the source directory
// by spelling it out, including paths with spaces or commas in quotes.
fn inp_include(line: &str, base: &Path) -> io::Result<String> {
    for (i, _) in line.match_indices(',') {
        let Some((option, tail)) = line[i + 1..].split_once('=') else {
            break;
        };
        if !option.trim().eq_ignore_ascii_case("INPUT") {
            continue;
        }
        let tail = tail.trim_start();
        let len = if tail.starts_with(['"', '\'']) {
            tail[1..]
                .find(&tail[..1])
                .ok_or_else(|| io::Error::other("Unclosed INPUT quote"))?
                + 2
        } else {
            tail.find(',').unwrap_or(tail.len())
        };
        let path = unquote(tail[..len].trim());
        if path.is_empty() {
            break;
        }
        if Path::new(path).is_absolute() {
            return Ok(line.into());
        }
        let full = base.join(path);
        let value = full
            .to_str()
            .filter(|s| {
                !s.contains(['"', '\n', '\r', '&']) && !base.to_string_lossy().contains('<')
            })
            .ok_or_else(|| io::Error::other("Invalid Abaqus include path"))?;
        return Ok(format!(
            "{}\"{}\"{}",
            &line[..line.len() - tail.len()],
            value,
            &tail[len..]
        ));
    }
    Err(io::Error::other("Expected *INCLUDE, INPUT=path"))
}

impl Deck {
    fn parameter_card(&mut self, raw: &str, card: &str, line: usize, inp: bool) {
        let fields = pairs(card, inp);
        if fields.is_empty() {
            self.text.push_str(raw);
            return;
        }
        for (index, (lhs, rhs)) in fields.into_iter().enumerate() {
            if index != 0 {
                self.text.push(',');
            }
            self.text.push_str(lhs);
            self.text.push(if inp { '=' } else { ',' });
            let start = self.text.len() + rhs.len() - rhs.trim_start().len();
            self.text.push_str(rhs);
            let lhs = lhs.trim();
            let rhs = rhs.trim();
            let (kind, name) = if inp {
                ('R', lhs)
            } else if let Some(kind) = lhs.chars().next() {
                (kind.to_ascii_uppercase(), lhs[kind.len_utf8()..].trim())
            } else {
                continue;
            };
            if !matches!(kind, 'I' | 'R')
                || name.is_empty()
                || !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
            {
                continue;
            }
            // Preserve dependent expressions verbatim. Only literal values are sweep axes.
            let Ok(value) = rhs.replace(['D', 'd'], "e").parse::<f64>() else {
                continue;
            };
            if value.is_finite() {
                self.params.push(DeckParam {
                    name: name.into(),
                    kind,
                    value: if kind == 'I' { value.trunc() } else { value },
                    line,
                    raw: raw.into(),
                    span: start..start + rhs.len(),
                });
            }
        }
        self.text.push_str(&raw[card.len()..]);
    }

    fn read(path: &Path) -> io::Result<Self> {
        let path = solver::input(path)?;
        let inp = match solver::deck_format(&path) {
            Some(DeckFormat::LsDyna) => false,
            Some(DeckFormat::Abaqus) => true,
            _ => return Err(io::Error::other("DOE requires an LS-DYNA or Abaqus deck")),
        };
        let base = path
            .parent()
            .ok_or_else(|| io::Error::other("Missing model directory"))?;
        let source = fs::read_to_string(path.as_path())?;
        let mut deck = Self {
            text: String::with_capacity(source.len()),
            params: Vec::new(),
        };
        let mut key = String::new();
        // Keep self-contained decks self-contained for the SSH runner.
        let mut insert_path = !inp
            && source.lines().any(|line| {
                line.trim_start_matches('\u{feff}')
                    .trim_start()
                    .get(..8)
                    .is_some_and(|prefix| prefix.eq_ignore_ascii_case("*INCLUDE"))
            });
        let mut lines = source.trim_start_matches('\u{feff}').lines().enumerate();
        while let Some((index, raw)) = lines.next() {
            let card = if inp {
                raw
            } else {
                raw.split('$').next().unwrap_or("")
            };
            let trim = card.trim();
            if trim.starts_with('*') && !trim.starts_with("**") {
                key = trim
                    .split([',', ' ', '\t'])
                    .next()
                    .unwrap_or("")
                    .to_ascii_uppercase();
                if insert_path && key != "*KEYWORD" {
                    let parent = base
                        .to_str()
                        .filter(|s| !s.contains(['\n', '\r', '&', '$']))
                        .ok_or_else(|| io::Error::other("Unsupported include path characters"))?;
                    deck.text.push_str(&format!("*INCLUDE_PATH\n{parent}\n"));
                    insert_path = false;
                }
                if inp && key == "*INCLUDE" {
                    let mut header = trim.to_owned();
                    while header.ends_with(',') {
                        let (_, next) = lines
                            .find(|(_, s)| {
                                !s.trim().is_empty() && !s.trim_start().starts_with("**")
                            })
                            .ok_or_else(|| io::Error::other("Incomplete *INCLUDE"))?;
                        header.push_str(next.trim());
                    }
                    deck.text.push_str(&inp_include(&header, base)?);
                } else {
                    deck.text.push_str(raw);
                }
                if !inp && key == "*END" {
                    for (_, rest) in lines {
                        deck.text.push('\n');
                        deck.text.push_str(rest);
                    }
                    deck.text.push('\n');
                    break;
                }
            } else if trim.is_empty() || trim.starts_with("**") {
                deck.text.push_str(raw);
            } else if key == "*PARAMETER" || (!inp && key == "*PARAMETER_LOCAL") {
                deck.parameter_card(raw, card, index + 1, inp);
            } else if !inp && matches!(key.as_str(), "*INCLUDE_PATH" | "*INCLUDE_PATH_RELATIVE") {
                deck.text
                    .push_str(&base.join(unquote(trim)).to_string_lossy());
                deck.text.push_str(&raw[card.len()..]);
            } else {
                deck.text.push_str(raw);
            }
            deck.text.push('\n');
        }
        Ok(deck)
    }

    fn validate(&self, axes: &mut [DoeAxis]) -> io::Result<usize> {
        if !(1..=2).contains(&axes.len())
            || (axes.len() == 2 && axes[0].name.eq_ignore_ascii_case(&axes[1].name))
        {
            return Err(io::Error::other("Choose one or two distinct parameters"));
        }
        let mut count = 1;
        for axis in axes {
            let mut matches = self
                .params
                .iter()
                .filter(|p| p.name.eq_ignore_ascii_case(&axis.name));
            let Some(param) = matches.next() else {
                return Err(io::Error::other(format!("Unknown parameter {}", axis.name)));
            };
            if matches.next().is_some() {
                return Err(io::Error::other(format!(
                    "Ambiguous parameter {}",
                    axis.name
                )));
            }
            axis.name.clone_from(&param.name);
            if axis.values.is_empty() || axis.values.len() > LIMIT / count {
                return Err(io::Error::other("A sweep requires 1–100 cases"));
            }
            if axis.values.iter().any(|x| {
                !x.is_finite()
                    || (param.kind == 'I' && (x.fract() != 0. || x.abs() > 9_007_199_254_740_991.))
            }) {
                return Err(io::Error::other(format!(
                    "Invalid {} value for {}",
                    param.kind, param.name
                )));
            }
            count *= axis.values.len();
        }
        Ok(count)
    }

    fn write(&self, case: &DoeCase) -> io::Result<()> {
        let mut out = BufWriter::new(File::create_new(&case.deck_path)?);
        let mut pos = 0;
        for p in &self.params {
            if let Some(value) = case.parameters.get(&p.name) {
                out.write_all(&self.text.as_bytes()[pos..p.span.start])?;
                write!(out, "{value}")?;
                pos = p.span.end;
            }
        }
        out.write_all(&self.text.as_bytes()[pos..])?;
        out.flush()
    }
}

fn generate(path: &Path, root: &Path, mut axes: Vec<DoeAxis>) -> io::Result<Vec<DoeCase>> {
    let deck = Deck::read(path)?;
    let count = deck.validate(&mut axes)?;
    let root = std::path::absolute(root)?;
    fs::create_dir_all(&root)?;
    if root.join(SUMMARY).try_exists()?
        || fs::read_dir(&root)?.any(|e| {
            e.is_ok_and(|entry| {
                entry.file_name().to_string_lossy().starts_with("case_001_")
                    && entry.path().is_dir()
            })
        })
    {
        return Err(io::Error::other(
            "Sweep output exists. Choose a new folder.",
        ));
    }
    let mut cases = Vec::with_capacity(count);
    let width = axes.last().unwrap().values.len();
    for i in 0..count {
        let mut name = format!("case_{:03}", i + 1);
        let mut parameters = BTreeMap::new();
        for (j, axis) in axes.iter().enumerate() {
            let value = axis.values[if j == 0 && axes.len() == 2 {
                i / width
            } else {
                i % width
            }];
            let short = if value != 0. && !(1e-6..1e8).contains(&value.abs()) {
                format!("{value:e}")
            } else {
                value.to_string()
            };
            name.push_str(&format!("_{}_{short}", axis.name));
            parameters.insert(axis.name.clone(), value);
        }
        let dir = root.join(&name);
        // with_extension() would drop all characters after a decimal point.
        let deck_path = dir.join(format!(
            "{name}.{}",
            path.extension().unwrap().to_string_lossy()
        ));
        let case = DoeCase {
            deck_path,
            parameters,
            output_root: root.clone(),
            case_count: count,
        };
        // Reserve each directory exclusively. On write failure only clean files
        // created by this operation, never remove an existing tree recursively.
        let created = fs::create_dir(&dir);
        let owned = created.is_ok();
        cases.push(case);
        if let Err(error) = created.and_then(|_| deck.write(&cases[i])) {
            if !owned {
                cases.pop();
            }
            for case in &cases {
                let _ = fs::remove_file(&case.deck_path);
                if let Some(parent) = case.deck_path.parent() {
                    let _ = fs::remove_dir(parent);
                }
            }
            return Err(error);
        }
    }
    Ok(cases)
}

#[tauri::command]
pub async fn scan_deck_parameters(deck_path: String) -> Result<Vec<DeckParam>, String> {
    crate::blocking(move || Ok(Deck::read(Path::new(&deck_path))?.params)).await
}

#[tauri::command]
pub async fn generate_doe_sweep(
    deck_path: String,
    output_root: String,
    axes: Vec<DoeAxis>,
) -> Result<Vec<DoeCase>, String> {
    crate::blocking(move || generate(Path::new(&deck_path), Path::new(&output_root), axes)).await
}

fn write_summary(root: &Path, csv: &str) -> io::Result<()> {
    const HEADER: &str = "case,status,";
    let path = root.join(SUMMARY);
    if !csv.starts_with(HEADER)
        || (path.try_exists()?
            && (path.is_symlink() || !fs::read_to_string(&path)?.starts_with(HEADER)))
    {
        return Err(io::Error::other("Cannot replace an unrelated summary"));
    }
    let tmp = root.join(".doe_summary.csv.tmp");
    let mut file = File::create_new(&tmp)?;
    let result = file.write_all(csv.as_bytes());
    drop(file);
    let result = result.and_then(|_| fs::rename(&tmp, path));
    if result.is_err() {
        let _ = fs::remove_file(tmp);
    }
    result
}

#[tauri::command]
pub async fn export_doe_summary(output_root: String, csv: String) -> Result<(), String> {
    crate::blocking(move || write_summary(Path::new(&output_root), &csv)).await
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::env;

    fn axis(name: &str, values: &[f64]) -> DoeAxis {
        DoeAxis {
            name: name.into(),
            values: values.to_vec(),
        }
    }

    fn check_decks(cases: &[DoeCase]) -> io::Result<()> {
        let Some(bin) = env::var_os("OPENEXPLICIT_TEST_CLI") else {
            return Ok(());
        };
        let mut energies = Vec::new();
        for case in cases {
            let report = solver::query(
                Path::new(&bin),
                &["--check-deck", case.deck_path.to_str().unwrap(), "--json"],
            )?;
            assert_eq!(report["unsupported_blockers"], serde_json::json!([]));
            assert_eq!(report["counts"]["nodes"], 99);
            let request = serde_json::from_value(serde_json::json!({
                "id":"m20-doe", "deck":case.deck_path, "solver":"", "backend":"cpu",
                "precision":"fp64", "assembly":"gather", "threads":1, "outputs":["csv"]
            }))?;
            let messages = std::sync::Mutex::new(Vec::new());
            let result = solver::execute(
                &solver::Slot::default(),
                &case.output_root,
                Path::new(&bin),
                request,
                false,
                |event| messages.lock().unwrap().push(event),
            )?;
            let messages = messages.into_inner().unwrap();
            assert_eq!(serde_json::to_value(&result)?["code"], 0, "{messages:?}");
            let done = messages
                .iter()
                .find(|m| m["ipc"]["event"] == "done")
                .unwrap();
            energies.push(done["ipc"]["te_j"].as_f64().unwrap());
        }
        assert_ne!(
            energies.first(),
            energies.last(),
            "Load sweep must affect final energy"
        );
        Ok(())
    }

    #[test]
    fn cartesian_fixed_local_include_and_real_preflight() -> io::Result<()> {
        let root = solver::run_directory(&env::temp_dir())?;
        let model = root.join("source.k");
        let mesh = root.join("mesh dir");
        fs::create_dir(&mesh)?;
        fs::write(
            mesh.join("m12_cantilever.inc"),
            include_str!("../../../examples/m12_cantilever.inc"),
        )?;
        fs::write(root.join("extra.inc"), "*PARAMETER\nR factor,1\n")?;
        let source = include_str!("../../../examples/m17_hex8.k")
            .replace("*INCLUDE\n", concat!("*PARAMETER\n$ comment\n",
                "R FC2     -5.500E+07I JOB             17R stroke      1.2D-3I id               1\n",
                "R force,-2000, R keep,1 $ comment\n",
                "*PARAMETER_LOCAL\nI count,2\n*PARAMETER_EXPRESSION\nR x,&force*2\n",
                "*INCLUDE\nextra.inc\n",
                "*INCLUDE_PATH_RELATIVE\n'mesh dir'\n*INCLUDE\n"))
            .replace("2,3,1,-2000","2,3,1,&force");
        fs::write(&model, &source)?;
        let params = Deck::read(&model)?.params;
        assert_eq!(params.len(), 7);
        assert_eq!((&*params[0].name, params[0].value), ("FC2", -5.5e7));
        assert_eq!((params[1].kind, params[1].value), ('I', 17.));
        assert_eq!((params[2].line, params[2].value), (6, 0.0012));
        assert_eq!(params[4].raw, "R force,-2000, R keep,1 $ comment");
        assert_eq!(params[6].name, "count");
        let out = root.join("doe");
        let cases = generate(
            &model,
            &out,
            vec![axis("FORCE", &[-10.25, -20.]), axis("count", &[1., 2., 3.])],
        )?;
        assert_eq!(cases.len(), 6);
        for (i, case) in cases.iter().enumerate() {
            assert_eq!(case.case_count, 6);
            assert_eq!(case.parameters["force"], if i < 3 { -10.25 } else { -20. });
            assert_eq!(case.parameters["count"], (i % 3 + 1) as f64);
            assert_eq!(
                case.deck_path.file_stem(),
                case.deck_path.parent().unwrap().file_name()
            );
            let generated = fs::read_to_string(&case.deck_path)?;
            assert!(generated.contains(&format!("*INCLUDE_PATH\n{}\n", root.display())));
            assert!(generated.contains(&format!("*INCLUDE_PATH_RELATIVE\n{}\n", mesh.display())));
            assert!(generated.contains("R x,&force*2\n"));
            assert!(generated.contains("2,3,1,&force\n"));
            assert!(generated.contains("R keep,1 $ comment"));
            let got = Deck::read(&case.deck_path)?.params;
            assert_eq!(got[4].value, case.parameters["force"]);
            assert_eq!(got[6].value, case.parameters["count"]);
        }
        assert!(cases[0]
            .deck_path
            .ends_with("case_001_force_-10.25_count_1.k"));
        assert_eq!(fs::read_to_string(model)?, source);
        check_decks(&cases)?;
        fs::remove_dir_all(root)
    }

    #[test]
    fn abaqus_input_continuation_and_real_preflight() -> io::Result<()> {
        let root = solver::run_directory(&env::temp_dir())?;
        let model = root.join("source.INP");
        let child = root.join("mesh, 1.inp");
        fs::write(
            &child,
            include_str!("../../../examples/m18_abaqus_cantilever.inp")
                .replace("TIP, 3, -2000.", "TIP, 3, <load>"),
        )?;
        let source = "*Parameter\r\n** keep\r\nload=-2D3, b = 3.5\r\n*Include,\r\nINPUT = \"mesh, 1.inp\"\r\n";
        fs::write(&model, source)?;
        let params = Deck::read(&model)?.params;
        assert_eq!(params.len(), 2);
        assert_eq!(
            (params[0].line, params[0].value, params[1].kind),
            (3, -2e3, 'R')
        );
        let cases = generate(
            &model,
            &root.join("cases"),
            vec![axis("load", &[-12.25, -15.])],
        )?;
        let first = fs::read_to_string(&cases[0].deck_path)?;
        assert!(first.contains("load=-12.25, b = 3.5"));
        assert!(first.contains(&format!("*Include,INPUT = \"{}\"", child.display())));
        assert!(!first.contains("*INCLUDE_PATH"));
        assert_eq!(fs::read_to_string(model)?, source);
        check_decks(&cases)?;
        fs::remove_dir_all(root)
    }

    #[test]
    fn invalid_sweeps_do_not_create_files_or_clobber_existing_cases() -> io::Result<()> {
        let root = solver::run_directory(&env::temp_dir())?;
        let model = root.join("source.k");
        fs::write(
            &model,
            "*KEYWORD\n*PARAMETER\nIx,1,Ry,2,Ra,1,RA,3\n*END\n*PARAMETER\nRz,1\n",
        )?;
        let out = root.join("doe");
        for invalid in [
            vec![],
            vec![axis("y", &[])],
            vec![axis("x", &[0.5])],
            vec![axis("y", &[f64::NAN])],
            vec![axis("a", &[1.])],
            vec![axis("z", &[1.])],
            vec![axis("X", &[2.]), axis("x", &[3.])],
            vec![axis("x", &[1.]), axis("y", &[1.]), axis("y", &[1.])],
            vec![axis("x", &[1.; 101])],
            vec![axis("x", &[1.; 10]), axis("y", &[1.; 11])],
        ] {
            assert!(generate(&model, &out, invalid).is_err());
            assert!(!out.exists());
        }
        let cases = generate(&model, &out, vec![axis("y", &[1.])])?;
        let original = fs::read_to_string(&cases[0].deck_path)?;
        assert!(!original.contains("*INCLUDE"));
        assert!(generate(&model, &out, vec![axis("y", &[1.])]).is_err());
        assert_eq!(fs::read_to_string(&cases[0].deck_path)?, original);
        fs::remove_dir_all(root)
    }

    #[test]
    fn hundred_cases_preserve_adjacent_fixed_fields() -> io::Result<()> {
        let root = solver::run_directory(&env::temp_dir())?;
        let model = root.join("fixed.k");
        fs::write(
            &model,
            "*KEYWORD\n*PARAMETER\nR FC2     -5.500E+07I JOB             17\n*END\n",
        )?;
        let values = (1..=100)
            .map(|i| -1.234567890123e15 * i as f64)
            .collect::<Vec<_>>();
        let cases = generate(&model, &root.join("doe"), vec![axis("FC2", &values)])?;
        assert_eq!(cases.len(), 100);
        for (case, expected) in cases.iter().zip(values) {
            let params = Deck::read(&case.deck_path)?.params;
            assert_eq!((params[0].value, params[1].value), (expected, 17.));
        }
        fs::remove_dir_all(root)
    }

    #[test]
    fn summary_export_updates_only_sweep_csv() -> io::Result<()> {
        let root = solver::run_directory(&env::temp_dir())?;
        write_summary(&root, "case,status,param_x\r\n1,failed,2\r\n")?;
        let csv = "case,status,param_x\r\n1,success,2\r\n";
        write_summary(&root, csv)?;
        assert_eq!(fs::read_to_string(root.join(SUMMARY))?, csv);
        fs::write(root.join(SUMMARY), "keep")?;
        assert!(write_summary(&root, csv).is_err());
        assert_eq!(fs::read_to_string(root.join(SUMMARY))?, "keep");
        fs::remove_dir_all(root)
    }
}
