//! OpenExplicit CSV and LS-DYNA ASCII histories. Keep entity, side and domain
//! separate so, for example, opposing contact forces never share a time series.
use serde::Serialize;
use std::{collections::BTreeMap, fs, io};
use tauri_plugin_dialog::DialogExt;

type Row = Vec<Option<f64>>;

#[derive(Serialize, Default)]
pub struct CurveTable {
    time_column: String,
    id_column: String,
    columns: Vec<String>,
    // Rows are [time, y0, y1, ...]. Missing results stay null, never zero.
    groups: BTreeMap<String, Vec<Row>>,
}

fn number(text: &str) -> Result<f64, String> {
    let s = text.trim();
    let value = if s.contains(['d', 'D']) {
        s.replace(['d', 'D'], "e").parse()
    } else {
        s.parse()
    };
    value
        .ok()
        .filter(|n: &f64| n.is_finite())
        .ok_or_else(|| format!("Invalid history value: {s}"))
}

fn fields(line: &str, delimiter: char) -> Result<Vec<String>, String> {
    let mut cells = Vec::new();
    let mut token = String::new();
    let mut quoted = false;
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.next() {
        if ch == '"' {
            if quoted && chars.peek() == Some(&'"') {
                chars.next();
                token.push('"');
            } else {
                quoted = !quoted;
            }
        } else if ch == delimiter && !quoted {
            cells.push(token.trim().to_owned());
            token.clear();
        } else {
            token.push(ch);
        }
    }
    if quoted {
        return Err("Unterminated quoted field".into());
    }
    cells.push(token.trim().to_owned());
    Ok(cells)
}

fn key(name: &str) -> String {
    name.chars()
        .filter(char::is_ascii_alphanumeric)
        .collect::<String>()
        .to_ascii_lowercase()
}

fn delimited(text: &str) -> Result<CurveTable, String> {
    let mut lines = text
        .lines()
        .enumerate()
        .filter(|(_, s)| {
            let s = s.trim();
            !s.is_empty() && !s.starts_with(['#', '$'])
        })
        .peekable();
    let first = lines.peek().ok_or("Empty history file")?.1;
    let delimiter = if first.contains('\t') {
        '\t'
    } else if first.contains(';') {
        ';'
    } else {
        ','
    };
    let mut header = fields(first, delimiter)?;
    if header.iter().all(|s| number(s).is_ok()) {
        header = (0..header.len())
            .map(|i| {
                if i == 0 {
                    "time".into()
                } else {
                    format!("y{i}")
                }
            })
            .collect();
    } else {
        lines.next();
    }
    const TIME: &[&str] = &[
        "time",
        "t",
        "ts",
        "times",
        "timesec",
        "timeseconds",
        "timems",
        "timeus",
        "tms",
        "tus",
        "timestamp",
    ];
    const ENTITY: &[&str] = &[
        "id",
        "nid",
        "nodeid",
        "node",
        "eid",
        "elementid",
        "element",
        "pid",
        "partid",
        "part",
        "rigidpid",
        "secid",
        "sectionid",
        "setid",
        "contactid",
        "object",
        "objectid",
        "entity",
        "entityid",
        "side",
        "domain",
    ];
    let time = header
        .iter()
        .position(|s| TIME.contains(&key(s).as_str()))
        .unwrap_or(0);
    let ids: Vec<_> = (0..header.len())
        .filter(|&i| {
            i != time
                && (header[i].to_ascii_lowercase().ends_with("_id")
                    || ENTITY.contains(&key(&header[i]).as_str()))
        })
        .collect();
    let ys: Vec<_> = (0..header.len())
        .filter(|&i| i != time && !ids.contains(&i))
        .collect();
    if ys.is_empty() {
        return Err("Expected a time column and at least one result".into());
    }
    let mut table = CurveTable {
        time_column: header[time].clone(),
        id_column: ids
            .iter()
            .map(|&i| header[i].as_str())
            .collect::<Vec<_>>()
            .join(" / "),
        columns: ys.iter().map(|&i| header[i].clone()).collect(),
        ..CurveTable::default()
    };
    for (index, line) in lines {
        let data = fields(line, delimiter)?;
        if data.len() != header.len() {
            return Err(format!("Unexpected column count at line {}", index + 1));
        }
        let id = ids
            .iter()
            .map(|&i| data[i].as_str())
            .collect::<Vec<_>>()
            .join(" / ");
        let mut row = Vec::with_capacity(ys.len() + 1);
        row.push(Some(number(&data[time])?));
        for &i in &ys {
            row.push(if data[i].is_empty() {
                None
            } else {
                Some(number(&data[i])?)
            });
        }
        table.groups.entry(id).or_default().push(row);
    }
    Ok(table)
}

fn global(text: &str) -> Result<CurveTable, String> {
    let mut table = CurveTable {
        time_column: "time".into(),
        ..CurveTable::default()
    };
    let mut rows = Vec::<Row>::new();
    for line in text.lines() {
        let line = line.trim_end();
        let Some((name, tail)) = line
            .rsplit_once(char::is_whitespace)
            .filter(|(name, _)| name.trim_end().ends_with(['.', '=']))
            .or_else(|| {
                line.split_once("..")
                    .map(|(name, tail)| (name, tail.trim_start_matches('.')))
            })
            .or_else(|| line.split_once('='))
        else {
            continue;
        };
        let label = name
            .trim_end()
            .trim_end_matches(['.', '='])
            .split_whitespace()
            .collect::<Vec<_>>()
            .join("_")
            .to_ascii_lowercase();
        let value = tail.trim();
        if label == "time" {
            rows.push(vec![Some(number(value)?)]);
        } else if let Some(row) = rows.last_mut() {
            let Ok(result) = number(value) else { continue };
            let index = table
                .columns
                .iter()
                .position(|c| c == &label)
                .unwrap_or_else(|| {
                    table.columns.push(label);
                    table.columns.len() - 1
                });
            if row.len() < index + 2 {
                row.resize(index + 2, None);
            }
            row[index + 1] = Some(result);
        }
    }
    for row in &mut rows {
        row.resize(table.columns.len() + 1, None);
    }
    if !rows.is_empty() {
        table.groups.insert(String::new(), rows);
    }
    Ok(table)
}

// A negative F12.5 field can touch the preceding exponent in NODOUT.
fn numbers(line: &str) -> Result<Vec<f64>, String> {
    let mut values = Vec::new();
    for token in line.split_whitespace() {
        let mut start = 0;
        for (i, ch) in token.char_indices() {
            if i > 0
                && matches!(ch, '-' | '+')
                && !matches!(token.as_bytes()[i - 1], b'd' | b'e' | b'D' | b'E')
            {
                values.push(number(&token[start..i])?);
                start = i;
            }
        }
        values.push(number(&token[start..])?);
    }
    Ok(values)
}

impl CurveTable {
    fn ascii(id: &str, variables: &[&str]) -> Self {
        Self {
            time_column: "time".into(),
            id_column: id.into(),
            columns: variables
                .iter()
                .flat_map(|name| ["x", "y", "z"].map(|axis| format!("{axis}_{name}")))
                .collect(),
            groups: BTreeMap::new(),
        }
    }

    // SPCFORC and NODOUT print one block for forces/translations and
    // a second one for moments/rotations for the same node and time.
    fn write_block(
        &mut self,
        id: String,
        time: f64,
        offset: usize,
        values: &[f64],
    ) -> Result<(), String> {
        if values.is_empty() || offset + values.len() > self.columns.len() {
            return Err("Unexpected ASCII result width".into());
        }
        let rows = self.groups.entry(id).or_default();
        if rows.last().is_none_or(|row| row[0] != Some(time)) {
            let mut row = vec![None; self.columns.len() + 1];
            row[0] = Some(time);
            rows.push(row);
        }
        let row = rows.last_mut().unwrap();
        for (i, &value) in values.iter().enumerate() {
            if row[1 + offset + i].replace(value).is_some() {
                return Err(format!("Duplicate entity and result at time {time}"));
            }
        }
        Ok(())
    }
}

fn after_time(s: &str) -> Result<f64, String> {
    number(
        s.trim_start_matches([' ', '='])
            .split([' ', ')', '\t'])
            .next()
            .unwrap_or_default(),
    )
}

fn nodal(text: &str) -> Result<CurveTable, String> {
    let mut table = CurveTable::ascii(
        "node",
        &[
            "displacement",
            "velocity",
            "acceleration",
            "coordinate",
            "rotation",
            "rot_velocity",
            "rot_acceleration",
        ],
    );
    let mut time = None;
    let mut rotation = false;
    for line in text.lines() {
        let line = line.trim().to_ascii_lowercase();
        if let Some((_, tail)) = line.split_once("at time ") {
            time = Some(after_time(tail)?);
        } else if line.starts_with("nodal point") {
            rotation = line.contains("x-rot");
        } else if let Some(t) = time {
            let Some((node, tail)) = line.split_once(char::is_whitespace) else {
                continue;
            };
            if node.parse::<u64>().is_err() {
                continue;
            }
            let values = numbers(tail)?;
            if !(values.len() == 9 || (!rotation && values.len() == 12)) {
                return Err(format!("Invalid NODOUT row for node {node}"));
            }
            table.write_block(node.into(), t, if rotation { 12 } else { 0 }, &values)?;
        }
    }
    Ok(table)
}

fn supports(text: &str) -> Result<CurveTable, String> {
    let mut table = CurveTable::ascii("node", &["force", "moment"]);
    let mut time = None;
    for line in text.lines() {
        let line = line.trim().to_ascii_lowercase();
        if let Some((_, tail)) = line.split_once("output at time") {
            time = Some(after_time(tail)?);
        } else if let Some(t) = time {
            let (id, tail) = if line.starts_with("node") {
                let (_, tail) = line.split_once('=').ok_or("Missing SPCFORC node")?;
                let node = tail.split_whitespace().next().ok_or("Missing SPCFORC ID")?;
                (node, tail)
            } else if line.contains("resultants") {
                ("resultant", line.as_str())
            } else {
                continue;
            };
            let (_, xyz) = tail.split_once('=').ok_or("Missing SPCFORC vector")?;
            let values = numbers(xyz.split("setid").next().unwrap())?;
            if values.len() != 3 {
                return Err("Invalid SPCFORC vector".into());
            }
            table.write_block(
                id.into(),
                t,
                if line.contains("moment") { 3 } else { 0 },
                &values,
            )?;
        }
    }
    Ok(table)
}

fn contacts(text: &str) -> Result<CurveTable, String> {
    let mut table = CurveTable::ascii("contact_id / side", &["force"]);
    for line in text.lines() {
        let line = line.trim().to_ascii_lowercase();
        let mut fields = line.split_whitespace().filter(|&s| s != "=");
        let Some(side @ ("master" | "slave")) = fields.next() else {
            continue;
        };
        let id = fields.next().ok_or("Missing RCFORC ID")?;
        let mut value = |key| {
            if fields.next() != Some(key) {
                return Err(format!("Missing RCFORC {key}"));
            }
            number(fields.next().ok_or("Missing RCFORC value")?)
        };
        let time = value("time")?;
        let force = [value("x")?, value("y")?, value("z")?];
        table.write_block(format!("{id} / {side}"), time, 0, &force)?;
    }
    Ok(table)
}

fn parse(text: &str) -> Result<CurveTable, String> {
    let text = text.trim_start_matches('\u{feff}');
    // A NODOUT or RCFORC legend may list thousands of IDs before the first sample.
    let mut reader: fn(&str) -> Result<CurveTable, String> = delimited;
    for line in text.lines() {
        let s = line.trim().to_ascii_lowercase();
        if s.starts_with("time..")
            || s.starts_with("time =")
            || s.starts_with("time=")
            || s.starts_with("time ..")
            || s.starts_with("kinetic energy..")
        {
            reader = global;
            break;
        }
        if s.starts_with("nodal point") || s.starts_with("n o d a l   p r i n t") {
            reader = nodal;
            break;
        }
        if s.starts_with("output at time") || s.starts_with("single point constraint forces") {
            reader = supports;
            break;
        }
        if s.contains(" time ") && (s.starts_with("slave ") || s.starts_with("master ")) {
            reader = contacts;
            break;
        }
    }
    let table = reader(text)?;
    if table.columns.is_empty() || table.groups.is_empty() {
        return Err("No history samples found".into());
    }
    Ok(table)
}

#[tauri::command]
pub async fn read_curve_file(path: String) -> Result<CurveTable, String> {
    crate::blocking(move || {
        let text = fs::read_to_string(crate::solver::input(path)?)?;
        parse(&text).map_err(io::Error::other)
    })
    .await
}

#[tauri::command]
pub async fn export_curve(
    app: tauri::AppHandle,
    format: String,
    content: String,
) -> Result<Option<String>, String> {
    crate::blocking(move || {
        if !matches!(format.as_str(), "csv" | "svg") {
            return Err(io::Error::other("Unsupported curve export format"));
        }
        let choice = app
            .dialog()
            .file()
            .set_file_name(format!("comparison.{format}"))
            .add_filter(format.to_uppercase(), &[&format])
            .blocking_save_file();
        let Some(file) = choice else { return Ok(None) };
        let path = file.into_path().map_err(io::Error::other)?;
        fs::write(&path, content)?;
        Ok(Some(path.to_string_lossy().into_owned()))
    })
    .await
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn histories_group_by_id_and_category() {
        let csv = parse("step,time_s,contact_id,side,fx_n\n0,1e-6,19,slave,4\n0,1e-6,19,master,-4")
            .unwrap();
        assert_eq!(csv.columns, ["step", "fx_n"]);
        assert_eq!(
            csv.groups["19 / slave"][0],
            [Some(1e-6), Some(0.), Some(4.)]
        );
        assert_eq!(csv.groups["19 / master"][0][2], Some(-4.));
        let table =
            parse("\u{feff}node ID\tTime (s)\t\"stress, xx\"\n2\t0\t5D+00\n3\t0\t2").unwrap();
        assert_eq!(table.columns, ["stress, xx"]);
        assert_eq!(table.groups["2"][0][1], Some(5.));
        let elements =
            parse("step,time_s,eid,domain,sxx_pa\n0,0,3,solid,2\n0,0,3,shell,-1").unwrap();
        assert_eq!(elements.groups["3 / shell"][0][2], Some(-1.));
        assert_eq!(
            parse("time_s,secid,fy_n\n0,27,7").unwrap().groups["27"][0][1],
            Some(7.)
        );
        assert_eq!(
            parse("step,time_s,mean_temperature_k\n0,0,295")
                .unwrap()
                .groups[""][0][2],
            Some(295.)
        );
        let pore = parse("step,time_s,max_pore_pressure_pa,max_ru\n1,0.5,3,").unwrap();
        assert_eq!(pore.groups[""][0][3], None);
        assert_eq!(parse("0,1\n1,2").unwrap().groups[""].len(), 2);
        for bad in ["", "t,x\n0,NaN", "t,x\n0", "t,x", "t,x\n0,\"2"] {
            assert!(parse(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn ascii_blocks_and_packed_negative_fields() {
        assert_eq!(
            parse("time = .5\ninternal energy = .25").unwrap().groups[""][0],
            [Some(0.5), Some(0.25)]
        );
        let global = parse(" time..... 0\n kinetic energy... 1\n time..... 1e-3\n time step... 1e-5\n kinetic energy... 2\n energy ratio w/o eroded energy. 1").unwrap();
        assert_eq!(global.groups[""][0][2], None);
        assert_eq!(
            global.groups[""][1],
            [Some(1e-3), Some(2.), Some(1e-5), Some(1.)]
        );
        let nodal = parse(" ( at time 1.0D-03 )\n nodal point x-disp\n 5 1.0E+00-2.0E+00 3 4 5 6 7 8 9 10 11 12\n ( at time 1e-3 )\n nodal point x-rot\n 5 4 5 6 7 8 9 10 11 12").unwrap();
        assert_eq!(nodal.groups["5"].len(), 1);
        assert_eq!(nodal.groups["5"][0][2], Some(-2.));
        assert_eq!(nodal.groups["5"][0][13], Some(4.));
        let spc = parse("output at time = 1e-3\n node= 1 local x,y,z forces = 1 2 3 setid= 0\n node= 1 local x,y,z moments = 4 5 6 setid= 0\n moment resultants = 9 10 11").unwrap();
        assert_eq!(spc.groups["1"][0][6], Some(6.));
        assert_eq!(spc.groups["resultant"][0][6], Some(11.));
        let rc = parse("slave 19 time 0 x 5 y 0 z 0\n master 19 time 0 x -5 y 0 z 0").unwrap();
        assert_eq!(rc.groups["19 / master"][0][1], Some(-5.));
    }

    #[test]
    fn solver_ascii_matches_csv() {
        let Ok(cli) = std::env::var("OPENEXPLICIT_TEST_CLI") else {
            return;
        };
        let root = std::env::temp_dir().join(format!("oe-curves-{}", std::process::id()));
        fs::create_dir(&root).unwrap();
        let deck =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/m9_impact.k");
        let run = std::process::Command::new(cli)
            .arg("--deck")
            .arg(deck)
            .args([
                "--backend",
                "cpu",
                "--steps",
                "60",
                "--sample-every",
                "10",
                "--db-dir",
            ])
            .arg(&root)
            .arg("--lsdyna-ascii-dir")
            .arg(&root)
            .output()
            .unwrap();
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        let load = |name: &str| parse(&fs::read_to_string(root.join(name)).unwrap()).unwrap();
        for (name, entity, var, csv_var) in [
            ("glstat", "", "kinetic_energy", "kinetic_energy_j"),
            ("nodout", "9", "z_velocity", "vz_ms"),
            ("rcforc", "19 / slave", "z_force", "fz_n"),
        ] {
            let (ascii, csv) = (load(name), load(&format!("{name}.csv")));
            let find =
                |table: &CurveTable, var| 1 + table.columns.iter().position(|s| s == var).unwrap();
            let (a, b) = (find(&ascii, var), find(&csv, csv_var));
            let (x, y) = (&ascii.groups[entity], &csv.groups[entity]);
            assert_eq!(x.len(), 7);
            assert_eq!(x.len(), y.len());
            for (left, right) in x.iter().zip(y) {
                assert!((left[0].unwrap() - right[0].unwrap()).abs() < 1e-12);
                let expected = right[b].unwrap();
                assert!(
                    (left[a].unwrap() - expected).abs() <= expected.abs() * 5e-6,
                    "{name}"
                );
            }
        }
        assert_eq!(load("spcforc").groups["resultant"].len(), 7);
        assert_eq!(load("spcforc.csv").groups["0"].len(), 7);
        fs::remove_dir_all(root).unwrap();
    }
}
