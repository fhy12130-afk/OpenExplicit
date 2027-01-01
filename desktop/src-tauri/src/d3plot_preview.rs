//! Unpacked little-endian structural families, following src/io/d3plot_reader.hpp.
//! Read the root geometry once. Index only timestamps and seek to one frame per request.
use crate::vtu_preview::{surface, Mesh, Preview, PreviewOptions};
use serde::Serialize;
use std::{
    fs::{self, File},
    io::{self, BufRead, BufReader, Read, Seek, SeekFrom},
    path::{Path, PathBuf},
    sync::Mutex,
    time::SystemTime,
};

type Result<T> = io::Result<T>;
type Point = [f64; 3];
const EOF: f64 = -999999.;

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

struct Input {
    stream: BufReader<File>,
    width: usize,
    words: u64,
}

impl Input {
    fn open(path: &Path, width: usize) -> Result<Self> {
        let file = File::open(path)?;
        let meta = file.metadata()?;
        if !meta.is_file() || meta.len() % width as u64 != 0 {
            return Err(invalid("Invalid file or partial d3plot word"));
        }
        Ok(Self {
            stream: BufReader::new(file),
            width,
            words: meta.len() / width as u64,
        })
    }

    fn seek(&mut self, pos: u64) -> Result<()> {
        if pos > self.words {
            return Err(invalid("Truncated d3plot record"));
        }
        self.stream.seek(SeekFrom::Start(pos * self.width as u64))?;
        Ok(())
    }

    fn bytes<const N: usize>(&mut self) -> Result<[u8; N]> {
        let mut bytes = [0; N];
        self.stream.read_exact(&mut bytes)?;
        Ok(bytes)
    }
    fn int(&mut self) -> Result<i64> {
        Ok(if self.width == 8 {
            i64::from_le_bytes(self.bytes()?)
        } else {
            i32::from_le_bytes(self.bytes()?) as i64
        })
    }
    fn real(&mut self) -> Result<f64> {
        let v = if self.width == 8 {
            f64::from_le_bytes(self.bytes()?)
        } else {
            f32::from_le_bytes(self.bytes()?) as f64
        };
        if !v.is_finite() {
            return Err(invalid("Non-finite d3plot value"));
        }
        Ok(v)
    }
    fn point(&mut self) -> Result<Point> {
        Ok([self.real()?, self.real()?, self.real()?])
    }

    fn header(&mut self) -> Result<(String, [i64; 64])> {
        self.seek(0)?;
        let mut bytes = vec![0; self.width * 10];
        self.stream.read_exact(&mut bytes)?;
        let mut h = [0; 64];
        for word in &mut h[10..] {
            *word = self.int()?;
        }
        if (h[11], h[15], h[17]) != (1, 4, 6) {
            return Err(invalid("Expected SP or DP 3D structural d3plot"));
        }
        Ok((
            String::from_utf8_lossy(&bytes)
                .trim_end_matches([' ', '\0'])
                .to_owned(),
            h,
        ))
    }
}

#[derive(Serialize, Clone)]
pub struct D3plotInfo {
    word_size: usize,
    is_eigen: bool,
    is_arc_length: bool,
    is_buckling: Option<bool>,
    title: String,
    node_count: usize,
    solid_count: usize,
    beam_count: usize,
    shell_count: usize,
    frame_count: usize,
    times: Vec<f64>,
    has_temperature: bool,
    bbox_center: Point,
    bbox_diameter: f64,
}

struct Family {
    root: PathBuf,
    modified: SystemTime,
    info: D3plotInfo,
    h: [i64; 64],
    stride: u64,
    frames: Vec<(usize, u64)>,
    reference: Vec<Point>,
    kinds: Vec<u8>,
    nodes: Vec<[u32; 8]>,
    element_ids: Vec<u32>,
    // Keep the external numbering alongside the one-based material indices.
    node_ids: Vec<i64>,
    part_ids: Vec<i64>,
    materials: Vec<usize>,
}

fn volume(path: &Path, number: usize) -> PathBuf {
    let mut p = path.as_os_str().to_owned();
    if number > 0 {
        p.push(format!("{number:02}"));
    }
    p.into()
}

fn buckling(root: &Path) -> Option<bool> {
    // d3eigv uses the same control words for Hz and load factors. The CLI
    // distinguishes them in its sibling eigout.csv, never by frequency size.
    let file = File::open(root.with_file_name("eigout.csv")).ok()?;
    let line = BufReader::new(file.take(1024)).lines().next()?.ok()?;
    match line.as_str() {
        "mode,eigenvalue" => Some(true),
        s if s.starts_with("mode,eigenvalue,radians,frequency_hz,") => Some(false),
        _ => None,
    }
}

fn arc_length(root: &Path) -> bool {
    // In M19 continuation runs the d3plot clock is cumulative arc length.
    // Ignore large result arrays rather than materializing the entire report.
    #[derive(serde::Deserialize)]
    struct Report {
        arc_length: Option<serde::de::IgnoredAny>,
    }
    File::open(root.with_file_name("summary.json"))
        .ok()
        .and_then(|file| serde_json::from_reader::<_, Report>(BufReader::new(file)).ok())
        .is_some_and(|report| report.arc_length.is_some())
}

impl Family {
    fn open(root: PathBuf) -> Result<Self> {
        let mut input = Input::open(&root, 4)?;
        let modified = input.stream.get_ref().metadata()?.modified()?;
        let (title, h) = input.header().or_else(|_| {
            input = Input::open(&root, 8)?;
            input.header()
        })?;
        if h.iter()
            .enumerate()
            .skip(15)
            .any(|(i, &v)| i != 36 && !(0..=i32::MAX as i64).contains(&v))
            || [37, 40, 47, 48, 49, 50, 54, 55, 57]
                .iter()
                .any(|&i| h[i] != 0)
            || h[20] != 1
            || [19, 21, 22].iter().any(|&i| h[i] > 1)
            || (-10000..0).contains(&h[36])
            || [27, 30, 33].iter().any(|&i| h[i] > 1_000_000)
        {
            return Err(invalid("Unsupported d3plot control words or MDLOPT"));
        }
        // Dimensions above are bounded to i32 and record widths to 10^6.
        let (nn, ns, nb, nq, parts) = (h[16], h[23], h[28], h[31], h[51]);
        let nc = ns + nb + nq;
        let end = 64 + 3 * nn + 9 * ns + 6 * nb + 5 * nq + h[39];
        if nn == 0
            || end as u64 > input.words
            || parts as u64 > input.words
            || 72 * nn + 240 * nc + 8 * parts > 1 << 30
        {
            return Err(invalid(
                "Invalid geometry or decoded mesh exceeds 1 GiB preview budget",
            ));
        }
        let stride = (1
            + h[18]
            + nn * (h[19] + 3 * (1 + h[21] + h[22]))
            + ns * h[27]
            + nb * h[30]
            + nq * h[33]
            + if h[36] < 0 { nc } else { 0 }) as u64;
        let mut reference = Vec::with_capacity(nn as usize);
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for _ in 0..nn {
            let p = input.point()?;
            for j in 0..3 {
                lo[j] = lo[j].min(p[j]);
                hi[j] = hi[j].max(p[j]);
            }
            reference.push(p);
        }
        let bbox_center = std::array::from_fn(|i| lo[i] * 0.5 + hi[i] * 0.5);
        let bbox_diameter = (hi[0] - lo[0]).hypot(hi[1] - lo[1]).hypot(hi[2] - lo[2]);
        if !bbox_diameter.is_finite() {
            return Err(invalid("Invalid bounding box"));
        }
        let is_eigen = root
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .eq_ignore_ascii_case("d3eigv");
        let info = D3plotInfo {
            word_size: input.width,
            title,
            is_eigen,
            is_arc_length: !is_eigen && arc_length(&root),
            is_buckling: if is_eigen { buckling(&root) } else { None },
            node_count: nn as usize,
            solid_count: ns as usize,
            beam_count: nb as usize,
            shell_count: nq as usize,
            frame_count: 0,
            times: vec![],
            has_temperature: h[19] == 1,
            bbox_center,
            bbox_diameter,
        };
        let mut family = Self {
            root,
            modified,
            info,
            stride,
            h,
            frames: vec![],
            reference,
            nodes: vec![],
            kinds: vec![],
            materials: vec![],
            node_ids: vec![],
            element_ids: vec![],
            part_ids: vec![],
        };
        for (count, width) in [(ns, 8), (nb, 5), (nq, 4)] {
            for _ in 0..count {
                let mut row = [0; 8];
                for (j, node) in row.iter_mut().take(width).enumerate() {
                    let index = input.int()?;
                    if width == 5 && j >= 2 {
                        continue;
                    } // guide and reserved beam slots
                    if !(1..=nn).contains(&index) {
                        return Err(invalid("Invalid d3plot node index"));
                    }
                    *node = (index - 1) as u32;
                }
                let material = input.int()?;
                if !(1..=parts).contains(&material) && parts != 0 {
                    return Err(invalid("Invalid part index"));
                }
                family.materials.push(material as usize);
                // Undo the repeated corners in the writer's padded solid/shell rows.
                let kind = match width {
                    5 => 3,
                    4 if row[2] == row[3] => 5,
                    4 => 9,
                    _ if row[3..].iter().all(|&n| n == row[3]) => 10,
                    _ if row[2] == row[3] && row[6] == row[7] => {
                        row.copy_within(4..7, 3);
                        13
                    }
                    _ => 12,
                };
                family.kinds.push(kind);
                family.nodes.push(row);
            }
        }
        family.numbering(&mut input)?;
        family.index(&mut input, 0, end as u64)?;
        for i in 1.. {
            let path = volume(&family.root, i);
            if !path.try_exists()? {
                break;
            }
            let mut next = Input::open(&path, family.info.word_size)?;
            family.index(&mut next, i, 0)?;
        }
        family.info.frame_count = family.frames.len();
        Ok(family)
    }

    fn numbering(&mut self, input: &mut Input) -> Result<()> {
        let h = &self.h;
        let (nn, ns, nb, nq, parts) = (h[16], h[23], h[28], h[31], h[51]);
        let mut arbitrary = false;
        if h[39] != 0 {
            arbitrary = input.int()? < 0;
            for _ in 0..4 {
                input.int()?;
            }
            for count in [nn, ns, nb, nq, 0] {
                if input.int()? != count {
                    return Err(invalid("Inconsistent NARBS counts"));
                }
            }
            let len = nn + ns + nb + nq + if arbitrary { 16 + 3 * parts } else { 10 };
            if h[39] != len && (arbitrary || h[39] != len + 3 * parts) {
                return Err(invalid("Inconsistent NARBS length"));
            }
            if arbitrary {
                for _ in 0..5 {
                    input.int()?;
                }
                if input.int()? != parts {
                    return Err(invalid("Inconsistent NMMAT"));
                }
            }
        }
        for i in 1..=nn {
            self.node_ids
                .push(if h[39] != 0 { input.int()? } else { i });
        }
        for n in [ns, nb, nq] {
            for i in 1..=n {
                let id = if h[39] != 0 { input.int()? } else { i };
                self.element_ids
                    .push(u32::try_from(id).map_err(|_| invalid("EID outside preview range"))?);
            }
        }
        if arbitrary {
            for _ in 0..parts {
                input.int()?;
            }
        } // NORDER
        for i in 1..=parts {
            self.part_ids.push(if arbitrary { input.int()? } else { i }); // NSRMU
        }
        Ok(())
    }

    fn index(&mut self, input: &mut Input, number: usize, mut pos: u64) -> Result<()> {
        while pos < input.words {
            input.seek(pos)?;
            let time = input.real()?;
            if time == EOF {
                return Ok(());
            }
            if self.stride > input.words - pos {
                return Err(invalid("Truncated d3plot state"));
            }
            if self.frames.len() >= 1_000_000 {
                return Err(invalid("Too many preview frames"));
            }
            self.frames.push((number, pos));
            self.info.times.push(time);
            pos += self.stride;
        }
        if number != 0 {
            return Err(invalid("Missing d3plot volume EOF"));
        }
        Ok(())
    }

    #[cfg(test)]
    fn read(&self, index: usize, priority: &[u32], eigen_scale: Option<f64>) -> Result<Preview> {
        self.read_with_options(index, priority, eigen_scale, PreviewOptions::default())
    }

    fn read_with_options(
        &self,
        index: usize,
        priority: &[u32],
        eigen_scale: Option<f64>,
        options: PreviewOptions,
    ) -> Result<Preview> {
        let &(number, pos) = self
            .frames
            .get(index)
            .ok_or_else(|| invalid("Frame index out of range"))?;
        let mut input = Input::open(&volume(&self.root, number), self.info.word_size)?;
        input.seek(pos)?;
        if self.stride > input.words - pos || input.real()? != self.info.times[index] {
            return Err(invalid(
                "State changed or truncated. Refresh the artifact list.",
            ));
        }
        let h = &self.h;
        let nn = self.info.node_count;
        input.seek(pos + 1 + h[18] as u64)?;
        let mut points = Vec::with_capacity(nn);
        let mut magnitude = Vec::with_capacity(nn);
        for p in &self.reference {
            let mut x = input.point()?;
            let u = [x[0] - p[0], x[1] - p[1], x[2] - p[2]];
            magnitude.push(u[0].hypot(u[1]).hypot(u[2]));
            // Only modes admit a visual multiplier. Never reconstruct x on the physical path.
            if self.info.is_eigen {
                let scale = eigen_scale.unwrap_or(0.05 * self.info.bbox_diameter);
                x = std::array::from_fn(|i| p[i] + scale * u[i]);
            }
            points.push(x);
        }
        let mut fields = Vec::with_capacity(self.nodes.len());
        input.seek(pos + 1 + (h[18] + h[16] * (h[19] + 3 * (1 + h[21] + h[22]))) as u64)?;
        for (count, width, tensor) in [
            (h[23], h[27], true),
            (h[28], h[30], false),
            (h[31], h[33], true),
        ] {
            // Beam resultants are forces and moments, not a Cauchy tensor.
            if !tensor || width < 6 {
                input
                    .stream
                    .seek_relative(width * count * input.width as i64)?;
                fields.resize(fields.len() + count as usize, None);
                continue;
            }
            for _ in 0..count {
                let [x, y, z] = input.point()?;
                let [xy, yz, zx] = input.point()?;
                let vm = (0.5 * ((x - y).powi(2) + (y - z).powi(2) + (z - x).powi(2))
                    + 3. * (xy * xy + yz * yz + zx * zx))
                    .sqrt();
                let scalar = if width >= 7 { input.real()? } else { 0. };
                fields.push(Some([vm, scalar]));
                if width > 7 {
                    input
                        .stream
                        .seek_relative((width - 7) * input.width as i64)?;
                }
            }
        }
        let mut alive = vec![1u8; self.nodes.len()];
        if h[36] < 0 {
            // Flags are ordered solid, shell, beam. History is solid, beam, shell.
            let ns = self.info.solid_count;
            let nq = ns + self.info.beam_count;
            for i in (0..ns).chain(nq..alive.len()).chain(ns..nq) {
                alive[i] = u8::from(input.real()? != 0.);
            }
        }
        surface(
            Mesh {
                np: nn,
                kinds: &self.kinds,
                alive: &alive,
                element: &|i| self.element_ids[i],
                node: &|i, j| self.nodes[i][j],
                point: &|i| points[i],
                magnitude: &|i| magnitude[i],
                scalars: &|i| fields[i],
                mode_reference: self.info.is_eigen.then_some(&self.reference),
            },
            priority,
            options,
        )
        .map_err(io::Error::other)
    }
}

// Limit memory to one indexed family and one in-flight preview. An explicit
// inspection always reindexes, including newly flushed frames in a live run.
static CACHE: Mutex<Option<Family>> = Mutex::new(None);

#[tauri::command]
pub async fn inspect_d3plot(path: String) -> crate::Response<D3plotInfo> {
    crate::blocking(move || {
        let mut cache = CACHE.lock().map_err(|_| invalid("Preview lock failed"))?;
        *cache = None;
        let family = Family::open(crate::solver::input(path)?)?;
        let info = family.info.clone();
        *cache = Some(family);
        Ok(info)
    })
    .await
}

#[tauri::command]
pub async fn read_d3plot_frame(
    path: String,
    frame_index: usize,
    priority_elements: Vec<u32>,
    eigen_scale: Option<f64>,
    max_faces: Option<usize>,
    include_volumes: Option<bool>,
) -> crate::Response<Preview> {
    crate::blocking(move || {
        let root = crate::solver::input(path)?;
        let modified = fs::metadata(&root)?.modified()?;
        let options = PreviewOptions {
            max_faces,
            include_volumes: include_volumes.unwrap_or_default(),
        };
        let mut cache = CACHE.lock().map_err(|_| invalid("Preview lock failed"))?;
        if let Some(f) = cache.as_ref() {
            if f.root == root && f.modified == modified && frame_index < f.frames.len() {
                return f.read_with_options(frame_index, &priority_elements, eigen_scale, options);
            }
        }
        *cache = None;
        let family = Family::open(root)?;
        let frame =
            family.read_with_options(frame_index, &priority_elements, eigen_scale, options)?;
        *cache = Some(family);
        Ok(frame)
    })
    .await
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{json, to_value};
    use std::ffi::OsStr;

    struct Scratch(PathBuf);
    impl Scratch {
        fn new() -> Self {
            Self(crate::solver::run_directory(&std::env::temp_dir()).unwrap())
        }
        fn run(&self, cli: &OsStr, deck: &str, args: &[&str]) {
            let example = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../examples")
                .join(deck);
            let result = crate::solver::command(cli)
                .current_dir(&self.0)
                .arg("--deck")
                .arg(example)
                .args(["--threads", "1"])
                .args(args)
                .output()
                .unwrap();
            assert!(
                result.status.success(),
                "{}",
                String::from_utf8_lossy(&result.stderr)
            );
        }
    }
    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    // Two tetrahedra, one eroded. Include temperature, a sentinel-valued
    // stress, non-unit material flags and a trailing sector of zero padding.
    fn fixture(width: usize, split: bool, path: &Path) {
        let int = |v: i64| v.to_le_bytes()[..width].to_vec();
        let real = |v: f64| {
            if width == 4 {
                (v as f32).to_le_bytes().to_vec()
            } else {
                v.to_le_bytes().to_vec()
            }
        };
        let mut h = [0; 64];
        for (i, v) in [
            (11, 1),
            (15, 4),
            (16, 5),
            (17, 6),
            (19, 1),
            (20, 1),
            (23, 2),
            (27, 7),
            (36, -10003),
            (51, 1),
        ] {
            h[i] = v;
        }
        let mut root: Vec<u8> = h.into_iter().flat_map(int).collect();
        let points = [0., 0., 0., 1., 0., 0., 0., 1., 0., 0., 0., 1., 0., 0., -1.];
        root.extend(points.into_iter().flat_map(real));
        for n in [4, 5] {
            root.extend([1, 2, 3, n, n, n, n, n, 1].into_iter().flat_map(int));
        }
        let mut records = Vec::new();
        for t in [0., 0.25] {
            records.extend(real(t));
            let mut x = points;
            x[0] = t;
            records.extend(x.into_iter().flat_map(real));
            records.extend([300.; 5].into_iter().flat_map(real));
            records.extend(
                [
                    0., 0., 0., 3., 4., 0., 0.125, EOF, EOF, EOF, 0., 0., 0., 0.875, 3., 0., EOF,
                ]
                .into_iter()
                .flat_map(real),
            );
            records.extend(vec![0; width * 64]);
            if split {
                fs::write(volume(path, if t == 0. { 1 } else { 2 }), &records).unwrap();
                records.clear();
            } else if t == 0. {
                records.truncate(records.len() - width * 65);
            }
        }
        root.extend(records);
        if split {
            root.extend(real(EOF));
        }
        fs::write(path, root).unwrap();
    }

    #[test]
    fn sp_dp_root_and_volume_states_erosion_and_normalized_modes() {
        for width in [4, 8] {
            for split in [true, false] {
                let dir = Scratch::new();
                let path = dir.0.join("d3plot");
                fixture(width, split, &path);
                let f = Family::open(path).unwrap();
                assert_eq!(f.info.word_size, width);
                assert_eq!(f.info.frame_count, 2);
                assert_eq!(f.info.times, [0., 0.25]);
                assert!(f.info.has_temperature && !f.info.is_eigen);
                assert!(f.read(2, &[], None).is_err());
                let p = to_value(f.read(1, &[], Some(1e8)).unwrap()).unwrap();
                assert_eq!(p, to_value(f.read(1, &[], None).unwrap()).unwrap());
                assert!(p["points"]
                    .as_array()
                    .unwrap()
                    .contains(&json!([0.25, 0., 0.])));
                assert_eq!(
                    p["ranges"],
                    json!([[0., 75f64.sqrt()], [0.125, 0.875], [0., 0.25]])
                );
                let faces = p["faces"].as_array().unwrap();
                assert_eq!(faces.iter().filter(|a| a["alive"] == false).count(), 3);
                assert_eq!(
                    faces
                        .iter()
                        .filter(|a| a["alive"] == true && a["exposed"] == true)
                        .count(),
                    1
                );
                assert_eq!(
                    to_value(f.read(1, &[2], None).unwrap()).unwrap()["face_count"],
                    8
                );
                let path = dir.0.join("d3eigv");
                fixture(width, split, &path);
                fs::write(dir.0.join("eigout.csv"), "mode,eigenvalue\n1,0\n2,0.25\n").unwrap();
                let modes = Family::open(path).unwrap();
                assert!(modes.info.is_eigen && modes.info.is_buckling == Some(true));
                for (scale, x) in [(Some(-2.), -0.5), (None, 0.25 * 0.05 * 6f64.sqrt())] {
                    let p = to_value(modes.read(1, &[], scale).unwrap()).unwrap();
                    let i = p["mode_reference"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .position(|p| p == &json!([0., 0., 0.]))
                        .unwrap();
                    assert!((p["points"][i][0].as_f64().unwrap() - x).abs() < 1e-14);
                }
            }
        }
    }

    #[test]
    fn section_connectivity_and_modes_do_not_depend_on_surface_sampling() {
        let dir = Scratch::new();
        for name in ["d3plot", "d3eigv"] {
            let root = dir.0.join(name);
            fixture(8, false, &root);
            let read = |limit, include| {
                let p = tauri::async_runtime::block_on(read_d3plot_frame(
                    root.to_string_lossy().into_owned(),
                    1,
                    vec![],
                    Some(2.),
                    limit,
                    include,
                ))
                .unwrap();
                to_value(p).unwrap()
            };
            let p = read(Some(1), Some(true));
            let full = read(None, None);
            assert_eq!(p["sampled_count"], 1);
            assert_eq!(full["sampled_count"], 7);
            assert_eq!(p["ranges"], full["ranges"]);
            assert!(full.get("volumes").is_none());
            assert_eq!(p["volumes"].as_array().unwrap().len(), 2);
            let cell = &p["volumes"][0];
            assert_eq!(cell["values"], json!([75f64.sqrt(), 0.125, 0.0625]));
            assert_eq!(cell["alive"], true);
            assert_eq!(p["volumes"][1]["alive"], false);
            let i = cell["nodes"][0].as_u64().unwrap() as usize;
            assert_eq!(p["points"].as_array().unwrap().len(), 5);
            if name == "d3eigv" {
                assert_eq!(p["mode_reference"].as_array().unwrap().len(), 5);
                assert_eq!(p["mode_reference"][i], json!([0., 0., 0.]));
                assert_eq!(p["points"][i], json!([0.5, 0., 0.]));
            } else {
                assert!(p.get("mode_reference").is_none());
                assert_eq!(p["points"][i], json!([0.25, 0., 0.]));
            }
        }
    }

    #[test]
    fn continuation_and_transient_clocks_are_distinct() {
        let dir = Scratch::new();
        let root = dir.0.join("d3plot");
        let summary = dir.0.join("summary.json");
        if let Some(cli) = std::env::var_os("OPENEXPLICIT_TEST_CLI") {
            dir.run(
                &cli,
                "m19_mises_truss_riks.k",
                &[
                    "--d3plot",
                    "d3plot",
                    "--plot-every",
                    "8",
                    "--json",
                    "summary.json",
                ],
            );
        } else {
            fixture(4, false, &root);
            fs::write(&summary, r#"{"arc_length":{"post_peak_steps":2}}"#).unwrap();
        }
        let family = Family::open(root.clone()).unwrap();
        assert!(family.info.is_arc_length && !family.info.is_eigen);
        assert!(family.info.frame_count > 1);
        assert!(family.read(1, &[], None).is_ok());
        fs::write(summary, r#"{"time_s":0.025}"#).unwrap();
        assert!(!Family::open(root).unwrap().info.is_arc_length);
    }

    #[test]
    fn malformed_headers_connectivity_and_volume_eof_are_rejected() {
        let dir = Scratch::new();
        let root = dir.0.join("d3plot");
        fixture(8, true, &root);
        let data = fs::read(&root).unwrap();
        for (word, value) in [
            (11, 2),
            (15, 3),
            (17, 7),
            (36, -1),
            (39, 10),
            (16, i64::MAX),
            (64 + 15, 6),
        ] {
            let mut corrupt = data.clone();
            corrupt[8 * word..8 * word + 8].copy_from_slice(&value.to_le_bytes());
            fs::write(&root, corrupt).unwrap();
            assert!(Family::open(root.clone()).is_err());
        }
        fs::write(&root, data).unwrap();
        let sibling = volume(&root, 1);
        let data = fs::read(&sibling).unwrap();
        for size in [0, 1, 24, 37 * 8, data.len() - 1] {
            fs::write(&sibling, &data[..size]).unwrap();
            assert!(Family::open(root.clone()).is_err());
        }
    }

    #[test]
    fn real_impact_sp_dp_match_vtu_and_external_ids() {
        let Some(cli) = std::env::var_os("OPENEXPLICIT_TEST_CLI") else {
            return;
        };
        for (prec, width) in [("dp", 8), ("sp", 4)] {
            let dir = Scratch::new();
            dir.run(
                &cli,
                "m9_impact.k",
                &[
                    "--steps",
                    "120",
                    "--d3plot",
                    "d3plot",
                    "--d3plot-prec",
                    prec,
                    "--plot-every",
                    "40",
                    "--d3plot-max-mb",
                    "0.001",
                    "--vtu",
                    "impact.vtu",
                ],
            );
            let f = Family::open(dir.0.join("d3plot")).unwrap();
            assert_eq!(f.info.word_size, width);
            assert_eq!(f.info.frame_count, 4);
            assert_eq!(f.frames[3], (4, 0));
            assert_eq!(f.info.node_count, 21);
            assert_eq!(f.node_ids[20], 101);
            assert_eq!(f.element_ids, [1, 2, 3, 40, 60, 70, 80, 50]);
            assert_eq!(f.part_ids, [1, 2, 4, 5, 6, 7, 8]);
            assert_eq!(f.part_ids[f.materials[3] - 1], 4);
            for (i, t) in f.info.times.iter().enumerate() {
                assert!((t - i as f64 * 4e-6).abs() < 1e-12);
            }
            let p = to_value(f.read(3, &[], Some(250.)).unwrap()).unwrap();
            assert_eq!(p, to_value(f.read(3, &[], None).unwrap()).unwrap());
            let v = tauri::async_runtime::block_on(crate::vtu_preview::read_vtu_preview(
                dir.0.join("impact.vtu").to_string_lossy().into_owned(),
                None,
            ))
            .unwrap();
            let v = to_value(v).unwrap();
            assert_eq!(p["face_count"], v["face_count"]);
            for xyz in v["points"].as_array().unwrap() {
                let expected = xyz
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| {
                        let x = v.as_f64().unwrap();
                        if width == 4 {
                            f64::from(x as f32)
                        } else {
                            x
                        }
                    })
                    .collect::<Vec<_>>();
                assert!(p["points"].as_array().unwrap().contains(&json!(expected)));
            }
            let vm = p["ranges"][0][1].as_f64().unwrap();
            assert!((vm / v["ranges"][0][1].as_f64().unwrap() - 1.).abs() < 1e-6);
            assert!((vm - 33342699.30302945).abs() < 5.);
            assert!(p["faces"]
                .as_array()
                .unwrap()
                .iter()
                .any(|face| face["element"] == 60 && face["no_tensor"] == true));
        }
    }

    #[test]
    fn real_modal_frequencies_and_shell_erosion() {
        let Some(cli) = std::env::var_os("OPENEXPLICIT_TEST_CLI") else {
            return;
        };
        let dir = Scratch::new();
        dir.run(&cli, "m12_modal.k", &[]);
        let f = Family::open(dir.0.join("d3eigv")).unwrap();
        assert!(f.info.is_eigen && f.info.is_buckling == Some(false));
        assert_eq!(f.info.frame_count, 10);
        assert_eq!(f.info.word_size, 8);
        let csv = fs::read_to_string(dir.0.join("eigout.csv")).unwrap();
        let hz: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|l| l.split(',').nth(3).unwrap().parse().unwrap())
            .collect();
        assert_eq!(f.info.times, hz);
        let p = to_value(f.read(0, &[], Some(0.)).unwrap()).unwrap();
        assert_eq!(p["points"], p["mode_reference"]);
        let p = to_value(f.read(0, &[], None).unwrap()).unwrap();
        assert_ne!(p["points"], p["mode_reference"]);

        dir.run(
            &cli,
            "m14_cfrp_impact.k",
            &[
                "--d3plot",
                "d3plot",
                "--plot-every",
                "200000",
                "--json",
                "summary.json",
            ],
        );
        let f = Family::open(dir.0.join("d3plot")).unwrap();
        assert_eq!(f.info.frame_count, 2);
        let p = to_value(f.read(1, &[], None).unwrap()).unwrap();
        let summary: serde_json::Value =
            serde_json::from_slice(&fs::read(dir.0.join("summary.json")).unwrap()).unwrap();
        let dead = p["faces"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|face| face["alive"] == false)
            .count();
        assert!(dead > 0);
        assert_eq!(dead as u64, 2 * summary["eroded_shells"].as_u64().unwrap());
    }
}
