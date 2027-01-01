//! Reader for the raw little-endian UInt64-prefixed blocks in src/io/vtu_writer.hpp.
//! Points already contain X0 + u, including the translated Y datum.
use serde::Serialize;
use std::{
    collections::{HashMap, HashSet},
    fs::File,
    io::Read,
};

const MAX_BYTES: u64 = 1024 * 1024 * 1024;
pub(crate) const MAX_FACES: usize = 18_000;
// Limits on serialized geometry, independent of the raw input size. Count a
// quad once, before splitting for the GPU, as in face_count/sampled_count.
const FACE_LIMIT: usize = 250_000;
const VOLUME_LIMIT: usize = 250_000;
const RAW: &[u8] = b"<AppendedData encoding=\"raw\">_";

#[derive(Clone, Copy, Default)]
pub(crate) struct PreviewOptions {
    pub max_faces: Option<usize>,
    pub include_volumes: bool,
}

#[derive(Serialize)]
pub struct Preview {
    point_count: usize,
    cell_count: usize,
    face_count: usize,
    sampled_count: usize,
    points: Vec<[f64; 3]>,
    // Only normalized modes need a second position for client-side oscillation.
    #[serde(skip_serializing_if = "Option::is_none")]
    mode_reference: Option<Vec<[f64; 3]>>,
    faces: Vec<Face>,
    // Only sent for interactive sections. Partial volume connectivity would
    // create artificial holes, so report an explicit surface-only fallback.
    #[serde(skip_serializing_if = "Option::is_none")]
    volumes: Option<Vec<Volume>>,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    volumes_truncated: bool,
    // Full-resolution, unfiltered ranges for VM stress, damage/epsp, and |u|.
    ranges: [[f64; 2]; 3],
}

#[derive(Serialize)]
struct Volume {
    // VTK order, indexing the same points and mode_reference as the surface.
    nodes: Vec<usize>,
    element: u32,
    alive: bool,
    values: [f64; 3],
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    no_tensor: bool,
}

#[derive(Serialize)]
struct Face {
    // Vertices, line segments and triangles. A quad's diagonal is the
    // closing edge of both half-triangles and is omitted when stroking.
    nodes: Vec<usize>,
    half_quad: bool,
    element: u32,
    alive: bool,
    // Interior interface revealed only when dead cells are hidden.
    exposed: bool,
    values: [f64; 3],
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    no_tensor: bool,
}

struct Vtu<'a> {
    header: &'a str,
    blocks: &'a [u8],
}

fn number(tag: &str, attr: &str) -> Result<usize, String> {
    tag.split_once(&format!("{attr}=\""))
        .and_then(|(_, rest)| rest.split('"').next())
        .and_then(|value| value.parse().ok())
        .ok_or_else(|| format!("Invalid VTU {attr}"))
}

struct Array<'a> {
    data: &'a [u8],
    width: usize,
}

impl Array<'_> {
    // All arrays are length checked against Piece counts before traversal.
    fn word<const N: usize>(&self, i: usize) -> [u8; N] {
        self.data[N * i..N * (i + 1)].try_into().unwrap()
    }
    fn index(&self, i: usize) -> u32 {
        u32::from_le_bytes(self.word(i))
    }
    fn real(&self, i: usize) -> f64 {
        if self.width == 8 {
            f64::from_le_bytes(self.word(i))
        } else {
            f32::from_le_bytes(self.word(i)) as f64
        }
    }
    fn xyz(&self, i: usize) -> [f64; 3] {
        [self.real(3 * i), self.real(3 * i + 1), self.real(3 * i + 2)]
    }
}

impl<'a> Vtu<'a> {
    fn open(bytes: &'a [u8]) -> Result<Self, String> {
        let pos = bytes[..bytes.len().min(65536)]
            .windows(RAW.len())
            .position(|w| w == RAW)
            .ok_or("Expected OpenExplicit raw appended VTU")?;
        let header = std::str::from_utf8(&bytes[..pos]).map_err(|e| e.to_string())?;
        if !header.contains("byte_order=\"LittleEndian\"")
            || !header.contains("header_type=\"UInt64\"")
            || header.contains("compressor=")
        {
            return Err("Unsupported VTU encoding".into());
        }
        Ok(Self {
            header,
            blocks: &bytes[pos + RAW.len()..],
        })
    }

    fn array(&self, name: &str, ty: &str, n: usize) -> Result<Array<'a>, String> {
        let key = format!("Name=\"{name}\"");
        let tag = self
            .header
            .lines()
            .find(|s| s.contains(&key) && s.contains("format=\"appended\""))
            .ok_or_else(|| format!("Missing VTU field {name}"))?;
        let width = match (
            ty,
            tag.split_once("type=\"")
                .and_then(|(_, s)| s.split('"').next()),
        ) {
            ("real" | "Float64", Some("Float64")) => 8,
            ("real", Some("Float32")) | ("Int32", Some("Int32")) => 4,
            ("UInt8", Some("UInt8")) => 1,
            _ => return Err(format!("Invalid type for {name}")),
        };
        let block = self
            .blocks
            .get(number(tag, "offset")?..)
            .filter(|s| s.len() >= 8)
            .ok_or("Invalid VTU offset")?;
        let len = u64::from_le_bytes(block[..8].try_into().unwrap());
        if len > (block.len() - 8) as u64 || n.checked_mul(width) != Some(len as usize) {
            return Err(format!("Invalid VTU length for {name}"));
        }
        Ok(Array {
            data: &block[8..8 + len as usize],
            width,
        })
    }
}

fn topology(kind: u8) -> Result<(usize, &'static [&'static [usize]]), String> {
    Ok(match kind {
        1 => (1, &[&[0]]),
        3 => (2, &[&[0, 1]]),
        5 => (3, &[&[0, 1, 2]]),
        9 => (4, &[&[0, 1, 2, 3]]),
        10 => (4, &[&[0, 2, 1], &[0, 1, 3], &[1, 2, 3], &[2, 0, 3]]),
        12 => (
            8,
            &[
                &[0, 1, 2, 3],
                &[4, 5, 6, 7],
                &[0, 1, 5, 4],
                &[1, 2, 6, 5],
                &[2, 3, 7, 6],
                &[3, 0, 4, 7],
            ],
        ),
        13 => (
            6,
            &[
                &[0, 1, 2],
                &[3, 4, 5],
                &[0, 1, 4, 3],
                &[1, 2, 5, 4],
                &[2, 0, 3, 5],
            ],
        ),
        _ => return Err(format!("Unsupported VTK cell type {kind}")),
    })
}

fn extend(range: &mut [f64; 2], value: f64) -> Result<(), String> {
    if !value.is_finite() {
        return Err("Non-finite field data".into());
    }
    range[0] = range[0].min(value);
    range[1] = range[1].max(value);
    Ok(())
}

fn parse_with_options(
    bytes: &[u8],
    priority_elements: &[u32],
    options: PreviewOptions,
) -> Result<Preview, String> {
    let v = Vtu::open(bytes)?;
    let np = number(v.header, "NumberOfPoints")?;
    let nc = number(v.header, "NumberOfCells")?;
    if np == 0 || nc == 0 || np > bytes.len() / 24 || nc > bytes.len() / 4 {
        return Err("Invalid or empty VTU mesh".into());
    }
    if v.array("deformation_scale", "Float64", 1)?.real(0) != 1.0 {
        return Err("Only true 1× coordinates are supported".into());
    }
    let points = v.array("Points", "Float64", np * 3)?;
    let u = v.array("displacement", "real", np * 3)?;
    let offsets = v.array("offsets", "Int32", nc)?;
    let conn = v.array("connectivity", "Int32", offsets.index(nc - 1) as usize)?;
    let kinds = v.array("types", "UInt8", nc)?.data;
    let alive = v.array("alive", "UInt8", nc)?.data;
    let ids = v.array("element_id", "Int32", nc)?;
    let vm = v.array("von_mises_pa", "real", nc)?;
    let damage = v.array("damage_or_epsp", "real", nc)?;
    let mut start = 0;
    for (i, &kind) in kinds.iter().enumerate() {
        let end = offsets.index(i) as usize;
        if end != start + topology(kind)?.0 || end > conn.data.len() / 4 {
            return Err("Invalid VTU connectivity".into());
        }
        start = end;
    }
    surface(
        Mesh {
            np,
            kinds,
            alive,
            element: &|i| ids.index(i),
            node: &|i, j| {
                conn.index(if i == 0 {
                    j
                } else {
                    offsets.index(i - 1) as usize + j
                })
            },
            point: &|i| points.xyz(i),
            magnitude: &|i| {
                let [x, y, z] = u.xyz(i);
                (x * x + y * y + z * z).sqrt()
            },
            scalars: &|i| Some([vm.real(i), damage.real(i)]),
            mode_reference: None,
        },
        priority_elements,
        options,
    )
}

// Borrow either raw VTU arrays or one decoded d3plot state. Both readers
// use the same topology, interface visibility, sampling and full-field ranges.
pub(crate) struct Mesh<'a> {
    pub np: usize,
    pub kinds: &'a [u8],
    pub alive: &'a [u8],
    pub element: &'a dyn Fn(usize) -> u32,
    pub node: &'a dyn Fn(usize, usize) -> u32,
    pub point: &'a dyn Fn(usize) -> [f64; 3],
    pub magnitude: &'a dyn Fn(usize) -> f64,
    pub scalars: &'a dyn Fn(usize) -> Option<[f64; 2]>,
    pub mode_reference: Option<&'a [[f64; 3]]>,
}

pub(crate) fn surface(
    mesh: Mesh<'_>,
    priority_elements: &[u32],
    options: PreviewOptions,
) -> Result<Preview, String> {
    let max_faces = options.max_faces.unwrap_or(MAX_FACES).clamp(1, FACE_LIMIT);
    let Mesh {
        np,
        kinds,
        alive,
        element,
        node,
        point,
        magnitude,
        scalars,
        mode_reference,
    } = mesh;
    let nc = kinds.len();
    if nc == 0 || alive.len() != nc || mode_reference.is_some_and(|r| r.len() != np) {
        return Err("Invalid preview dimensions".into());
    }
    let mut ranges = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for i in 0..np {
        if !point(i).iter().all(|p| p.is_finite()) {
            return Err("Non-finite point".into());
        }
        extend(&mut ranges[2], magnitude(i))?;
    }
    // Sort compact node keys for volume faces only. Shells and lines are
    // independent cells even when coincident with a solid boundary.
    let volume_faces = kinds.iter().try_fold(0usize, |sum, &kind| {
        topology(kind).map(|(_, faces)| sum + if kind >= 10 { faces.len() } else { 0 })
    })?;
    let mut volumes = Vec::new();
    volumes
        .try_reserve_exact(volume_faces)
        .map_err(|e| e.to_string())?;
    let priority: HashSet<_> = priority_elements.iter().copied().collect();
    let mut pinned = Vec::new();
    let mut surface = Vec::new();
    let mut solid_count = 0;
    for (i, &kind) in kinds.iter().enumerate() {
        let (size, faces) = topology(kind)?;
        if (0..size).any(|j| node(i, j) as usize >= np) {
            return Err("Invalid mesh connectivity".into());
        }
        if let Some([vm, damage]) = scalars(i) {
            extend(&mut ranges[0], vm)?;
            extend(&mut ranges[1], damage)?;
        }
        // Preserve every side of a requested cell even if it is wholly
        // interior. Still use its keys for culling the neighboring faces.
        if priority.contains(&element(i)) {
            pinned.extend((0..faces.len()).map(|j| (i as u32, j as u8, false)));
            if pinned.len() > FACE_LIMIT {
                return Err("Too many priority element faces for the preview".into());
            }
        }
        if kind < 10 {
            surface.push((i as u32, 0u8, false));
        } else {
            solid_count += 1;
            for (j, face) in faces.iter().enumerate() {
                let mut key = [u32::MAX; 4];
                for (k, &local) in face.iter().enumerate() {
                    key[k] = node(i, local);
                }
                key.sort_unstable();
                volumes.push((key, i as u32, j as u8));
            }
        }
    }
    if !ranges[0][0].is_finite() {
        ranges[0] = [0.; 2];
        ranges[1] = [0.; 2];
    }
    volumes.sort_unstable();
    let mut i = 0;
    while i < volumes.len() {
        let (key, cell, face) = volumes[i];
        if i + 1 < volumes.len() && volumes[i + 1].0 == key {
            let (_, other, side) = volumes[i + 1];
            if (alive[cell as usize] != 0) != (alive[other as usize] != 0) {
                surface.push(if alive[cell as usize] != 0 {
                    (cell, face, true)
                } else {
                    (other, side, true)
                });
            }
            i += 2;
        } else {
            surface.push((cell, face, false));
            i += 1;
        }
    }
    drop(volumes);
    if !pinned.is_empty() {
        surface.retain(|&(i, _, _)| !priority.contains(&element(i as usize)));
    }
    // Even a small caller-supplied sample budget must not split a pinned cell.
    let remaining = surface.len().min(max_faces.saturating_sub(pinned.len()));
    let sampled_count = remaining + pinned.len();
    let mut result = Preview {
        point_count: np,
        cell_count: nc,
        face_count: surface.len() + pinned.len(),
        sampled_count,
        points: vec![],
        mode_reference: mode_reference.map(|_| vec![]),
        faces: Vec::with_capacity(sampled_count),
        volumes: None,
        volumes_truncated: options.include_volumes && solid_count > VOLUME_LIMIT,
        ranges,
    };
    let mut remap = HashMap::new();
    let mut vertices = |c: usize, order: &[usize]| {
        let mut nodes = Vec::with_capacity(order.len());
        let mut displacement = 0.;
        for &local in order {
            let vertex = node(c, local) as usize;
            displacement += magnitude(vertex);
            nodes.push(*remap.entry(vertex).or_insert_with(|| {
                if let (Some(out), Some(reference)) = (&mut result.mode_reference, mode_reference) {
                    out.push(reference[vertex]);
                }
                result.points.push(point(vertex));
                result.points.len() - 1
            }));
        }
        (nodes, displacement / order.len() as f64)
    };
    let samples = (0..remaining).map(|sample| {
        let index = (sample as u64 * surface.len() as u64 / remaining as u64) as usize;
        surface[index]
    });
    for (cell, side, exposed) in samples.chain(pinned) {
        let c = cell as usize;
        let (_, faces) = topology(kinds[c])?;
        let (mut nodes, displacement) = vertices(c, faces[side as usize]);
        let fields = scalars(c);
        let [vm, damage] = fields.unwrap_or_default();
        let values = [vm, damage, displacement];
        let half_quad = nodes.len() == 4;
        let mut emit = |vertices| {
            result.faces.push(Face {
                element: element(c),
                no_tensor: fields.is_none(),
                alive: alive[c] != 0,
                exposed,
                values,
                nodes: vertices,
                half_quad,
            })
        };
        if half_quad {
            emit(vec![nodes[2], nodes[3], nodes[0]]);
            nodes.truncate(3);
        }
        emit(nodes);
    }
    if options.include_volumes && !result.volumes_truncated {
        let mut cells = Vec::with_capacity(solid_count);
        for (c, &kind) in kinds.iter().enumerate().filter(|&(_, k)| *k >= 10) {
            let (size, _) = topology(kind)?;
            let (nodes, mean) = vertices(c, &[0, 1, 2, 3, 4, 5, 6, 7][..size]);
            let fields = scalars(c);
            let [vm, damage] = fields.unwrap_or_default();
            cells.push(Volume {
                nodes,
                element: element(c),
                alive: alive[c] != 0,
                values: [vm, damage, mean],
                no_tensor: fields.is_none(),
            });
        }
        result.volumes = Some(cells);
    }
    Ok(result)
}

#[cfg(test)]
pub async fn read_vtu_preview(
    path: String,
    priority_elements: Option<Vec<u32>>,
) -> Result<Preview, String> {
    read_vtu_preview_with_options(path, priority_elements, None, None).await
}

#[tauri::command(rename = "read_vtu_preview")]
pub async fn read_vtu_preview_with_options(
    path: String,
    priority_elements: Option<Vec<u32>>,
    max_faces: Option<usize>,
    include_volumes: Option<bool>,
) -> Result<Preview, String> {
    // Switching frames rapidly must not load several large arrays at once.
    static PREVIEWS: tokio::sync::Semaphore = tokio::sync::Semaphore::const_new(1);
    let _permit = PREVIEWS.acquire().await.map_err(|e| e.to_string())?;
    tauri::async_runtime::spawn_blocking(move || {
        let file = File::open(path).map_err(|e| e.to_string())?;
        let len = file.metadata().map_err(|e| e.to_string())?.len();
        if len > MAX_BYTES {
            return Err("Preview limit is 1 GiB. Open this frame in ParaView.".into());
        }
        let mut bytes = Vec::with_capacity(len as usize);
        file.take(len)
            .read_to_end(&mut bytes)
            .map_err(|e| e.to_string())?;
        parse_with_options(
            &bytes,
            &priority_elements.unwrap_or_default(),
            PreviewOptions {
                max_faces,
                include_volumes: include_volumes.unwrap_or_default(),
            },
        )
    })
    .await
    .map_err(|e| e.to_string())?
}

#[cfg(test)]
mod tests {
    use super::*;
    // openexplicit --deck examples/m9_impact.k --steps 120 --vtu m9_impact_120.vtu
    const IMPACT: &[u8] = include_bytes!("../tests/fixtures/m9_impact_120.vtu");
    fn parse(bytes: &[u8], priority_elements: &[u32], max_faces: usize) -> Result<Preview, String> {
        parse_with_options(
            bytes,
            priority_elements,
            PreviewOptions {
                max_faces: Some(max_faces),
                ..Default::default()
            },
        )
    }
    #[test]
    fn mixed_impact_true_coordinates_and_full_ranges() {
        let p = parse(IMPACT, &[], MAX_FACES).unwrap();
        assert_eq!((p.point_count, p.cell_count), (21, 8));
        assert_eq!(p.face_count, 3 * 6 + 4 + 3 + 1 - 2);
        assert_eq!(p.faces.iter().filter(|f| f.half_quad).count(), 34);
        assert!(p.faces.iter().all(|f| (1..=3).contains(&f.nodes.len())));
        assert_eq!(p.ranges[0], [0., 33342699.30302945]);
        assert_eq!(p.ranges[1], [0., 0.]);
        assert!(p.points.contains(&[
            -1.3088359912849288e-7,
            -3.9422616377030114e-7,
            0.019999723383661648
        ]));
    }
    #[test]
    fn erosion_reveals_an_interior_face() {
        let mut data = IMPACT.to_vec();
        let v = Vtu::open(&data).unwrap();
        let mask = v.array("alive", "UInt8", 8).unwrap();
        let offset = mask.data.as_ptr() as usize - data.as_ptr() as usize;
        data[offset + 7] = 0;
        let p = parse(&data, &[], MAX_FACES).unwrap();
        assert_eq!(p.faces.iter().filter(|f| f.exposed && f.alive).count(), 2);
        assert_eq!(p.faces.iter().filter(|f| !f.alive).count(), 10);
    }
    #[test]
    fn priority_elements_survive_sampling_and_shared_faces() {
        // EIDs 2 and 3 share one face, 60 is a line and 50 a shell.
        // Exercise the same sampling path as the 18,000-face limit at a
        // budget just large enough for those four elements.
        let p = parse(IMPACT, &[2, 3, 60, 50, 3], 14).unwrap();
        assert_eq!(p.sampled_count, 14);
        assert!(p.face_count > p.sampled_count);
        for (eid, primitives) in [(2, 12), (3, 12), (60, 1), (50, 2)] {
            assert_eq!(
                p.faces.iter().filter(|f| f.element == eid).count(),
                primitives
            );
        }
        let p = parse(IMPACT, &[2], 10).unwrap();
        assert_eq!(p.sampled_count, 10);
        assert_eq!(p.faces.iter().filter(|f| f.element == 2).count(), 12);
        assert!(p.faces.iter().any(|f| f.element != 2));
    }

    #[test]
    fn gpu_budget_increases_capacity_without_changing_extrema() {
        const N: usize = 150_001;
        let kinds = vec![1; N];
        let alive = vec![1; N];
        let read = |max_faces| {
            surface(
                Mesh {
                    np: N,
                    kinds: &kinds,
                    alive: &alive,
                    element: &|i| i as u32 + 1,
                    node: &|i, _| i as u32,
                    point: &|i| [i as f64, 0., 0.],
                    magnitude: &|i| i as f64,
                    scalars: &|i| Some([i as f64, -(i as f64)]),
                    mode_reference: None,
                },
                &[],
                PreviewOptions {
                    max_faces,
                    ..Default::default()
                },
            )
            .unwrap()
        };
        let default = read(None);
        let gpu = read(Some(150_000));
        assert_eq!(default.sampled_count, 18_000);
        assert_eq!(gpu.sampled_count, 150_000);
        assert_eq!(gpu.face_count, N);
        assert!(gpu.faces.iter().all(|face| face.element < N as u32));
        assert_eq!(gpu.ranges, default.ranges);
        assert_eq!(
            gpu.ranges,
            [[0., 150_000.], [-150_000., 0.], [0., 150_000.]]
        );
    }

    #[test]
    fn large_hex_grid_keeps_eroded_interfaces_and_buried_quality_cell() {
        const NX: usize = 100;
        const NY: usize = 100;
        const NZ: usize = 11;
        const NC: usize = NX * NY * NZ;
        const NP: usize = (NX + 1) * (NY + 1) * (NZ + 1);
        const ROW: usize = NX + 1;
        const SLAB: usize = ROW * (NY + 1);
        const VOID: usize = 5 * NX * NY + 50 * NX + 50;
        const PIN: u32 = VOID as u32 + 10;
        let mut alive = vec![1; NC];
        alive[VOID] = 0;
        let p = surface(
            Mesh {
                np: NP,
                kinds: &vec![12; NC],
                alive: &alive,
                element: &|i| i as u32 + 1,
                node: &|i, j| {
                    let base = i % NX + (i / NX % NY) * ROW + (i / (NX * NY)) * SLAB;
                    (base + [0, 1, ROW + 1, ROW][j % 4] + j / 4 * SLAB) as u32
                },
                point: &|i| {
                    [
                        (i % ROW) as f64,
                        (i / ROW % (NY + 1)) as f64,
                        (i / SLAB) as f64,
                    ]
                },
                magnitude: &|_| 0.,
                scalars: &|i| Some([1., f64::from(i == VOID)]),
                mode_reference: None,
            },
            &[PIN],
            PreviewOptions {
                max_faces: Some(150_000),
                include_volumes: true,
            },
        )
        .unwrap();
        assert_eq!(p.face_count, 2 * (NX * NY + NX * NZ + NY * NZ) + 6 + 6);
        assert_eq!(p.sampled_count, p.face_count);
        assert_eq!(p.faces.iter().filter(|f| f.exposed).count(), 12);
        assert_eq!(p.faces.iter().filter(|f| f.element == PIN).count(), 12);
        assert_eq!(p.ranges[1], [0., 1.]);
        assert_eq!(p.points.len(), NP);
        let cells = p.volumes.unwrap();
        assert_eq!(cells.len(), NC);
        assert!(!cells[VOID].alive);
    }

    #[test]
    fn vtu_sections_share_points_and_preserve_priority_beyond_budget() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/m9_impact_120.vtu"
        );
        let p = tauri::async_runtime::block_on(read_vtu_preview_with_options(
            path.into(),
            Some(vec![2]),
            Some(1),
            Some(true),
        ))
        .unwrap();
        assert_eq!(p.sampled_count, 6);
        assert_eq!(p.faces.len(), 12);
        assert!(p.faces.iter().all(|f| f.element == 2));
        let full = parse(IMPACT, &[], MAX_FACES).unwrap();
        assert_eq!(p.ranges, full.ranges);
        assert!(full.volumes.is_none() && !p.volumes_truncated);
        let cells = p.volumes.unwrap();
        assert_eq!(cells.len(), 4);
        assert_eq!(p.points.len(), 21);
        assert_eq!(cells.iter().map(|c| c.nodes.len()).sum::<usize>(), 28);
        let target = cells.iter().find(|c| c.element == 2).unwrap();
        for f in &p.faces {
            assert!(f.nodes.iter().all(|n| target.nodes.contains(n)));
            assert_eq!(f.values[..2], target.values[..2]);
        }
    }

    #[test]
    fn fp32_sidecar_fields_use_double_precision_points() -> Result<(), String> {
        let Some(cli) = std::env::var_os("OPENEXPLICIT_TEST_CLI") else {
            return Ok(());
        };
        let temp =
            crate::solver::run_directory(&std::env::temp_dir()).map_err(|e| e.to_string())?;
        let path = temp.join("bar.vtu");
        let output = crate::solver::command(cli)
            .args([
                "--mesh",
                "custom",
                "--nx",
                "1",
                "--ny",
                "2",
                "--nz",
                "1",
                "--prec",
                "fp32",
                "--steps",
                "20",
                "--y-offset",
                "100000",
                "--vtu",
            ])
            .arg(&path)
            .output()
            .map_err(|e| e.to_string())?;
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let bytes = std::fs::read(&path).map_err(|e| e.to_string())?;
        std::fs::remove_dir_all(&temp).map_err(|e| e.to_string())?;
        let preview = parse(&bytes, &[], MAX_FACES)?;
        assert_eq!(
            (preview.cell_count, preview.point_count, preview.face_count),
            (2, 12, 10)
        );
        assert!(preview.points.iter().all(|p| p[1] >= 99999.));
        assert!(preview.ranges[0][1] > 0. && preview.ranges[2][1] > 0.);
        Ok(())
    }

    #[test]
    fn invalid_input_is_an_error() {
        for n in [0, 128, IMPACT.len() / 2, IMPACT.len() - 70] {
            assert!(parse(&IMPACT[..n], &[], MAX_FACES).is_err());
        }
    }
}
