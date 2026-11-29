//! Minimal ESRI Shapefile reader for polygon layers.
//!
//! Supports shape types Polygon (5), PolygonZ (15) and PolygonM (25); Z/M
//! values are ignored. Null shapes are skipped. Attributes come from the
//! sibling `.dbf` (dBase III) as trimmed strings, decoded as UTF-8 (lossy).
//! The `.prj` WKT, if present, is returned verbatim; no reprojection is done.
//!
//! Ring convention (ESRI): outer rings clockwise, holes counter-clockwise.
//! Rings are returned as stored, with the closing duplicate vertex removed.
//!
//! Binary layout: 100-byte header; then records of an 8-byte big-endian
//! header (number, content length in 16-bit words) and little-endian content:
//! `type i32, bbox 4×f64, numParts i32, numPoints i32, parts[i32], points[2×f64]`.

use std::path::{Path, PathBuf};

use crate::{GeomError, Vec2};

#[derive(Clone, Debug, PartialEq)]
pub struct Footprint {
    /// Record index in the file (0-based).
    pub record: usize,
    /// Rings as stored (see module docs for orientation).
    pub rings: Vec<Vec<Vec2>>,
    /// `.dbf` attributes as `(field, value)`; empty values omitted.
    pub attributes: Vec<(String, String)>,
}

impl Footprint {
    pub fn attribute(&self, name: &str) -> Option<&str> {
        self.attributes.iter().find(|(k, _)| k == name).map(|(_, v)| v.as_str())
    }
}

#[derive(Clone, Debug)]
pub struct ShapefileData {
    pub footprints: Vec<Footprint>,
    /// File bounding box `(min, max)` from the header.
    pub bounds: (Vec2, Vec2),
    /// Projection WKT from `.prj`, if present.
    pub projection: Option<String>,
}

fn io_err(path: &Path, e: impl std::fmt::Display) -> GeomError {
    GeomError::Io { path: path.display().to_string(), message: e.to_string() }
}

fn fmt_err(what: &'static str, message: impl Into<String>) -> GeomError {
    GeomError::Format { what, message: message.into() }
}

fn with_ext(stem: &Path, ext: &str) -> PathBuf {
    stem.with_extension(ext)
}

struct Reader<'a> {
    b: &'a [u8],
}

impl Reader<'_> {
    fn get(&self, at: usize, n: usize) -> Result<&[u8], GeomError> {
        self.b.get(at..at + n).ok_or_else(|| fmt_err("shapefile", format!("truncated at byte {at}")))
    }
    fn i32_be(&self, at: usize) -> Result<i32, GeomError> {
        Ok(i32::from_be_bytes(self.get(at, 4)?.try_into().unwrap()))
    }
    fn i32_le(&self, at: usize) -> Result<i32, GeomError> {
        Ok(i32::from_le_bytes(self.get(at, 4)?.try_into().unwrap()))
    }
    fn f64_le(&self, at: usize) -> Result<f64, GeomError> {
        Ok(f64::from_le_bytes(self.get(at, 8)?.try_into().unwrap()))
    }
}

/// Read `path` (any of `x.shp`, `x.dbf`, or the stem `x`).
pub fn read_shapefile(path: impl AsRef<Path>) -> Result<ShapefileData, GeomError> {
    let stem = path.as_ref();
    let shp_path = with_ext(stem, "shp");
    let bytes = std::fs::read(&shp_path).map_err(|e| io_err(&shp_path, e))?;
    let r = Reader { b: &bytes };
    if r.i32_be(0)? != 9994 {
        return Err(fmt_err("shapefile", "bad file code (not a .shp file)"));
    }
    let file_len = (r.i32_be(24)? as usize) * 2;
    let bounds = (Vec2::new(r.f64_le(36)?, r.f64_le(44)?), Vec2::new(r.f64_le(52)?, r.f64_le(60)?));

    let mut shapes = Vec::new();
    let mut at = 100;
    let end = file_len.min(bytes.len());
    while at + 8 <= end {
        let content_len = (r.i32_be(at + 4)? as usize) * 2;
        let c = at + 8;
        at = c + content_len;
        let ty = r.i32_le(c)?;
        if ty == 0 {
            shapes.push(None);
            continue;
        }
        if !matches!(ty, 5 | 15 | 25) {
            return Err(fmt_err("shapefile", format!("shape type {ty} is not a polygon type")));
        }
        let nparts = r.i32_le(c + 36)?;
        let npts = r.i32_le(c + 40)?;
        if nparts < 1 || npts < 0 {
            return Err(fmt_err("shapefile", format!("record {} has {nparts} parts, {npts} points", shapes.len())));
        }
        let (nparts, npts) = (nparts as usize, npts as usize);
        let parts: Vec<usize> = (0..nparts).map(|k| r.i32_le(c + 44 + 4 * k).map(|v| v as usize)).collect::<Result<_, _>>()?;
        let p0 = c + 44 + 4 * nparts;
        let pts: Vec<Vec2> = (0..npts)
            .map(|k| Ok(Vec2::new(r.f64_le(p0 + 16 * k)?, r.f64_le(p0 + 16 * k + 8)?)))
            .collect::<Result<_, GeomError>>()?;
        let mut rings = Vec::with_capacity(nparts);
        for k in 0..nparts {
            let (s, e) = (parts[k], if k + 1 < nparts { parts[k + 1] } else { npts });
            if s > e || e > npts {
                return Err(fmt_err("shapefile", format!("record {} has bad part offsets", shapes.len())));
            }
            let mut ring = pts[s..e].to_vec();
            if ring.len() > 1 && ring.first() == ring.last() {
                ring.pop();
            }
            rings.push(ring);
        }
        shapes.push(Some(rings));
    }

    let dbf_path = with_ext(stem, "dbf");
    let attrs = if dbf_path.exists() { read_dbf(&dbf_path)? } else { vec![Vec::new(); shapes.len()] };
    if attrs.len() != shapes.len() {
        return Err(fmt_err("shapefile", format!("{} shapes but {} attribute records", shapes.len(), attrs.len())));
    }
    let prj_path = with_ext(stem, "prj");
    let projection = std::fs::read_to_string(&prj_path).ok();
    let footprints = shapes
        .into_iter()
        .zip(attrs)
        .enumerate()
        .filter_map(|(record, (rings, attributes))| rings.map(|rings| Footprint { record, rings, attributes }))
        .collect();
    Ok(ShapefileData { footprints, bounds, projection })
}

/// dBase III table as per-record `(field, value)` lists (deleted records kept
/// so indices match the `.shp`; their values are returned like any other).
fn read_dbf(path: &Path) -> Result<Vec<Vec<(String, String)>>, GeomError> {
    let b = std::fs::read(path).map_err(|e| io_err(path, e))?;
    let get = |at: usize, n: usize| b.get(at..at + n).ok_or_else(|| fmt_err("dbf", format!("truncated at byte {at}")));
    let n = u32::from_le_bytes(get(4, 4)?.try_into().unwrap()) as usize;
    let header = u16::from_le_bytes(get(8, 2)?.try_into().unwrap()) as usize;
    let rec_len = u16::from_le_bytes(get(10, 2)?.try_into().unwrap()) as usize;
    let mut fields = Vec::new();
    let mut o = 32;
    while *get(o, 1)?.first().unwrap() != 0x0D {
        let d = get(o, 32)?;
        let name = String::from_utf8_lossy(&d[..11]).trim_end_matches('\0').to_string();
        fields.push((name, d[16] as usize));
        o += 32;
    }
    (0..n)
        .map(|i| {
            let rec = get(header + i * rec_len, rec_len)?;
            let mut p = 1; // deletion flag
            let mut out = Vec::new();
            for (name, len) in &fields {
                let raw = rec.get(p..p + len).ok_or_else(|| fmt_err("dbf", "field runs past record end"))?;
                p += len;
                let v = String::from_utf8_lossy(raw).trim().to_string();
                if !v.is_empty() {
                    out.push((name.clone(), v));
                }
            }
            Ok(out)
        })
        .collect()
}
