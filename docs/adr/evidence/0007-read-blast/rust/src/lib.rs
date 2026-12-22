//! Prototype for ADR 0007: the BLAST+ pairwise text parser of
//! `rotifer.io.blast` in Rust, exposed to Python with PyO3.
//!
//! Two entry points, to measure how much of the gain needs Rust to own
//! the whole operation rather than only the parsing loop:
//!
//! * `parse_hsps(path)`: only `parse_blast_text`, flattened to one row per
//!   HSP (level 1). The rest of `read_blast` stays in Python.
//! * `read_blast_columns(path, ...)`: the whole default path of
//!   `read_blast` (parse, format, filter, merge redundant HSPs) returning
//!   the final columns (level 2).

use std::collections::HashMap;
use std::sync::LazyLock;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use regex::Regex;

static QUERY: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^Query=\s*(.*)$").unwrap());
static LENGTH: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^Length\s*=\s*(\d+)").unwrap());
static HIT: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^>\s*(\S+)\s*(.*)$").unwrap());
// `_SCORE` of the Python parser is
// `^\s*Score\s*=\s*([\d.e+-]+)\s+bits.*Expect(?:\(\d+\))?\s*=\s*([^,\s]+)`.
// Its greedy `.*` made the regex backtrack on every HSP, so it is split in
// two: the bits part, then the last `Expect` match after it (what `.*` picks).
static SCORE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^\s*Score\s*=\s*([\d.e+-]+)\s+bits").unwrap());
static EXPECT: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"Expect(?:\(\d+\))?\s*=\s*([^,\s]+)").unwrap());
static QUERY_N: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^Query_\d+").unwrap());
static REGION: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^[^/]+/(\d+)-(\d+)$").unwrap());
static ORD_ID: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^gnl\|BL_ORD_ID\|\d+$").unwrap());
static FRACTION: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"\d*\.\d+|\d+e-\d+").unwrap());

// ---------------------------------------------------------------- parsing

#[derive(Default)]
struct Hsp {
    bits: String,
    evalue: String,
    query_start: Option<i64>,
    query_end: Option<i64>,
    hit_start: Option<i64>,
    hit_end: Option<i64>,
}

struct Hit {
    name: String,
    description: String,
    length: Option<i64>,
    hsps: Vec<Hsp>,
}

struct Report {
    query_name: String,
    query_description: String,
    query_length: Option<i64>,
    hits: Vec<Hit>,
}

#[derive(PartialEq)]
enum Reading {
    No,
    Query,
    Hit,
}

fn widen(start: &mut Option<i64>, end: &mut Option<i64>, first: i64, last: i64) {
    let (lo, hi) = (first.min(last), first.max(last));
    *start = Some(start.map_or(lo, |s| s.min(lo)));
    *end = Some(end.map_or(hi, |e| e.max(hi)));
}

/// Match `^(Query|Sbjct)\s+(\d+)\s+\S+\s+(\d+)\s*$` without a regex:
/// these lines are most of a report, and a capturing regex per line was the
/// prototype's main cost.
fn alignment(line: &str) -> Option<(&str, i64, i64)> {
    let mut words = line.split_ascii_whitespace();
    let (kind, first, _, last) = (words.next()?, words.next()?, words.next()?, words.next()?);
    let digits = |w: &str| !w.is_empty() && w.bytes().all(|b| b.is_ascii_digit());
    if words.next().is_some() || !(kind == "Query" || kind == "Sbjct") || !digits(first) || !digits(last) {
        return None;
    }
    Some((kind, first.parse().ok()?, last.parse().ok()?))
}

/// Same state machine as `rotifer.io.blast.parse_blast_text`.
fn parse(text: &str) -> Vec<Report> {
    let mut reports: Vec<Report> = Vec::new();
    let mut reading = Reading::No;
    for raw in text.split('\n') {
        let line = raw.strip_suffix('\r').unwrap_or(raw);
        if line.starts_with("Query=") {
            let caps = QUERY.captures(line).unwrap();
            let rest = caps[1].trim_start();
            let (name, description) = match rest.find(char::is_whitespace) {
                Some(i) => (&rest[..i], rest[i..].trim_start()),
                None => (rest, ""),
            };
            reports.push(Report {
                query_name: name.to_string(),
                query_description: description.to_string(),
                query_length: None,
                hits: Vec::new(),
            });
            reading = Reading::Query;
            continue;
        }
        let Some(report) = reports.last_mut() else { continue };
        if line.starts_with("Length") {
            if let Some(caps) = LENGTH.captures(line) {
                let length = caps[1].parse::<i64>().ok();
                match reading {
                    Reading::Query if report.query_length.is_none() => report.query_length = length,
                    Reading::Hit => report.hits.last_mut().unwrap().length = length,
                    _ => {}
                }
                reading = Reading::No;
                continue;
            }
        }
        if reading != Reading::No && !line.trim().is_empty() {
            let target = match reading {
                Reading::Query => &mut report.query_description,
                _ => &mut report.hits.last_mut().unwrap().description,
            };
            *target = format!("{} {}", target, line.trim()).trim().to_string();
            continue;
        }
        if line.starts_with('>') {
            if let Some(caps) = HIT.captures(line) {
                report.hits.push(Hit {
                    name: caps[1].to_string(),
                    description: caps[2].trim().to_string(),
                    length: None,
                    hsps: Vec::new(),
                });
                reading = Reading::Hit;
                continue;
            }
        }
        let Some(hit) = report.hits.last_mut() else { continue };
        if line.trim_start().starts_with("Score") {
            if let Some(bits) = SCORE.captures(line) {
                let rest = &line[bits.get(0).unwrap().end()..];
                if let Some(evalue) = EXPECT.captures_iter(rest).last() {
                    hit.hsps.push(Hsp { bits: bits[1].to_string(), evalue: evalue[1].to_string(), ..Hsp::default() });
                    continue;
                }
            }
        }
        if line.starts_with("Query") || line.starts_with("Sbjct") {
            if let (Some((kind, first, last)), Some(hsp)) = (alignment(line), hit.hsps.last_mut()) {
                if kind == "Query" {
                    widen(&mut hsp.query_start, &mut hsp.query_end, first, last);
                } else {
                    widen(&mut hsp.hit_start, &mut hsp.hit_end, first, last);
                }
            }
        }
    }
    reports
}

// ------------------------------------------------------- table building

/// Python's `'%.3e' % value`: two-digit, signed exponent.
fn format_exp3(value: f64) -> String {
    let s = format!("{:.3e}", value);
    let (mantissa, exponent) = s.split_once('e').unwrap();
    let exponent: i32 = exponent.parse().unwrap();
    let sign = if exponent < 0 { '-' } else { '+' };
    format!("{}e{}{:02}", mantissa, sign, exponent.abs())
}

/// `_format_evalue`, returned already as the number `to_numeric` reads back.
fn evalue_value(text: &str) -> Result<f64, String> {
    let text = text.trim_end_matches(',');
    let text = if text.starts_with('e') { format!("1{}", text) } else { text.to_string() };
    let value: f64 = text.parse().map_err(|_| format!("bad E-value {text:?}"))?;
    let formatted = if value > 1.0 {
        format!("{:.1}", value)
    } else if value == 0.0 {
        "0".to_string()
    } else {
        format_exp3(value)
    };
    Ok(formatted.parse().unwrap())
}

/// `_format_bits`, read back as a number.
fn bits_value(text: &str) -> Result<f64, String> {
    let value: f64 = text.parse().map_err(|_| format!("bad bit score {text:?}"))?;
    let formatted = if value > 99.0 { format!("{:.0}", value) } else { format!("{:.1}", value) };
    Ok(formatted.parse().unwrap())
}

fn coverage(start: i64, end: i64, length: Option<i64>) -> f64 {
    match length {
        Some(l) if l != 0 => format!("{:.3}", (end - start + 1) as f64 / l as f64).parse().unwrap(),
        _ => f64::NAN,
    }
}

struct Row {
    query_name: String,
    hit_name: String,
    query_length: Option<i64>,
    hit_length: Option<i64>,
    evalue: f64,
    bits: f64,
    query_start: i64,
    query_end: i64,
    hit_start: i64,
    hit_end: i64,
    // Computed when the HSP is read and not updated when a merge widens the
    // coordinates, as in the Python code.
    query_coverage: f64,
    hit_coverage: f64,
}

fn same_hsp(a: &Row, b: &Row, overlap: f64, fraction: bool) -> bool {
    let pairs = [
        (a.hit_start, a.hit_end, b.hit_start, b.hit_end),
        (a.query_start, a.query_end, b.query_start, b.query_end),
    ];
    pairs.iter().all(|&(as_, ae, bs, be)| {
        let length = (ae.min(be) - as_.max(bs) + 1) as f64;
        if fraction {
            length > overlap * (ae - as_ + 1) as f64 && length > overlap * (be - bs + 1) as f64
        } else {
            length > overlap
        }
    })
}

/// The default path of `iter_blast_records`: no cleaners, no query renaming.
fn build_rows(
    reports: Vec<Report>,
    max_evalue: Option<f64>,
    threshold: f64,
    overlap: &str,
    nonredundant: bool,
    filename: &str,
) -> Result<Vec<Row>, String> {
    let fraction = FRACTION.is_match(overlap);
    let overlap: f64 = overlap.parse().map_err(|_| format!("bad overlap {overlap:?}"))?;
    let mut parsed: Vec<Row> = Vec::new();
    let mut index: HashMap<(String, String), Vec<usize>> = HashMap::new();
    for report in reports {
        let mut query_name = report.query_name;
        if QUERY_N.is_match(&query_name) && !report.query_description.is_empty() {
            query_name = report.query_description.split_whitespace().next().unwrap_or("").to_string();
        } else if query_name.is_empty() {
            query_name = filename.to_string();
        }
        let region_start: Option<i64> =
            REGION.captures(&query_name).and_then(|c| c[1].parse().ok());
        for hit in report.hits {
            if hit.hsps.is_empty() {
                continue;
            }
            let mut hit_name = hit.name;
            if ORD_ID.is_match(&hit_name) && !hit.description.is_empty() {
                hit_name = hit.description.split_whitespace().next().unwrap_or("").to_string();
            }
            for hsp in hit.hsps {
                let evalue = evalue_value(&hsp.evalue)?;
                if max_evalue.is_some_and(|m| evalue > m) {
                    continue;
                }
                let shift = region_start.map_or(0, |s| s - 1);
                let missing = || format!("HSP without alignment lines in {filename}");
                let mut row = Row {
                    query_name: query_name.clone(),
                    hit_name: hit_name.clone(),
                    query_length: report.query_length,
                    hit_length: hit.length,
                    evalue,
                    bits: bits_value(&hsp.bits)?,
                    query_start: hsp.query_start.ok_or_else(missing)? + shift,
                    query_end: hsp.query_end.ok_or_else(missing)? + shift,
                    hit_start: hsp.hit_start.ok_or_else(missing)?,
                    hit_end: hsp.hit_end.ok_or_else(missing)?,
                    query_coverage: f64::NAN,
                    hit_coverage: f64::NAN,
                };
                row.query_coverage = coverage(row.query_start, row.query_end, row.query_length);
                row.hit_coverage = coverage(row.hit_start, row.hit_end, row.hit_length);
                if !nonredundant {
                    parsed.push(row);
                    continue;
                }
                let key = (row.query_name.clone(), row.hit_name.clone());
                let same = index
                    .get(&key)
                    .and_then(|ids| ids.iter().copied().find(|&i| same_hsp(&parsed[i], &row, overlap, fraction)));
                match same {
                    Some(i) => {
                        let old = &mut parsed[i];
                        if old.evalue < threshold {
                            if row.hit_end - row.hit_start > old.hit_end - old.hit_start {
                                (old.hit_start, old.hit_end) = (row.hit_start, row.hit_end);
                            }
                            if row.query_end - row.query_start > old.query_end - old.query_start {
                                (old.query_start, old.query_end) = (row.query_start, row.query_end);
                            }
                        } else if row.evalue < old.evalue {
                            *old = row;
                        }
                    }
                    None => {
                        index.entry(key).or_default().push(parsed.len());
                        parsed.push(row);
                    }
                }
            }
        }
    }
    Ok(parsed)
}

// ---------------------------------------------------------------- Python

fn read_text(path: &str) -> PyResult<String> {
    std::fs::read_to_string(path).map_err(|e| PyValueError::new_err(format!("{path}: {e}")))
}

/// Level 1: `parse_blast_text` only, one row per HSP, as columns.
#[pyfunction]
fn parse_hsps<'py>(py: Python<'py>, path: &str) -> PyResult<Bound<'py, PyDict>> {
    let text = read_text(path)?;
    let reports = py.detach(|| parse(&text));
    let mut cols: (Vec<usize>, Vec<&str>, Vec<&str>, Vec<Option<i64>>, Vec<&str>, Vec<&str>) = Default::default();
    let mut hcols: (Vec<Option<i64>>, Vec<&str>, Vec<&str>) = Default::default();
    let mut coords: [Vec<Option<i64>>; 4] = Default::default();
    let mut hit_ids: Vec<usize> = Vec::new();
    let mut hit_id = 0;
    for (r, report) in reports.iter().enumerate() {
        for hit in &report.hits {
            hit_id += 1;
            for hsp in &hit.hsps {
                hit_ids.push(hit_id);
                cols.0.push(r);
                cols.1.push(&report.query_name);
                cols.2.push(&report.query_description);
                cols.3.push(report.query_length);
                cols.4.push(&hit.name);
                cols.5.push(&hit.description);
                hcols.0.push(hit.length);
                hcols.1.push(&hsp.bits);
                hcols.2.push(&hsp.evalue);
                coords[0].push(hsp.query_start);
                coords[1].push(hsp.query_end);
                coords[2].push(hsp.hit_start);
                coords[3].push(hsp.hit_end);
            }
        }
    }
    let d = PyDict::new(py);
    d.set_item("report", cols.0)?;
    d.set_item("hit", hit_ids)?;
    d.set_item("query_name", cols.1)?;
    d.set_item("query_description", cols.2)?;
    d.set_item("query_length", cols.3)?;
    d.set_item("hit_name", cols.4)?;
    d.set_item("hit_description", cols.5)?;
    d.set_item("hit_length", hcols.0)?;
    d.set_item("bits", hcols.1)?;
    d.set_item("evalue", hcols.2)?;
    for (name, col) in ["query_start", "query_end", "hit_start", "hit_end"].iter().zip(coords) {
        d.set_item(*name, col)?;
    }
    Ok(d)
}

/// Level 2: the whole default path of `read_blast` for one report file.
#[pyfunction]
#[pyo3(signature = (path, evalue=Some(10.0), threshold=0.01, overlap="0.4", nonredundant=true, filename=None))]
fn read_blast_columns<'py>(
    py: Python<'py>,
    path: &str,
    evalue: Option<f64>,
    threshold: f64,
    overlap: &str,
    nonredundant: bool,
    filename: Option<&str>,
) -> PyResult<Bound<'py, PyDict>> {
    let text = read_text(path)?;
    let filename = filename.unwrap_or(path);
    let rows = py
        .detach(|| build_rows(parse(&text), evalue, threshold, overlap, nonredundant, filename))
        .map_err(PyValueError::new_err)?;
    let d = PyDict::new(py);
    d.set_item("hit_name", rows.iter().map(|r| r.hit_name.as_str()).collect::<Vec<_>>())?;
    d.set_item("query_name", rows.iter().map(|r| r.query_name.as_str()).collect::<Vec<_>>())?;
    d.set_item("hit_start", rows.iter().map(|r| r.hit_start).collect::<Vec<_>>())?;
    d.set_item("hit_end", rows.iter().map(|r| r.hit_end).collect::<Vec<_>>())?;
    d.set_item("evalue", rows.iter().map(|r| r.evalue).collect::<Vec<_>>())?;
    d.set_item("query_coverage", rows.iter().map(|r| r.query_coverage).collect::<Vec<_>>())?;
    d.set_item("query_start", rows.iter().map(|r| r.query_start).collect::<Vec<_>>())?;
    d.set_item("query_end", rows.iter().map(|r| r.query_end).collect::<Vec<_>>())?;
    d.set_item("iteration", vec![1i64; rows.len()])?;
    d.set_item("bits", rows.iter().map(|r| r.bits).collect::<Vec<_>>())?;
    d.set_item("hit_length", rows.iter().map(|r| r.hit_length).collect::<Vec<_>>())?;
    d.set_item("query_length", rows.iter().map(|r| r.query_length).collect::<Vec<_>>())?;
    d.set_item("hit_coverage", rows.iter().map(|r| r.hit_coverage).collect::<Vec<_>>())?;
    Ok(d)
}

#[pymodule]
fn rotifer_core_proto(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(parse_hsps, m)?)?;
    m.add_function(wrap_pyfunction!(read_blast_columns, m)?)?;
    Ok(())
}
