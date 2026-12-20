//! Format-agnostic tabular reader: delimited text (tab/comma/semicolon,
//! sniffed), `.xlsx` (feature `xlsx`, first sheet) and `.parquet` (feature
//! `parquet`). Every cell is read as text; normalisers parse what they need.
//! mzTab files are detected by their first line and kept as raw lines.

use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use serde::Serialize;
use sha2::{Digest, Sha256};

use crate::error::{Error, Result};

/// Physical file format.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum FileFormat {
    /// Tab-separated text.
    Tsv,
    /// Comma-separated text.
    Csv,
    /// Semicolon-separated text.
    Ssv,
    /// Excel workbook (first sheet).
    Xlsx,
    /// Apache Parquet.
    Parquet,
    /// mzTab (line-prefixed sections).
    MzTab,
}

/// A table of text cells.
#[derive(Debug, Clone)]
pub struct RawTable {
    /// Column headers, trimmed (a UTF-8 BOM is removed).
    pub headers: Vec<String>,
    /// Rows; each has `headers.len()` cells (short rows are padded with "").
    pub rows: Vec<Vec<String>>,
    /// Physical format.
    pub format: FileFormat,
    /// For mzTab: all lines of the file (the `PEH`/`PEP` section is also
    /// exposed as `headers`/`rows`, without the prefix column). Empty otherwise.
    pub lines: Vec<String>,
    /// The file this table was read from.
    pub path: std::path::PathBuf,
}

impl RawTable {
    /// Index of an exact header.
    pub fn col(&self, name: &str) -> Option<usize> {
        self.headers.iter().position(|h| h == name)
    }

    /// Whether an exact header is present.
    pub fn has(&self, name: &str) -> bool {
        self.col(name).is_some()
    }
}

/// SHA-256 of a file, hex encoded.
pub fn sha256_file(path: &Path) -> Result<String> {
    let mut f = File::open(path)?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 16];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(h.finalize().iter().map(|b| format!("{b:02x}")).collect())
}

fn ext(path: &Path) -> String {
    path.extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase()
}

/// Read any supported file into a [`RawTable`].
pub fn read_raw(path: &Path) -> Result<RawTable> {
    if !path.is_file() {
        return Err(Error::InvalidInput(format!(
            "{}: not a readable file",
            path.display()
        )));
    }
    let mut t = match ext(path).as_str() {
        "xlsx" | "xlsm" | "xls" | "ods" => read_xlsx(path),
        "parquet" => read_parquet(path),
        _ => read_text(path),
    }?;
    t.path = path.to_path_buf();
    Ok(t)
}

/// mzTab: expose the peptide section (`PEH`/`PEP`) as the table.
fn mztab_table(lines: Vec<String>) -> RawTable {
    let split = |l: &str| -> Vec<String> {
        l.split('\t')
            .skip(1)
            .map(|c| c.trim().to_string())
            .collect()
    };
    let headers = lines
        .iter()
        .find(|l| l.starts_with("PEH\t"))
        .map(|l| split(l))
        .unwrap_or_default();
    let n = headers.len();
    let rows = lines
        .iter()
        .filter(|l| l.starts_with("PEP\t"))
        .map(|l| {
            let mut r = split(l);
            r.resize(n, String::new());
            r
        })
        .collect();
    RawTable {
        headers,
        rows,
        format: FileFormat::MzTab,
        lines,
        path: Default::default(),
    }
}

fn clean_header(h: &str) -> String {
    h.trim_start_matches('\u{feff}').trim().to_string()
}

fn read_text(path: &Path) -> Result<RawTable> {
    let mut first = String::new();
    BufReader::new(File::open(path)?).read_line(&mut first)?;
    let first = first.trim_start_matches('\u{feff}');
    if first.starts_with("MTD\t") || first.starts_with("COM\t") {
        let lines = BufReader::new(File::open(path)?)
            .lines()
            .collect::<std::io::Result<Vec<_>>>()?;
        return Ok(mztab_table(lines));
    }
    let count = |c: char| first.matches(c).count();
    let (delim, format) = [
        ('\t', FileFormat::Tsv),
        (',', FileFormat::Csv),
        (';', FileFormat::Ssv),
    ]
    .into_iter()
    .max_by_key(|(c, _)| count(*c))
    .unwrap();
    if count(delim) == 0 {
        return Err(Error::InvalidInput(format!(
            "{}: first line has no tab, comma or semicolon; not a table",
            path.display()
        )));
    }
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(delim as u8)
        .flexible(true)
        // tab-separated exports are usually unquoted (MaxQuant, DIA-NN, FragPipe);
        // Proteome Discoverer quotes every field, which shows on the first line
        .quoting(format != FileFormat::Tsv || first.starts_with('"'))
        .from_path(path)?;
    let headers: Vec<String> = rdr.headers()?.iter().map(clean_header).collect();
    let n = headers.len();
    let mut rows = Vec::new();
    for (i, r) in rdr.records().enumerate() {
        let r = r?;
        let mut row: Vec<String> = r.iter().map(|c| c.trim().to_string()).collect();
        if row.iter().all(|c| c.is_empty()) {
            continue;
        }
        if row.len() > n && row[n..].iter().any(|c| !c.is_empty()) {
            return Err(Error::InvalidInput(format!(
                "{}: data row {} has {} cells but the header has {n}",
                path.display(),
                i + 1,
                row.len()
            )));
        }
        row.resize(n, String::new());
        rows.push(row);
    }
    Ok(RawTable {
        headers,
        rows,
        format,
        lines: vec![],
        path: Default::default(),
    })
}

#[cfg(feature = "xlsx")]
fn read_xlsx(path: &Path) -> Result<RawTable> {
    use calamine::Reader;
    let mut wb = calamine::open_workbook_auto(path)
        .map_err(|e| Error::InvalidInput(format!("{}: {e}", path.display())))?;
    let range = wb
        .worksheet_range_at(0)
        .ok_or_else(|| Error::InvalidInput(format!("{}: workbook has no sheets", path.display())))?
        .map_err(|e| Error::InvalidInput(format!("{}: {e}", path.display())))?;
    let mut it = range.rows();
    let headers: Vec<String> = it
        .next()
        .ok_or_else(|| Error::InvalidInput(format!("{}: first sheet is empty", path.display())))?
        .iter()
        .map(|c| clean_header(&c.to_string()))
        .collect();
    let rows = it
        .map(|r| {
            let mut row: Vec<String> = r.iter().map(|c| c.to_string().trim().to_string()).collect();
            row.resize(headers.len(), String::new());
            row
        })
        .filter(|r| r.iter().any(|c| !c.is_empty()))
        .collect();
    Ok(RawTable {
        headers,
        rows,
        format: FileFormat::Xlsx,
        lines: vec![],
        path: Default::default(),
    })
}

#[cfg(not(feature = "xlsx"))]
fn read_xlsx(path: &Path) -> Result<RawTable> {
    Err(Error::InvalidInput(format!(
        "{}: built without the `xlsx` feature",
        path.display()
    )))
}

#[cfg(feature = "parquet")]
fn read_parquet(path: &Path) -> Result<RawTable> {
    use arrow_array::{Array, StringArray};
    use arrow_schema::DataType;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
    let pe = |e: &dyn std::fmt::Display| Error::InvalidInput(format!("{}: {e}", path.display()));
    let builder =
        ParquetRecordBatchReaderBuilder::try_new(File::open(path)?).map_err(|e| pe(&e))?;
    let headers: Vec<String> = builder
        .schema()
        .fields()
        .iter()
        .map(|f| clean_header(f.name()))
        .collect();
    let reader = builder.build().map_err(|e| pe(&e))?;
    let mut rows = Vec::new();
    for batch in reader {
        let batch = batch.map_err(|e| pe(&e))?;
        let cols: Vec<StringArray> = batch
            .columns()
            .iter()
            .map(|c| {
                let s = arrow_cast::cast(c, &DataType::Utf8).map_err(|e| pe(&e))?;
                Ok(s.as_any()
                    .downcast_ref::<StringArray>()
                    .expect("utf8")
                    .clone())
            })
            .collect::<Result<_>>()?;
        for i in 0..batch.num_rows() {
            rows.push(
                cols.iter()
                    .map(|c| {
                        if c.is_null(i) {
                            String::new()
                        } else {
                            c.value(i).to_string()
                        }
                    })
                    .collect(),
            );
        }
    }
    Ok(RawTable {
        headers,
        rows,
        format: FileFormat::Parquet,
        lines: vec![],
        path: Default::default(),
    })
}

#[cfg(not(feature = "parquet"))]
fn read_parquet(path: &Path) -> Result<RawTable> {
    Err(Error::InvalidInput(format!(
        "{}: built without the `parquet` feature",
        path.display()
    )))
}
