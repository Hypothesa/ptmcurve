//! Dataset loading shared by the statistics binaries: the same inputs and
//! preprocessing as `subsample` (long table or quantified file with a design,
//! optional per-sample median centring, excluded conditions).

use std::collections::BTreeMap;
use std::path::PathBuf;

use ptmcurve::data::{Dataset, DatasetMeta, ValueType, Warp};
use ptmcurve::{design, ingest};

/// Input arguments, as in `subsample`.
#[derive(clap::Args, Debug, Clone)]
pub struct DataArgs {
    /// Quantified file of a supported tool (with --design), or a long table
    /// (with --long).
    pub input: PathBuf,
    /// Design table for the quantified file.
    #[arg(long)]
    pub design: Option<PathBuf>,
    /// Treat the input as a long table with this value type: log2_intensity,
    /// log2_ratio or log2_fc.
    #[arg(long)]
    pub long: Option<String>,
    /// Dataset id.
    #[arg(long)]
    pub id: String,
    /// Time unit for a long table.
    #[arg(long, default_value = "min")]
    pub time_unit: String,
    /// Conditions left out (repeatable).
    #[arg(long)]
    pub exclude_condition: Vec<String>,
    /// Log time warp offset c: u = ln(t + c).
    #[arg(long)]
    pub log_warp: Option<f64>,
    /// Subtract each sample's median log2 value (quantified-file input only).
    #[arg(long)]
    pub center_samples: bool,
}

/// Load the dataset; returns it with its input provenance.
pub fn load(a: &DataArgs) -> Result<(Dataset, serde_json::Value), Box<dyn std::error::Error>> {
    let warp = a
        .log_warp
        .map_or(Warp::Identity, |c| Warp::Log { offset: c });
    let (mut ds, prov) = if let Some(vt) = &a.long {
        let value_type: ValueType = serde_json::from_value(serde_json::json!(vt))?;
        let ds = Dataset::read_table(
            &a.input,
            DatasetMeta {
                dataset_id: a.id.clone(),
                time_unit: a.time_unit.clone(),
                value_type,
                warp,
            },
        )?;
        (ds, serde_json::json!({"source": {"tool": "long table"}}))
    } else {
        let mut ing = ingest::read(&a.input)?;
        let d = design::resolve(&ing.samples, &a.input, a.design.as_deref())?;
        if a.center_samples {
            let mut by_sample: BTreeMap<String, Vec<f64>> = BTreeMap::new();
            for r in &ing.rows {
                if r.value.is_finite() {
                    by_sample.entry(r.sample.clone()).or_default().push(r.value);
                }
            }
            let med: BTreeMap<String, f64> = by_sample
                .into_iter()
                .map(|(s, mut v)| {
                    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
                    let n = v.len();
                    let m = if n % 2 == 1 {
                        v[n / 2]
                    } else {
                        0.5 * (v[n / 2 - 1] + v[n / 2])
                    };
                    (s, m)
                })
                .collect();
            for r in &mut ing.rows {
                r.value -= med[&r.sample];
            }
            ing.notes
                .push("benchmark: each sample centred on its median log2 value".into());
        }
        let prov = ingest::input_provenance(&ing, &d);
        (ingest::to_dataset(&ing, &d, &a.id, warp)?, prov)
    };
    ds.observations
        .retain(|o| !a.exclude_condition.contains(&o.condition));
    Ok((ds, prov))
}
