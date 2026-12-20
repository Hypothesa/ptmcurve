//! Benchmark progress: one bar over all scored subsets (with ETA) and one
//! line for the pooled fit of the current subset, via indicatif's
//! `MultiProgress`. When stderr is not a terminal nothing is drawn and
//! [`Bars::say`] prints plain lines, so log files look as before.

use std::sync::Mutex;
use std::time::Duration;

use indicatif::{MultiProgress, ProgressBar, ProgressDrawTarget, ProgressStyle};
use ptmcurve::progress::{Progress, ProgressUpdate, Stage};

/// Subset bar plus fit line.
pub struct Bars {
    mp: MultiProgress,
    subsets: ProgressBar,
    fit: ProgressBar,
    label: Mutex<String>,
}

impl Bars {
    /// `n` = number of subsets to score.
    pub fn new(n: u64) -> Self {
        let mp = MultiProgress::with_draw_target(ProgressDrawTarget::stderr());
        let subsets = mp.add(ProgressBar::new(n));
        subsets.set_style(
            ProgressStyle::with_template("subsets {wide_bar} {pos}/{len} [{elapsed} < {eta}]")
                .expect("template"),
        );
        let fit = mp.add(ProgressBar::new_spinner());
        fit.set_style(
            ProgressStyle::with_template("{spinner} {msg} [{elapsed}]").expect("template"),
        );
        fit.enable_steady_tick(Duration::from_millis(120));
        Bars {
            mp,
            subsets,
            fit,
            label: Mutex::new(String::new()),
        }
    }

    /// Starts the next subset.
    pub fn subset(&self, label: &str) {
        *self.label.lock().expect("lock") = label.to_string();
        self.fit.reset_elapsed();
        self.fit.set_message(format!("{label}: fitting"));
    }

    /// One subset finished (scored or failed).
    pub fn done_one(&self) {
        self.subsets.inc(1);
        if self.subsets.position() == self.subsets.length().unwrap_or(0) {
            self.fit.finish_and_clear();
            self.subsets.finish_and_clear();
        }
    }

    /// A log line that does not tear the bars.
    pub fn say(&self, line: &str) {
        self.mp.suspend(|| eprintln!("{line}"));
    }
}

impl Progress for Bars {
    fn update(&self, u: &ProgressUpdate) {
        if u.stage == Stage::HyperFit {
            let label = self.label.lock().expect("lock").clone();
            let bad = if u.non_converged > 0 {
                format!(", {} not converged", u.non_converged)
            } else {
                String::new()
            };
            self.fit.set_message(format!(
                "{label}: pooled fit, {} of {} starts done{bad}",
                u.done,
                u.total.unwrap_or(0)
            ));
        }
    }
}
