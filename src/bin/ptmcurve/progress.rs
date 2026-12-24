//! Progress display for the command line: the library reports through
//! [`ptmcurve::progress::Progress`]; this module renders it.
//!
//! - `bar`: indicatif on stderr: a spinner for setup and the hyperparameter
//!   fit, a bar with ETA for the per-series stage. indicatif hides its
//!   output when stderr is not a terminal.
//! - `json`: one JSON object per line on stderr, at most every 0.5 s per
//!   stage plus the first and last update of each stage.
//! - `none`: nothing.

use std::io::Write;
use std::sync::Mutex;
use std::time::{Duration, Instant};

use indicatif::{MultiProgress, ProgressBar, ProgressDrawTarget, ProgressStyle};
use ptmcurve::progress::{Progress, ProgressUpdate, Stage};

/// How to show progress (`--progress`).
#[derive(Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum Mode {
    /// Bars when stderr is a terminal, else nothing.
    Auto,
    /// Bars (hidden anyway when stderr is not a terminal).
    Bar,
    /// JSON lines on stderr.
    Json,
    /// No progress output.
    None,
}

/// The progress sink handed to the library.
pub enum Reporter {
    None,
    Bar(Bars),
    Json(Json),
}

impl Reporter {
    pub fn new(mode: Mode, quiet: bool) -> Self {
        let tty = std::io::IsTerminal::is_terminal(&std::io::stderr());
        match (mode, quiet) {
            (Mode::None, _) | (Mode::Auto | Mode::Bar, true) => Reporter::None,
            (Mode::Auto, false) if !tty => Reporter::None,
            (Mode::Auto | Mode::Bar, false) => Reporter::Bar(Bars::new()),
            (Mode::Json, _) => Reporter::Json(Json::default()),
        }
    }

    /// Writer for log lines that does not tear the bars.
    pub fn log_writer(&self) -> LogWriter {
        LogWriter(match self {
            Reporter::Bar(b) => Some(b.mp.clone()),
            _ => None,
        })
    }

    /// Spinner with a message for work outside the library (reading input).
    pub fn spinner(&self, msg: &str) -> Option<ProgressBar> {
        match self {
            Reporter::Bar(b) => {
                let s = b.mp.add(ProgressBar::new_spinner());
                s.set_style(spin_style());
                s.set_message(msg.to_string());
                s.enable_steady_tick(Duration::from_millis(120));
                Some(s)
            }
            Reporter::Json(j) => {
                j.line(&serde_json::json!({ "stage": "read", "message": msg }));
                None
            }
            Reporter::None => None,
        }
    }

    /// Ends the display (clears the bars).
    pub fn finish(&self) {
        if let Reporter::Bar(b) = self
            && let Some((_, pb)) = b.cur.lock().expect("progress lock").take()
        {
            pb.finish_and_clear();
        }
    }
}

impl ptmcurve::pipeline::Observer for Reporter {
    fn step(&self, what: &str) -> ptmcurve::pipeline::Step {
        match self.spinner(what) {
            Some(s) => ptmcurve::pipeline::Step::new(move || s.finish_and_clear()),
            None => ptmcurve::pipeline::Step::default(),
        }
    }

    fn smoothed(&self) {
        self.finish();
    }
}

impl Progress for Reporter {
    fn update(&self, u: &ProgressUpdate) {
        match self {
            Reporter::None => {}
            Reporter::Bar(b) => b.update(u),
            Reporter::Json(j) => j.update(u),
        }
    }
}

fn spin_style() -> ProgressStyle {
    ProgressStyle::with_template("{spinner} {msg} [{elapsed}]").expect("template")
}

fn stage_name(s: Stage) -> &'static str {
    match s {
        Stage::Setup => "grouping observations into series",
        Stage::HyperFit => "fitting pooled hyperparameters",
        Stage::Smooth => "smoothing series",
    }
}

/// indicatif bars.
pub struct Bars {
    mp: MultiProgress,
    cur: Mutex<Option<(Stage, ProgressBar)>>,
}

impl Bars {
    fn new() -> Self {
        Bars {
            mp: MultiProgress::with_draw_target(ProgressDrawTarget::stderr()),
            cur: Mutex::new(None),
        }
    }

    fn update(&self, u: &ProgressUpdate) {
        let mut cur = self.cur.lock().expect("progress lock");
        if cur.as_ref().is_none_or(|(s, _)| *s != u.stage) {
            if let Some((_, old)) = cur.take() {
                old.finish_and_clear();
            }
            let pb = match (u.stage, u.total) {
                (Stage::Smooth, Some(n)) => {
                    let pb = self.mp.add(ProgressBar::new(n));
                    pb.set_style(
                        ProgressStyle::with_template(
                            "{msg} {wide_bar} {human_pos}/{human_len} [{elapsed} < {eta}]",
                        )
                        .expect("template"),
                    );
                    pb
                }
                _ => {
                    let pb = self.mp.add(ProgressBar::new_spinner());
                    pb.set_style(spin_style());
                    pb.enable_steady_tick(Duration::from_millis(120));
                    pb
                }
            };
            pb.set_message(stage_name(u.stage));
            *cur = Some((u.stage, pb));
        }
        let (_, pb) = cur.as_ref().expect("set above");
        match u.stage {
            Stage::Smooth => pb.set_position(u.done),
            Stage::HyperFit => pb.set_message(format!(
                "{}: start {}/{}{}",
                stage_name(u.stage),
                (u.done + 1).min(u.total.unwrap_or(u64::MAX)),
                u.total.map_or("?".into(), |t| t.to_string()),
                if u.non_converged > 0 {
                    format!(", {} not converged", u.non_converged)
                } else {
                    String::new()
                }
            )),
            Stage::Setup => {}
        }
    }
}

/// JSON lines.
#[derive(Default)]
pub struct Json {
    state: Mutex<Option<(Stage, Instant, Instant)>>,
}

impl Json {
    fn line(&self, v: &serde_json::Value) {
        let mut e = std::io::stderr().lock();
        let _ = writeln!(e, "{v}");
    }

    fn update(&self, u: &ProgressUpdate) {
        let now = Instant::now();
        let mut st = self.state.lock().expect("progress lock");
        let (started, emit) = match *st {
            Some((s, start, last)) if s == u.stage => (
                start,
                Some(u.done) == u.total || now - last >= Duration::from_millis(500),
            ),
            _ => (now, true),
        };
        if !emit {
            return;
        }
        *st = Some((u.stage, started, now));
        drop(st);
        let mut v = serde_json::to_value(u).expect("serialisable");
        v["elapsed_s"] = (((now - started).as_secs_f64() * 1e3).round() / 1e3).into();
        self.line(&v);
    }
}

/// Log sink: through [`MultiProgress::suspend`] while bars are shown.
pub struct LogWriter(Option<MultiProgress>);

impl Write for LogWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match &self.0 {
            Some(mp) => mp.suspend(|| std::io::stderr().write(buf)),
            None => std::io::stderr().write(buf),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        std::io::stderr().flush()
    }
}
