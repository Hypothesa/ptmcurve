//! `ptmcurve smooth --kernel`: an invalid name is rejected and the valid ones listed.

#![cfg(feature = "cli")]

use ptmcurve::kernel::KernelKind;
use std::process::Command;

#[test]
fn invalid_kernel_name_is_rejected_with_the_valid_names() {
    let out = Command::new(env!("CARGO_BIN_EXE_ptmcurve"))
        .args([
            "smooth",
            "--input",
            "unused.csv",
            "--out",
            "unused",
            "--kernel",
            "rq",
        ])
        .output()
        .expect("run ptmcurve");
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("unknown kernel \"rq\""), "{err}");
    for &k in KernelKind::ALL {
        assert!(err.contains(k.name()), "{err}");
    }
}

#[test]
fn help_labels_se_as_a_reference_outside_theory() {
    let out = Command::new(env!("CARGO_BIN_EXE_ptmcurve"))
        .args(["smooth", "--help"])
        .output()
        .expect("run ptmcurve");
    let help = String::from_utf8_lossy(&out.stdout);
    assert!(help.contains("reference, outside theory"), "{help}");
    for &k in KernelKind::ALL {
        assert!(help.contains(k.name()), "{help}");
    }
}
