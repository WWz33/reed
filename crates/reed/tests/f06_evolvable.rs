//! F-06: request and report structures are evolvable from an external crate.
//!
//! `#[non_exhaustive]` forbids struct literals and functional-record-update
//! syntax outside the defining crate. External callers build values from
//! `Default::default()` plus field assignments; this test is compiled as its
//! own crate, so it exercises exactly that surface.

use reed::{DistanceReport, DistanceRequest, FilterOptions, PopgenRequest};

#[test]
fn default_then_field_assignment_builds_requests() {
    let mut distance = DistanceRequest::default();
    distance.prefix = "out".to_string();
    distance.unbounded = true;
    assert_eq!(distance.prefix, "out");
    assert!(distance.unbounded);

    let mut filter = FilterOptions::default();
    filter.output = Some("out.vcf.gz".into());
    filter.compress_level = 4;
    assert_eq!(filter.compress_level, 4);
    assert!(filter.output.is_some());

    let mut popgen = PopgenRequest::default();
    popgen.skip_empty = true;
    popgen.compact_window_accumulators = true;
    assert!(popgen.skip_empty);
    assert!(popgen.compact_window_accumulators);
}

#[test]
fn default_then_field_assignment_builds_reports() {
    let mut report = DistanceReport::default();
    report.n_samples = 3;
    report.n_sites = 7;
    report.files.push("out.dist".into());
    assert_eq!(report.n_samples, 3);
    assert_eq!(report.n_sites, 7);
    assert_eq!(report.files.len(), 1);
}
