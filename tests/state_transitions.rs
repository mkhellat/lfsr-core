use serde::Deserialize;
use std::fs;

#[derive(Deserialize)]
struct Fixture {
    coefficients: Vec<u8>,
    gf_order: u32,
    cycles: Vec<Vec<Vec<u8>>>,
    cycle_periods: Vec<usize>,
}

/// Path to the fixture file, built from `CARGO_MANIFEST_DIR` (an
/// absolute path Cargo always sets correctly at compile time) rather
/// than a bare relative path. A relative path like
/// `"tests/fixtures/state_transitions.json"` happens to work under
/// plain `cargo test` only because Cargo conventionally runs test
/// binaries from the package root -- but nothing guarantees that for
/// every possible invocation context (e.g. a test binary copied
/// elsewhere and run directly, or a test runner that changes its own
/// working directory first).
fn fixture_path() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/state_transitions.json")
}

#[test]
fn test_cycle_enumeration_matches_lfsr_seq_fixtures() {
    let data = fs::read_to_string(fixture_path()).expect("fixture file should exist");
    let fixtures: Vec<Fixture> = serde_json::from_str(&data).expect("valid JSON");

    for fixture in fixtures {
        assert_eq!(
            fixture.gf_order, 2,
            "this test only covers GF(2) fixtures -- a GF(2^n), n>1 fixture would need \
             a future version's extension-field state-transition implementation, not this one"
        );
        let cycles = lfsr_core::state::enumerate_cycles(&fixture.coefficients);

        // First check: the full set of cycle PERIODS matches (coarse
        // check, ignores which specific states ended up in which
        // cycle -- enumerate_cycles's overall partition of the state
        // space into disjoint cycles may start from a different state
        // than the Python script did, so periods are compared as an
        // unordered multiset here; the stronger, order-sensitive check
        // on the cycle actually containing the start state follows
        // below).
        let mut found_periods: Vec<usize> = cycles.iter().map(|c| c.len()).collect();
        found_periods.sort();
        let mut expected_periods = fixture.cycle_periods.clone();
        expected_periods.sort();
        assert_eq!(
            found_periods, expected_periods,
            "cycle periods mismatch for coeffs={:?} gf_order={}",
            fixture.coefficients, fixture.gf_order
        );

        // Also confirm the SPECIFIC cycle containing the canonical
        // start state (1, 0, ..., 0) matches exactly (not just its
        // period) -- a stronger check than period-set-matching alone.
        let start_state = {
            let mut s = vec![0u8; fixture.coefficients.len()];
            s[0] = 1;
            s
        };
        let expected_cycle_containing_start = fixture
            .cycles
            .iter()
            .find(|c| c.contains(&start_state))
            .expect("fixture should have a cycle containing the canonical start state");
        let found_cycle_containing_start = cycles
            .iter()
            .find(|c| c.contains(&start_state))
            .expect("enumerate_cycles should find a cycle containing the canonical start state");

        // A set-equality check alone would NOT catch a transposed/
        // wrong-direction companion matrix that happens to visit the
        // same set of states in a different order (e.g. the reverse
        // cyclic direction) -- so this anchors both sequences at the
        // shared start state and compares them element-by-element in
        // actual traversal order, not just as sets.
        let anchor = |cycle: &Vec<Vec<u8>>| -> Vec<Vec<u8>> {
            let start_idx = cycle
                .iter()
                .position(|s| s == &start_state)
                .expect("start_state must be in its own cycle");
            let mut rotated = cycle[start_idx..].to_vec();
            rotated.extend_from_slice(&cycle[..start_idx]);
            rotated
        };
        assert_eq!(
            anchor(found_cycle_containing_start),
            anchor(expected_cycle_containing_start),
            "cycle containing the canonical start state has a different traversal order for coeffs={:?} gf_order={}",
            fixture.coefficients, fixture.gf_order
        );
    }
}

#[test]
fn test_all_zero_state_is_its_own_fixed_point() {
    // The all-zero state always maps to itself, regardless of
    // coefficients/primitivity -- a degenerate cycle of length 1,
    // confirmed in every fixture case.
    let cycles = lfsr_core::state::enumerate_cycles(&[1, 0, 0, 1]);
    let zero_state = vec![0u8; 4];
    let zero_cycle = cycles
        .iter()
        .find(|c| c.contains(&zero_state))
        .expect("all-zero state must appear in some cycle");
    assert_eq!(zero_cycle.len(), 1, "all-zero state must be a fixed point");
}
