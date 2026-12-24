#![cfg(feature = "flint")]

use lfsr_core::polynomial::{factor_polynomial, Polynomial};
use serde::Deserialize;
use std::fs;

#[derive(Deserialize)]
struct FactorFixture {
    coefficients: Vec<u8>,
    exponent: u32,
}

#[derive(Deserialize)]
struct Fixture {
    polynomial: Vec<u8>,
    field_order: u64,
    factors: Vec<FactorFixture>,
}

fn fixture_path() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/polynomial_factorization.json")
}

#[test]
fn test_factor_polynomial_matches_lfsr_seq_fixtures() {
    let data = fs::read_to_string(fixture_path()).expect("fixture file should exist");
    let fixtures: Vec<Fixture> = serde_json::from_str(&data).expect("valid JSON");

    for fixture in fixtures {
        assert_eq!(
            fixture.field_order, 2,
            "this test only covers GF(2) fixtures per v2's scope"
        );

        let poly = Polynomial::from_coefficients(fixture.polynomial.clone());
        let factors = factor_polynomial(&poly, fixture.field_order);

        assert_eq!(
            factors.len(),
            fixture.factors.len(),
            "factor count mismatch for polynomial {:?}",
            fixture.polynomial
        );

        // Compare as a set of (coefficients, exponent) pairs, since
        // FLINT's own factor ordering is not guaranteed to match
        // SageMath's -- order-independent comparison is the correct
        // check here (unlike the state-transition fixtures' traversal-
        // order check, which specifically needed order sensitivity to
        // catch a different class of bug -- these are not the same
        // kind of check and should not be conflated).
        let mut found: Vec<(Vec<u8>, u32)> = factors
            .iter()
            .map(|(p, e)| (p.coefficients().to_vec(), *e))
            .collect();
        found.sort();

        let mut expected: Vec<(Vec<u8>, u32)> = fixture
            .factors
            .iter()
            .map(|f| (f.coefficients.clone(), f.exponent))
            .collect();
        expected.sort();

        assert_eq!(
            found, expected,
            "factors mismatch for polynomial {:?}",
            fixture.polynomial
        );
    }
}

#[test]
fn test_factor_polynomial_rejects_non_prime_field_order() {
    // FLINT's own documentation (nmod_poly_factor.rst) states this
    // module "assumes the modulus is prime. This is not checked" --
    // lfsr-core's own wrapper must be the one enforcing this.
    let poly = Polynomial::from_coefficients(vec![1, 1, 0, 0]);
    let result = std::panic::catch_unwind(|| factor_polynomial(&poly, 4));
    assert!(
        result.is_err(),
        "factor_polynomial must reject a composite field_order (4), not silently call into FLINT"
    );
}
