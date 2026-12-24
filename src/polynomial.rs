//! A GF(2) polynomial, represented as a coefficient vector (index i =
//! coefficient of t^i), distinct from an LFSR state vector (also a
//! Vec<u8> in this crate's src/state.rs) for type safety -- see the v2
//! design doc's rationale (real type-safety and future-GF(2^n)-seam
//! benefits, confirmed zero runtime cost, not a style preference).

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Polynomial(Vec<u8>);

impl Polynomial {
    /// Constructs a polynomial from its coefficient vector (index i =
    /// coefficient of t^i). Does not validate that each coefficient is
    /// a valid GF(2) value (0 or 1) here -- that validation belongs to
    /// factor_polynomial's own precondition checks (Task 4), matching
    /// this crate's existing pattern in src/state.rs of validating at
    /// the point of actual use, not at construction.
    pub fn from_coefficients(coefficients: Vec<u8>) -> Self {
        Polynomial(coefficients)
    }

    /// Returns the polynomial's coefficient vector (index i =
    /// coefficient of t^i).
    pub fn coefficients(&self) -> &[u8] {
        &self.0
    }
}

/// Factors `poly` over GF(`field_order`) into `(factor, exponent)` pairs,
/// using FLINT's `nmod_poly_factor`.
///
/// Every returned factor is monic and irreducible, with no trailing zero
/// coefficients. The order of the factors is unspecified.
///
/// Over GF(2) the factors multiply back to exactly `poly`. Over a larger
/// prime field they multiply back to `poly` divided by its leading
/// coefficient, which is not part of the result.
///
/// Constant polynomials have no irreducible factors, so they give an
/// empty vector. So does the zero polynomial, which has no factorization
/// at all: callers that need to tell the two apart must check the input.
///
/// # Panics
///
/// Panics, in every build profile, if `field_order` is not a prime that
/// fits in a `u8` (the width of [`Polynomial`]'s coefficients).
///
/// Panics in debug builds if a coefficient of `poly` is not less than
/// `field_order`. In release builds, such a coefficient is reduced modulo
/// `field_order`.
#[cfg(feature = "flint")]
pub fn factor_polynomial(poly: &Polynomial, field_order: u64) -> Vec<(Polynomial, u32)> {
    // Checked in release builds too, unlike the `debug_assert!`s elsewhere
    // in this crate. FLINT assumes a prime modulus without checking it. On
    // a composite one it aborts the whole process for some inputs, which
    // Rust cannot catch, and returns without any error for others. The
    // check is a handful of divisions, negligible next to a factorization.
    let modulus = u8::try_from(field_order)
        .ok()
        .filter(|&n| is_prime(n))
        .unwrap_or_else(|| panic!("field_order {field_order} must be a prime no larger than 251"));

    flint::factor(poly.coefficients(), modulus)
        .into_iter()
        .map(|(coefficients, exponent)| (Polynomial(coefficients), exponent))
        .collect()
}

/// Primality by trial division, which is ample for a `u8`.
#[cfg(feature = "flint")]
fn is_prime(n: u8) -> bool {
    n >= 2 && (2..=n.isqrt()).all(|d| !n.is_multiple_of(d))
}

/// Safe wrappers around the few FLINT calls [`factor_polynomial`] needs.
/// All of this crate's `unsafe` code lives here.
///
/// The FLINT structs hold only sizes and pointers to heap memory, never
/// pointers into themselves, so moving an initialized guard is sound.
#[cfg(feature = "flint")]
mod flint {
    use flint3_sys::{
        nmod_poly_clear, nmod_poly_factor, nmod_poly_factor_clear, nmod_poly_factor_init,
        nmod_poly_factor_struct, nmod_poly_get_coeff_ui, nmod_poly_init, nmod_poly_set_coeff_ui,
        nmod_poly_struct, slong, ulong,
    };

    /// An initialized `nmod_poly_t`, cleared on drop.
    struct NmodPoly(nmod_poly_struct);

    impl NmodPoly {
        /// `modulus` must be nonzero: FLINT divides by it.
        fn new(coefficients: &[u8], modulus: u8) -> Self {
            let mut raw = nmod_poly_struct::default();
            // SAFETY: `raw` is a valid, writable struct that owns no FLINT
            // memory yet, and `modulus` is nonzero.
            unsafe { nmod_poly_init(&mut raw, ulong::from(modulus)) };
            let mut poly = NmodPoly(raw);

            for (i, &c) in coefficients.iter().enumerate() {
                debug_assert!(
                    c < modulus,
                    "invalid coefficient value {c}: must be less than field_order {modulus}"
                );
                let index = slong::try_from(i).expect("coefficient index must fit in a slong");
                // SAFETY: `poly.0` is initialized and `index` is
                // non-negative. FLINT grows the allocation as needed and
                // reduces the value modulo `modulus`.
                unsafe { nmod_poly_set_coeff_ui(&mut poly.0, index, ulong::from(c)) };
            }
            poly
        }
    }

    impl Drop for NmodPoly {
        fn drop(&mut self) {
            // SAFETY: `self.0` was initialized in `new` and is cleared
            // only here.
            unsafe { nmod_poly_clear(&mut self.0) };
        }
    }

    /// An initialized `nmod_poly_factor_t`, cleared on drop. Clearing it
    /// also frees the factor polynomials it owns.
    struct NmodPolyFactor(nmod_poly_factor_struct);

    impl NmodPolyFactor {
        fn new() -> Self {
            let mut raw = nmod_poly_factor_struct::default();
            // SAFETY: `raw` is a valid, writable struct that owns no FLINT
            // memory yet.
            unsafe { nmod_poly_factor_init(&mut raw) };
            NmodPolyFactor(raw)
        }

        /// The factors and their exponents, borrowed from FLINT's memory.
        fn iter(&self) -> impl Iterator<Item = (&nmod_poly_struct, slong)> {
            let len = usize::try_from(self.0.num).expect("factor count must be non-negative");
            (0..len).map(|i| {
                // SAFETY: `p` points to at least `num` initialized
                // polynomials and `i < num`. They live until `self` is
                // dropped, which the returned borrow prevents.
                let factor = unsafe { &*self.0.p.add(i) };
                // SAFETY: as above, `exp` holds at least `num` exponents.
                let exponent = unsafe { *self.0.exp.add(i) };
                (factor, exponent)
            })
        }
    }

    impl Drop for NmodPolyFactor {
        fn drop(&mut self) {
            // SAFETY: `self.0` was initialized in `new` and is cleared
            // only here.
            unsafe { nmod_poly_factor_clear(&mut self.0) };
        }
    }

    /// Factors a polynomial into `(coefficients, exponent)` pairs.
    /// `modulus` must be prime; the caller is responsible for checking.
    pub(super) fn factor(coefficients: &[u8], modulus: u8) -> Vec<(Vec<u8>, u32)> {
        let input = NmodPoly::new(coefficients, modulus);
        let mut result = NmodPolyFactor::new();
        // SAFETY: both structs are initialized and distinct, and the
        // modulus is prime. The return value is the leading coefficient of
        // the input, which `factor_polynomial` documents as dropped.
        unsafe { nmod_poly_factor(&mut result.0, &input.0) };

        result
            .iter()
            .map(|(factor, exponent)| {
                let exponent = u32::try_from(exponent).expect("exponent must fit in a u32");
                (read_coefficients(factor), exponent)
            })
            .collect()
    }

    /// `poly` must be an initialized polynomial with a modulus that fits
    /// in a `u8`.
    fn read_coefficients(poly: &nmod_poly_struct) -> Vec<u8> {
        (0..poly.length)
            .map(|i| {
                // SAFETY: `poly` is initialized and `0 <= i < length`.
                let c = unsafe { nmod_poly_get_coeff_ui(poly, i) };
                u8::try_from(c).expect("coefficient must be less than the u8 modulus")
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_polynomial_from_coefficients_round_trips() {
        let p = Polynomial::from_coefficients(vec![1, 1, 0, 0]);
        assert_eq!(p.coefficients(), &[1, 1, 0, 0]);
    }

    #[test]
    fn test_polynomial_equality() {
        let p1 = Polynomial::from_coefficients(vec![1, 0, 1]);
        let p2 = Polynomial::from_coefficients(vec![1, 0, 1]);
        let p3 = Polynomial::from_coefficients(vec![1, 1, 1]);
        assert_eq!(p1, p2);
        assert_ne!(p1, p3);
    }

    #[cfg(feature = "flint")]
    fn factor(coefficients: &[u8], field_order: u64) -> Vec<(Vec<u8>, u32)> {
        let poly = Polynomial::from_coefficients(coefficients.to_vec());
        let mut factors: Vec<_> = factor_polynomial(&poly, field_order)
            .into_iter()
            .map(|(p, e)| (p.coefficients().to_vec(), e))
            .collect();
        factors.sort();
        factors
    }

    #[test]
    #[cfg(feature = "flint")]
    fn test_is_prime_matches_known_primes() {
        let primes: Vec<u8> = (0..=u8::MAX).filter(|&n| is_prime(n)).collect();
        // There are 54 primes below 256, the largest being 251.
        assert_eq!(primes.len(), 54);
        assert_eq!(primes[..6], [2, 3, 5, 7, 11, 13]);
        assert_eq!(primes.last(), Some(&251));
    }

    #[test]
    #[cfg(feature = "flint")]
    fn test_factor_polynomial_zero_and_constants_have_no_factors() {
        assert!(factor(&[], 2).is_empty());
        assert!(factor(&[0, 0, 0], 2).is_empty());
        assert!(factor(&[1], 2).is_empty());
    }

    #[test]
    #[cfg(feature = "flint")]
    fn test_factor_polynomial_ignores_high_zero_coefficients() {
        // t^2 + t = t * (t + 1), padded with zero t^3 and t^4 terms.
        assert_eq!(
            factor(&[0, 1, 1, 0, 0], 2),
            vec![(vec![0, 1], 1), (vec![1, 1], 1)]
        );
    }

    #[test]
    #[cfg(feature = "flint")]
    fn test_factor_polynomial_gives_monic_factors_over_odd_prime_field() {
        // Over GF(5): 2 * (t + 1) * (t + 4) = 2t^2 + 10t + 8 = 2t^2 + 3.
        assert_eq!(
            factor(&[3, 0, 2], 5),
            vec![(vec![1, 1], 1), (vec![4, 1], 1)]
        );
    }

    #[test]
    #[cfg(feature = "flint")]
    fn test_factor_polynomial_with_many_factors() {
        // (t^63 + 1) / (t + 1) = t^62 + ... + t + 1. t^64 + t is the
        // product of every irreducible polynomial whose degree divides 6,
        // so removing t and t + 1 leaves all those of degree 2 (one of
        // them), 3 (two) and 6 (nine). Degree 62 is also large enough for
        // FLINT to use a different algorithm than for the small cases.
        let factors = factor(&[1; 63], 2);
        assert!(factors.iter().all(|(_, exponent)| *exponent == 1));
        let mut degrees: Vec<usize> = factors.iter().map(|(c, _)| c.len() - 1).collect();
        degrees.sort();
        assert_eq!(degrees, vec![2, 3, 3, 6, 6, 6, 6, 6, 6, 6, 6, 6]);
    }

    #[test]
    #[cfg(feature = "flint")]
    #[should_panic(expected = "field_order 257 must be a prime no larger than 251")]
    fn test_factor_polynomial_panics_on_prime_too_large_for_u8() {
        factor(&[1, 1], 257);
    }

    // Only checked by a `debug_assert!`, so there is no panic in release.
    #[test]
    #[cfg(all(feature = "flint", debug_assertions))]
    #[should_panic(expected = "invalid coefficient value 2")]
    fn test_factor_polynomial_panics_on_invalid_coefficient_value() {
        factor(&[1, 2, 1], 2);
    }
}
