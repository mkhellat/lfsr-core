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
}
