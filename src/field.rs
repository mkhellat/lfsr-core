//! Finite-field arithmetic for GF(2) and GF(2^n).
//!
//! GF(2) is trivial enough that a lookup-table crate like `g2p` is
//! unnecessary overhead for it -- addition is XOR, multiplication is
//! AND, both directly on a plain `u8` holding 0 or 1.
//!
//! For GF(2^4) (and, in a future version, other fixed degrees), we use
//! the `g2p` crate's `g2p!` macro, which generates a concrete newtype
//! per invocation with fast precomputed-table arithmetic. `g2p`
//! generates one concrete type per macro call, not a single
//! generic-over-n type, so scaling to additional specific GF(2^n)
//! degrees means adding more `g2p::g2p!` invocations -- a real, inherent
//! limitation of the chosen crate worth flagging to whoever picks up a
//! future version that needs more degrees.

/// Addition in GF(2): XOR.
pub fn gf2_add(a: u8, b: u8) -> u8 {
    a ^ b
}

/// Multiplication in GF(2): AND.
pub fn gf2_mul(a: u8, b: u8) -> u8 {
    a & b
}

// GF(2^4) via g2p, modulus 0b10011 = x^4 + x + 1 (a known irreducible
// polynomial over GF(2), matching the same primitive case already
// used in lfsr-seq's own tests/test_cross_check_external.py: [1,1,0,0]
// degree 4, period 15).
//
// Wrapped in its own `#[doc(hidden)]` module rather than invoking
// `g2p::g2p!` directly in this module: the `g2p!` macro has no way to
// attach a doc comment or a `#[doc(hidden)]` attribute to the type IT
// generates (confirmed directly -- `#[doc(hidden)]` placed immediately
// before a macro invocation attaches to the invocation site, not the
// expanded item, and produces an "unused doc comment"/unused-attribute
// warning instead). Hiding the containing module is the correct way to
// keep this demonstration type out of rendered public docs without
// forking or patching the macro itself. `pub use` re-exports `GF16`
// under its original path (`lfsr_core::field::GF16`) so existing
// callers (this module's own tests) are unaffected.
#[doc(hidden)]
mod gf16_demo {
    g2p::g2p!(GF16, 4, modulus: 0b10011);
}
#[doc(hidden)]
pub use gf16_demo::GF16;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gf2_addition_is_xor() {
        assert_eq!(gf2_add(1, 1), 0);
        assert_eq!(gf2_add(1, 0), 1);
        assert_eq!(gf2_add(0, 0), 0);
    }

    #[test]
    fn test_gf2_multiplication_is_and() {
        assert_eq!(gf2_mul(1, 1), 1);
        assert_eq!(gf2_mul(1, 0), 0);
        assert_eq!(gf2_mul(0, 0), 0);
    }

    #[test]
    fn test_gf16_addition_is_xor() {
        let a: GF16 = 5.into();
        let c: GF16 = 7.into();
        assert_eq!(a + c, 2.into());
    }

    #[test]
    fn test_gf16_multiplication() {
        let a: GF16 = 5.into();
        let b: GF16 = 4.into();
        let c: GF16 = 7.into();
        assert_eq!(a * b, c);
    }
}
