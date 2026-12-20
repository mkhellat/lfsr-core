# lfsr-core

Fast finite-field arithmetic and cycle/period detection for LFSR
(Linear Feedback Shift Register) analysis — the computational engine
intended to eventually back [lfsr-seq](https://github.com/mkhellat/lfsr-seq).

**Status: early development (v1).** Currently implements GF(2) and
small GF(2^n) state transitions and full-state-space cycle/period
detection only. Polynomial factorization, irreducibility/primitivity
testing, and Berlekamp-Massey are planned for a later version (see
"Future direction" below) — not yet implemented.

## Future direction

A full-replacement scope (not just this numeric hot path) is the
eventual goal, including polynomial factorization via a dynamically-
linked FFI boundary to [FLINT](https://flintlib.org/). See `lfsr-seq`'s
own `CLAUDE.md` for the fuller history of this decision.

Separately, exploratory research (2026-12-19) found that Classic
McEliece's Goppa-code cryptosystem shares real mathematical structure
with this project's domain (irreducible polynomials over GF(2^m); its
classical decoding algorithm is Berlekamp-Massey itself) — this is a
stated future research direction, not committed scope.
