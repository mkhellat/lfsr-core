# lfsr-core

Fast finite-field arithmetic and cycle/period detection for LFSR
(Linear Feedback Shift Register) analysis — the computational engine
intended to eventually back [lfsr-seq](https://github.com/mkhellat/lfsr-seq).

**Status: early development.** Currently implements GF(2) and small
GF(2^n) state transitions, full-state-space cycle/period detection, and
polynomial factorization (optional, behind the `flint` Cargo feature; see
"FLINT" below). Irreducibility/primitivity testing and Berlekamp-Massey
are planned for a later version (see "Future direction" below) — not yet
implemented.

## Development

`tests/fixtures/state_transitions.json` holds reference-vector test
fixtures generated against known-correct LFSR coefficient vectors —
not hand-derived or assumed values. The generator script builds each
case's companion matrix using
[lfsr-seq](https://github.com/mkhellat/lfsr-seq)'s own,
already-verified `build_state_update_matrix` (via its SageMath
`GF`/`VectorSpace` types), then walks the state space itself to
partition it into cycles. To regenerate this file, or add new fixture
cases (e.g. for a future GF(2^n), n>1 state-transition implementation),
run:

```bash
python3 scripts/generate_fixtures.py /path/to/lfsr-seq > tests/fixtures/state_transitions.json
```

against a machine with a working `lfsr-seq` dev environment set up
(see that project's own `CLAUDE.md`/`README.md` for its SageMath setup
requirements). This script is a one-off dev-tool, not part of this
crate's own build or test path — `lfsr-core` has no runtime dependency
on `lfsr-seq`.

### FLINT (optional, for polynomial factorization)

The default build does not need FLINT. Polynomial factorization
(`polynomial::factor_polynomial`) does, and is only available with the
`flint` feature enabled:

```bash
cargo build --features flint
cargo test --features flint
```

This needs a system-installed FLINT 3.6.x, dynamically linked via
pkg-config (this crate does not bundle or statically link FLINT, by
design, for LGPL compliance). On Arch, `pacman -S flint` provides it.
Elsewhere, conda-forge does; with a conda environment activated:

```bash
conda install -c conda-forge "libflint=3.6"
export PKG_CONFIG_PATH="$CONDA_PREFIX/lib/pkgconfig"
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib"  # so tests and programs find libflint at run time
```

Do not use `apt-get install libflint-dev` on Ubuntu 24.04: it installs
FLINT 3.0.1, which the `flint3-sys` bindings do not support. Confirm that
`pkg-config --modversion flint` reports 3.6.x before building.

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
