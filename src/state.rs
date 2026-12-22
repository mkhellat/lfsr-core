//! Companion-matrix state transitions and full-state-space cycle/period
//! enumeration, for GF(2) LFSRs.
//!
//! GF(2)-only in this version (see this crate's plan's Task 4 scope
//! note): a real GF(2^n), n>1 state-transition implementation built on
//! `crate::field::GF16`/further `g2p::g2p!` types is honest future-version
//! scope, not something to silently half-implement here without fixture
//! coverage to verify it.
//!
//! # Companion-matrix convention
//!
//! This is NOT the generic textbook companion-matrix form. For a
//! degree-`d` `coefficients` vector, row `i` of the `d`x`d` matrix `C`
//! is:
//! - a `1` at column `i - 1`, but ONLY for `i > 0` (row 0 has no
//!   subdiagonal `1`);
//! - `coefficients[i]` at column `d - 1` (the LAST column, for every
//!   row including row 0);
//! - `0` everywhere else.
//!
//! State transition is `S_next = S_current * C` -- row-vector times
//! matrix (`S_next[j] = XOR over i of (S_current[i] AND C[i][j])`),
//! NOT matrix-times-column-vector.

use crate::field::{gf2_add, gf2_mul};

/// Upper bound on the degree `d` (coefficient-vector length) accepted by
/// [`enumerate_cycles`]. `enumerate_cycles` allocates a `2^d`-size
/// visited-state array, so an unbounded `d` risks both a broken shift
/// (`1u64 << d` panics in debug builds and silently wraps to a wrong,
/// non-zero value in release builds, for any `d >= 64`) and, long before
/// that, multi-gigabyte memory use (e.g. `d = 30` already needs
/// `2^30` = ~1 billion `bool` entries). 24 is a conservative bound
/// (`2^24` = ~16 million entries, a few tens of MB) comfortably above
/// any size this crate's own test fixtures or realistic LFSR analysis
/// use exercises, while still ruling out the overflow/blowup case by
/// construction.
pub const MAX_DEGREE: usize = 24;

/// Builds the `d`x`d` companion matrix over GF(2) for a degree-`d`
/// `coefficients` vector, per this module's documented convention.
///
/// Row `i` (0-indexed):
/// - column `i - 1` is `1`, only when `i > 0`;
/// - column `d - 1` is `coefficients[i]`;
/// - everywhere else is `0`.
///
/// Column `i - 1` and column `d - 1` never actually coincide for any
/// `i` in `0..d`: the subdiagonal column index `i - 1` maxes out at
/// `d - 2` (reached when `i = d - 1`, the last row), which is strictly
/// less than `d - 1`. So the subdiagonal write and the last-column
/// write always land in distinct cells in practice; the `gf2_add`-based
/// write below (rather than a plain assignment) is defensive/stylistic
/// -- consistent with the GF(2)-arithmetic style used elsewhere in this
/// module -- not a handler for a real collision case.
///
/// # Panics
///
/// Panics (debug builds only) if any element of `coefficients` is not a
/// valid GF(2) value (i.e. not `0` or `1`).
pub fn build_companion_matrix(coefficients: &[u8]) -> Vec<Vec<u8>> {
    for &c in coefficients {
        debug_assert!(
            c == 0 || c == 1,
            "invalid GF(2) coefficient value {c}: must be 0 or 1"
        );
    }

    let d = coefficients.len();
    let mut matrix = vec![vec![0u8; d]; d];

    for (i, row) in matrix.iter_mut().enumerate() {
        if i > 0 {
            row[i - 1] = gf2_add(row[i - 1], 1);
        }
        row[d - 1] = gf2_add(row[d - 1], coefficients[i]);
    }

    matrix
}

/// Computes one state transition `S_next = S_current * C` (row-vector
/// times matrix), using GF(2) arithmetic for the dot products.
///
/// # Panics
///
/// Panics (debug builds only) if `state.len()` does not match
/// `matrix.len()` (the matrix's row count, which must equal its own
/// column count for a square `d`x`d` companion matrix), or if any
/// element of `state` is not a valid GF(2) value (`0` or `1`).
pub fn step_state(state: &[u8], matrix: &[Vec<u8>]) -> Vec<u8> {
    let d = matrix.len();
    debug_assert_eq!(
        state.len(),
        d,
        "state length ({}) must match the matrix's dimension ({d})",
        state.len()
    );
    for &s in state {
        debug_assert!(
            s == 0 || s == 1,
            "invalid GF(2) state value {s}: must be 0 or 1"
        );
    }

    let mut next = vec![0u8; d];

    for (j, next_j) in next.iter_mut().enumerate() {
        let mut acc = 0u8;
        for (i, state_i) in state.iter().enumerate() {
            acc = gf2_add(acc, gf2_mul(*state_i, matrix[i][j]));
        }
        *next_j = acc;
    }

    next
}

/// Enumerates the full `2^d`-size GF(2) state space for a degree-`d`
/// `coefficients` vector, partitioning it into disjoint **pure cycles**.
///
/// Walks every state exactly once (visited-set tracking, O(n) over the
/// state space). Every returned cycle contains only states that are
/// genuinely part of a cycle (i.e. the trajectory returns to its own
/// starting point); the transition map need not be a bijection for
/// degenerate coefficient vectors (e.g. `coefficients[0] == 0`), in
/// which case some states are transient "tails" that feed into a cycle
/// without being part of one themselves -- those tail states are walked
/// and marked visited, but are NOT included in any returned cycle.
///
/// **This intentionally diverges from `lfsr-seq`'s own
/// `lfsr_sequence_mapper`/`_find_sequence_cycle_enumeration` semantics**,
/// which instead fuse a tail into the same reported sequence as the
/// cycle it feeds into (i.e. lfsr-seq's "period" for a tail-starting
/// state includes the tail's length, not just the pure cycle's length).
/// This divergence was deliberately kept rather than chased for
/// bug-compatibility: pure-cycle reporting is the more mathematically
/// meaningful structure for this crate's own purposes, and lfsr-seq's
/// tail-fusion behavior is considered a legacy quirk of the engine this
/// crate is meant to eventually replace, not a semantic worth
/// replicating. See `test_enumerate_cycles_on_degenerate_matrix_reports_pure_cycles_only`
/// for a concrete, independently-verified example of this divergence.
///
/// # Panics
///
/// Panics (debug builds only) if `coefficients.len()` exceeds
/// [`MAX_DEGREE`], or if any element of `coefficients` is not a valid
/// GF(2) value (`0` or `1`, checked by [`build_companion_matrix`]).
pub fn enumerate_cycles(coefficients: &[u8]) -> Vec<Vec<Vec<u8>>> {
    let d = coefficients.len();
    debug_assert!(
        d <= MAX_DEGREE,
        "degree {d} exceeds MAX_DEGREE ({MAX_DEGREE}): the 2^d-size \
         visited-state array would use excessive memory (and 1u64 << d \
         overflows outright once d >= 64)"
    );
    let matrix = build_companion_matrix(coefficients);
    let total_states: u64 = 1u64 << d;

    let mut visited = vec![false; total_states as usize];
    let mut cycles: Vec<Vec<Vec<u8>>> = Vec::new();

    let state_to_index = |state: &[u8]| -> usize {
        let mut idx: u64 = 0;
        for &bit in state {
            idx = (idx << 1) | (bit as u64);
        }
        idx as usize
    };

    let index_to_state = |mut idx: u64| -> Vec<u8> {
        let mut bits = vec![0u8; d];
        for bit in bits.iter_mut().rev() {
            *bit = (idx & 1) as u8;
            idx >>= 1;
        }
        bits
    };

    for start_idx in 0..total_states {
        if visited[start_idx as usize] {
            continue;
        }

        // Walk forward from this state, recording the trajectory, until
        // we re-enter ANY already-visited state (not necessarily the
        // start state itself -- a degenerate/non-bijective companion
        // matrix can produce "rho-shaped" trajectories that merge into
        // a cycle discovered from a different start state, rather than
        // looping back to their own start).
        let mut trajectory: Vec<Vec<u8>> = Vec::new();
        let mut local_indices: Vec<usize> = Vec::new();
        let mut current_idx = start_idx as usize;

        loop {
            if visited[current_idx] {
                break;
            }
            visited[current_idx] = true;
            local_indices.push(current_idx);
            let current_state = index_to_state(current_idx as u64);
            trajectory.push(current_state.clone());

            let next_state = step_state(&current_state, &matrix);
            current_idx = state_to_index(&next_state);
        }

        // Only the portion of the trajectory that forms an actual cycle
        // (i.e. the walk returned to a state within this same
        // trajectory) should be reported as a cycle. If the walk ran
        // into a state visited by a DIFFERENT, earlier trajectory, that
        // means this trajectory's states are transient states feeding
        // into a cycle already recorded -- for a companion matrix over
        // GF(2), the transition map need not be a bijection, so such
        // tails are possible.
        if let Some(cycle_start_pos) = local_indices.iter().position(|&idx| idx == current_idx) {
            cycles.push(trajectory[cycle_start_pos..].to_vec());
        }
        // Otherwise, this trajectory fed into a pre-existing cycle and
        // contributes no new cycle of its own -- its states are still
        // marked visited above, so they're never walked again.
    }

    cycles
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_build_companion_matrix_matches_documented_convention() {
        // coefficients = [1, 0, 0, 1], d = 4.
        // row0: col3 = coefficients[0] = 1           -> [0,0,0,1]
        // row1: col0 = 1 (subdiagonal), col3 = coefficients[1] = 0 -> [1,0,0,0]
        // row2: col1 = 1 (subdiagonal), col3 = coefficients[2] = 0 -> [0,1,0,0]
        // row3: col2 = 1 (subdiagonal), col3 = coefficients[3] = 1 -> [0,0,1,1]
        let matrix = build_companion_matrix(&[1, 0, 0, 1]);
        assert_eq!(
            matrix,
            vec![
                vec![0, 0, 0, 1],
                vec![1, 0, 0, 0],
                vec![0, 1, 0, 0],
                vec![0, 0, 1, 1],
            ]
        );
    }

    #[test]
    fn test_step_state_matches_fixture_trajectory_start() {
        let matrix = build_companion_matrix(&[1, 0, 0, 1]);
        // (1,0,0,0) -> (0,0,0,1) -> (0,0,1,1), per the fixture.
        let s0 = vec![1, 0, 0, 0];
        let s1 = step_state(&s0, &matrix);
        assert_eq!(s1, vec![0, 0, 0, 1]);
        let s2 = step_state(&s1, &matrix);
        assert_eq!(s2, vec![0, 0, 1, 1]);
    }

    #[test]
    fn test_enumerate_cycles_on_degenerate_matrix_reports_pure_cycles_only() {
        // coefficients[0] == 0 makes row 0 of the companion matrix all
        // zeros, so the transition map is not a bijection -- some states
        // are transient "tails" feeding into a cycle rather than being
        // part of one themselves. This is exactly the documented
        // divergence from lfsr-seq's own semantics (see this module's
        // doc comment on enumerate_cycles): lfsr-seq fuses a tail into
        // the same reported sequence as the cycle it feeds into, while
        // this function reports pure cycles only and silently discards
        // tail states from its output (they are still marked visited
        // internally, just never reported as part of any cycle).
        //
        // Expected periods independently verified (not derived from this
        // function's own output): coefficients = [0,1,0,1], d=4, 16
        // total states. Hand-computed via the documented companion-matrix
        // convention and GF(2) state transitions: a length-1 cycle (the
        // all-zero fixed point) and a length-7 cycle, covering 8 of the
        // 16 states combined. The other 8 states are transient tails
        // feeding into these two cycles and must NOT appear in any
        // reported cycle.
        let cycles = enumerate_cycles(&[0, 1, 0, 1]);

        let mut periods: Vec<usize> = cycles.iter().map(|c| c.len()).collect();
        periods.sort();
        assert_eq!(periods, vec![1, 7]);

        let total_states_in_cycles: usize = cycles.iter().map(|c| c.len()).sum();
        assert_eq!(
            total_states_in_cycles, 8,
            "pure-cycle states (8) must be strictly fewer than the full \
             16-state space, confirming tail states were excluded, not \
             silently absorbed into a cycle's reported length"
        );

        // The all-zero state must be present as its own length-1 cycle
        // (a fixed point) -- same invariant as every other fixture,
        // degenerate or not.
        let zero_state = vec![0u8; 4];
        let zero_cycle = cycles
            .iter()
            .find(|c| c.contains(&zero_state))
            .expect("all-zero state must appear in some cycle");
        assert_eq!(zero_cycle.len(), 1);
    }

    // The four tests below assert panics from `debug_assert!`-based
    // precondition checks, which are compiled out entirely in release
    // builds (that is the whole point of using `debug_assert!` instead
    // of `assert!`: zero runtime cost in release). `cargo test --release`
    // is a normal, valid way to run this crate's test suite, so without
    // `cfg(debug_assertions)` these tests would silently FAIL under
    // `--release` (confirmed directly: an earlier version of this test
    // module, without this guard, failed exactly these 4 tests under
    // `cargo test --release`, each with "test did not panic as
    // expected"). Gating them to debug-assertions builds only means they
    // simply don't run under `--release`, rather than running and
    // failing there.
    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "GF(2) coefficient")]
    fn test_build_companion_matrix_panics_on_invalid_coefficient_value() {
        // GF(2) values must be 0 or 1 -- anything else is caller misuse,
        // not a value this function can meaningfully build a matrix for.
        build_companion_matrix(&[1, 2, 0, 1]);
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "state length")]
    fn test_step_state_panics_on_mismatched_state_length() {
        let matrix = build_companion_matrix(&[1, 0, 0, 1]);
        // matrix is 4x4, but state has only 2 elements.
        step_state(&[1, 0], &matrix);
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "GF(2) state value")]
    fn test_step_state_panics_on_invalid_state_value() {
        let matrix = build_companion_matrix(&[1, 0, 0, 1]);
        step_state(&[1, 0, 0, 2], &matrix);
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "MAX_DEGREE")]
    fn test_enumerate_cycles_panics_on_degree_above_max() {
        let coefficients = vec![1u8; MAX_DEGREE + 1];
        enumerate_cycles(&coefficients);
    }

    #[test]
    fn test_enumerate_cycles_accepts_degree_below_max() {
        // Confirms the bound only rejects degrees ABOVE MAX_DEGREE, not
        // a real degree well under it. Deliberately does not test
        // exactly at MAX_DEGREE itself (24): a real 2^24-state full
        // enumeration is slow (confirmed directly -- an earlier version
        // of this test ran at d=MAX_DEGREE and had to be killed after
        // exceeding a 120s timeout in a debug build). The rejection side
        // of the boundary (d = MAX_DEGREE + 1) is already covered by
        // test_enumerate_cycles_panics_on_degree_above_max, which panics
        // before any allocation and so stays fast; there is no equally
        // cheap way to prove the acceptance side exactly at MAX_DEGREE
        // without the slow full enumeration, so that exact boundary is
        // left unverified rather than covered by a test that doesn't
        // actually exercise real behavior.
        let cycles = enumerate_cycles(&[1, 0, 0, 1]);
        assert!(!cycles.is_empty());
    }

    #[test]
    fn test_degree_one_coefficients_gives_identity_matrix_and_two_fixed_points() {
        // d=1, coefficients=[1]: row 0 has no subdiagonal (i=0 is never
        // > 0), and column d-1=0 gets coefficients[0]=1 -- so the matrix
        // is the 1x1 identity [[1]]. Every state maps to itself under
        // the identity, so both possible states (0 and 1) are their own
        // length-1 fixed-point cycles, not one combined cycle.
        let matrix = build_companion_matrix(&[1]);
        assert_eq!(matrix, vec![vec![1]]);

        let cycles = enumerate_cycles(&[1]);
        let mut periods: Vec<usize> = cycles.iter().map(|c| c.len()).collect();
        periods.sort();
        assert_eq!(periods, vec![1, 1]);

        let total_states: usize = cycles.iter().map(|c| c.len()).sum();
        assert_eq!(total_states, 2, "all 2^1=2 states must be accounted for");
    }

    #[test]
    fn test_empty_coefficients_gives_one_trivial_cycle() {
        // d=0: the companion matrix is 0x0 (no rows, no columns -- the
        // for-loop in build_companion_matrix simply never iterates).
        // The state space 2^0=1 contains exactly one state: the empty
        // vector. That state trivially maps to itself (there are no
        // components to transition), forming one length-1 cycle.
        let matrix = build_companion_matrix(&[]);
        assert!(matrix.is_empty());

        let cycles = enumerate_cycles(&[]);
        assert_eq!(
            cycles.len(),
            1,
            "exactly one cycle for the one possible empty state"
        );
        assert_eq!(
            cycles[0].len(),
            1,
            "that cycle has period 1 (the empty state is its own fixed point)"
        );
        assert_eq!(
            cycles[0][0],
            Vec::<u8>::new(),
            "the one state in that cycle is the empty state vector"
        );
    }
}
