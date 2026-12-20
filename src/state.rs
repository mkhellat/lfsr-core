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
pub fn build_companion_matrix(coefficients: &[u8]) -> Vec<Vec<u8>> {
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
pub fn step_state(state: &[u8], matrix: &[Vec<u8>]) -> Vec<u8> {
    let d = matrix.len();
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
/// `coefficients` vector, partitioning it into disjoint cycles.
///
/// Walks every state exactly once (visited-set tracking, O(n) over the
/// state space), matching the semantics `lfsr-seq`'s own
/// `lfsr_sequence_mapper` / the fixture-generation script used.
pub fn enumerate_cycles(coefficients: &[u8]) -> Vec<Vec<Vec<u8>>> {
    let d = coefficients.len();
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
}
