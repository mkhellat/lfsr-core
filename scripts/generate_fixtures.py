#!/usr/bin/env python3
"""Generate lfsr-core's reference-vector test fixtures.

Builds each case's companion matrix using lfsr-seq's own,
already-verified `build_state_update_matrix` (via its SageMath
`GF`/`VectorSpace` types), then walks the state space here to
partition it into cycles -- the state-space enumeration itself is a
local re-implementation, not a call into lfsr-seq's own
`lfsr_sequence_mapper`/cycle-detection code.

This is a dev-tool, NOT part of lfsr-core's own build or test path --
lfsr-core has no runtime dependency on lfsr-seq. It exists so that adding
new fixture cases (e.g. for a future GF(2^n), n>1 state-transition
implementation, or a degenerate-matrix case) doesn't require rewriting
this logic from scratch each time, the way the original v1 fixtures'
generator was lost after being written only in a throwaway scratchpad
file during v1 development.

Usage (run from a machine with a working lfsr-seq dev environment set up,
i.e. `make install-dev` already run inside lfsr-seq/app):

    python3 scripts/generate_fixtures.py /path/to/lfsr-seq > tests/fixtures/state_transitions.json

The lfsr-seq path argument should point at the root of an lfsr-seq
checkout (the directory containing `app/`), with that checkout's own
`app/.venv` already created and able to import `sage` (see lfsr-seq's own
CLAUDE.md "SageMath Dependency" section) -- this script does not create
or manage that virtualenv itself, since lfsr-core intentionally has no
dependency on lfsr-seq's dev tooling beyond this one-off generation step.
"""

import argparse
import json
import sys
from pathlib import Path

# The default test cases shipped in v1's tests/fixtures/state_transitions.json
# -- reused from lfsr-seq's own tests/test_cross_check_external.py, where
# they are already independently triple-verified correct (see that file's
# own module docstring), so this script doesn't need to re-derive new
# "known-correct" cases from scratch for the common case of regenerating
# the same fixtures (e.g. after a change to lfsr-seq's own core.py).
DEFAULT_TEST_CASES = [
    {"coeffs": [1, 0, 0, 1], "gf_order": 2},  # x^4+x^3+1, primitive, period 15
    {"coeffs": [1, 1, 0, 0], "gf_order": 2},  # x^4+x+1, primitive, period 15
    {"coeffs": [1, 1, 1, 1], "gf_order": 2},  # irreducible, not primitive, period 5
]


def generate_fixtures(lfsr_seq_app_path: Path, test_cases: list) -> list:
    """Generate fixture data by running lfsr-seq's own companion-matrix
    construction and state-transition logic against each test case,
    enumerating the full state space into disjoint cycles.

    Imports lfsr-seq's modules lazily (inside this function, not at
    module scope) so that this script's own --help/argument-parsing
    works even without lfsr-seq's dev environment set up -- the import
    only needs to succeed once the caller has pointed sys.path at a real
    lfsr-seq checkout.
    """
    sys.path.insert(0, str(lfsr_seq_app_path / "src"))

    from lfsr.core import build_state_update_matrix
    from lfsr.sage_imports import GF, VectorSpace

    fixtures = []
    for case in test_cases:
        coeffs = case["coeffs"]
        gf_order = case["gf_order"]
        d = len(coeffs)
        C, _ = build_state_update_matrix(coeffs, gf_order)

        # Walk the full state space, recording every cycle (same
        # semantics as lfsr-seq's own lfsr_sequence_mapper enumeration --
        # but done directly here, simply, for fixture-generation purposes
        # rather than depending on that function's own internal
        # bookkeeping/progress-bar machinery).
        V = VectorSpace(GF(gf_order), d)
        all_states = [tuple(int(x) for x in v) for v in V]
        visited = set()
        cycles = []
        for start in all_states:
            if start in visited:
                continue
            cycle = []
            s = start
            while s not in visited:
                visited.add(s)
                cycle.append(s)
                # S_next = S_current * C
                s_vec = V(list(s))
                s_next_vec = s_vec * C
                s = tuple(int(x) for x in s_next_vec)
            cycles.append(cycle)

        fixtures.append(
            {
                "coefficients": coeffs,
                "gf_order": gf_order,
                "cycles": [[list(state) for state in cycle] for cycle in cycles],
                "cycle_periods": [len(cycle) for cycle in cycles],
            }
        )

    return fixtures


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "lfsr_seq_path",
        type=Path,
        help="Path to an lfsr-seq checkout root (the directory containing app/)",
    )
    args = parser.parse_args()

    lfsr_seq_app_path = args.lfsr_seq_path / "app"
    if not (lfsr_seq_app_path / "src" / "lfsr" / "core.py").exists():
        parser.error(
            f"{args.lfsr_seq_path} does not look like an lfsr-seq checkout "
            f"(expected {lfsr_seq_app_path / 'src' / 'lfsr' / 'core.py'} to exist)"
        )

    fixtures = generate_fixtures(lfsr_seq_app_path, DEFAULT_TEST_CASES)
    print(json.dumps(fixtures, indent=2))


if __name__ == "__main__":
    main()
