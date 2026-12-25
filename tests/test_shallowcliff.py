import itertools
import random
import unittest
from collections import Counter

from shallowcliff.core import (
    apply_gate_matrix, apply_gates_subspace, bfs_clifford, bfs_stabilizer,
    bridge_cnot, canon_subspace, cluster_circuit, complete_edges,
    counting_lower_bound, gate_matrix, ghz_circuit, ghz_code,
    graph_state_code, identity_matrix, left_local_canon, line_edges,
    matchings, paper_bounds, permute_matrix_rows, permute_subspace,
    ring_edges, run_circuit_subspace, sp_order, stabilizer_states,
    stabilizer_subspaces, swap_gates, zero_state_code,
)


def symp(a, b, n):
    xa, za = a & ((1 << n) - 1), a >> n
    xb, zb = b & ((1 << n) - 1), b >> n
    return (bin(xa & zb).count("1") + bin(za & xb).count("1")) % 2


class TestCounts(unittest.TestCase):
    def test_sp_order(self):
        self.assertEqual([sp_order(n) for n in (1, 2, 3)],
                         [6, 720, 1451520])

    def test_stabilizer_counts(self):
        self.assertEqual([stabilizer_subspaces(n) for n in (1, 2, 3, 4, 5)],
                         [3, 15, 135, 2295, 75735])
        self.assertEqual(stabilizer_states(2), 60)

    def test_paper_bounds(self):
        b = paper_bounds(5)
        self.assertEqual((b["clifford"], b["clifford_perm"], b["stab"],
                          b["stab_perm"], b["stab_prev"]),
                         (30, 25, 11, 8, 8))

    def test_matchings_path(self):
        self.assertEqual(len(matchings(line_edges(5))), 7)
        self.assertEqual(len(matchings(line_edges(3))), 2)


class TestSubspace(unittest.TestCase):
    def test_canon_row_ops_invariant(self):
        rng = random.Random(7)
        for _ in range(200):
            rows = [rng.randrange(64) for _ in range(3)]
            if len(set(rows)) < 3 or 0 in rows:
                continue
            c = canon_subspace(rows, 3)
            self.assertEqual(c, canon_subspace(
                [rows[0], rows[0] ^ rows[1], rows[2]], 3))
            self.assertEqual(c, canon_subspace(rows[::-1], 3))

    def test_lagrangian_count_n2(self):
        lag = set()
        for a in range(1, 16):
            for b in range(1, 16):
                if a < b and symp(a, b, 2) == 0:
                    lag.add(canon_subspace([a, b], 2))
        self.assertEqual(len(lag), 15)

    def test_gate_tables_preserve_symplectic(self):
        # via subspace action on basis pairs: H, S, CZ, CNOT are symplectic
        from shallowcliff.core import _row_gate_table
        for gate in [("H", 0), ("S", 1), ("CZ", 0, 1), ("CNOT", 1, 0)]:
            tab = _row_gate_table(2, gate)
            for a in range(16):
                for b in range(16):
                    self.assertEqual(symp(tab[a], tab[b], 2), symp(a, b, 2))


class TestBfsStabilizer(unittest.TestCase):
    def test_census_n2_n3(self):
        for n, total, mx in [(2, 15, 1), (3, 135, 3)]:
            dd = bfs_stabilizer(n, line_edges(n), "depth")
            dc = bfs_stabilizer(n, line_edges(n), "count")
            self.assertEqual(len(dd), total)
            self.assertEqual(max(dd.values()), mx)
            # line matchings have <=1 edge for n<=3: depth == count
            self.assertEqual(dd, dc)

    def test_census_n4(self):
        dd = bfs_stabilizer(4, line_edges(4), "depth")
        dc = bfs_stabilizer(4, line_edges(4), "count")
        self.assertEqual(len(dd), 2295)
        self.assertEqual(sorted(Counter(dd.values()).items()),
                         [(0, 81), (1, 198), (2, 810), (3, 1134), (4, 72)])
        self.assertEqual(max(dc.values()), 5)

    def test_cnot_only_equals_cz_only(self):
        a = bfs_stabilizer(4, line_edges(4), "depth", entangler="CZ")
        b = bfs_stabilizer(4, line_edges(4), "depth", entangler="CNOT")
        self.assertEqual(a, b)

    def test_broken_edge_unreachable(self):
        dd = bfs_stabilizer(4, [(0, 1), (2, 3)], "depth")
        self.assertLess(len(dd), 2295)
        self.assertNotIn(ghz_code(4), dd)

    def test_families_n4(self):
        dd = bfs_stabilizer(4, line_edges(4), "depth")
        self.assertEqual(dd[ghz_code(4)], 2)
        self.assertEqual(dd[graph_state_code(4, line_edges(4))], 2)
        self.assertEqual(dd[graph_state_code(4, ring_edges(4))], 3)


class TestBfsClifford(unittest.TestCase):
    def test_census_n2(self):
        dist = bfs_clifford(2, line_edges(2))
        self.assertEqual(len(dist), 720)
        self.assertEqual(sorted(Counter(dist.values()).items()),
                         [(0, 36), (1, 324), (2, 324), (3, 36)])

    def test_cnot_only_equals_cz_only(self):
        a = bfs_clifford(2, line_edges(2), entangler="CZ")
        b = bfs_clifford(2, line_edges(2), entangler="CNOT")
        self.assertEqual(a, b)

    def test_no_free_locals_costs_more(self):
        free = bfs_clifford(2, line_edges(2), free_locals=True)
        paid = bfs_clifford(2, line_edges(2), free_locals=False)
        self.assertTrue(all(paid[m] >= free[m] for m in free))
        self.assertGreater(max(paid.values()), max(free.values()))

    def test_bridge_and_swap(self):
        self.assertEqual(gate_matrix(3, bridge_cnot(0, 2, 1)),
                         gate_matrix(3, [("CNOT", 0, 2)]))
        self.assertEqual(gate_matrix(3, swap_gates(0, 1) + [("CZ", 1, 2)]
                                     + swap_gates(0, 1)),
                         gate_matrix(3, [("CZ", 0, 2)]))

    def test_left_local_canon_orbit(self):
        m = gate_matrix(3, [("CZ", 0, 1), ("H", 2), ("CNOT", 1, 2)])
        c = left_local_canon(m, 3)
        for gate in [("H", 0), ("S", 1), ("H", 2)]:
            self.assertEqual(left_local_canon(
                apply_gate_matrix(m, 3, gate), 3), c)

    def test_permute_matrix_rows(self):
        # left permutation permutes rows only (output relabeling)
        p = permute_matrix_rows(identity_matrix(3), 3, (2, 1, 0))
        from shallowcliff.core import matrix_rows
        rows = matrix_rows(p, 3)
        self.assertEqual(rows[0], 1 << 2)
        self.assertEqual(rows[3], 1 << 5)


class TestConstructions(unittest.TestCase):
    def test_cluster_depth2(self):
        for n in range(3, 13):
            code = run_circuit_subspace(n, cluster_circuit(n))
            self.assertEqual(code, graph_state_code(n, line_edges(n)))

    def test_ghz_construction(self):
        for n in range(2, 13):
            layers, depth = ghz_circuit(n)
            self.assertEqual(depth, (n + 1) // 2)
            self.assertEqual(run_circuit_subspace(n, layers), ghz_code(n))

    def test_counting_bound_below_exact(self):
        # counting bound must not exceed the exact maxima found by BFS
        self.assertLessEqual(counting_lower_bound(3, "clifford"), 7)
        self.assertLessEqual(counting_lower_bound(5, "stab"), 5)
        self.assertGreaterEqual(counting_lower_bound(10, "clifford"),
                                counting_lower_bound(5, "clifford"))


if __name__ == "__main__":
    unittest.main()
