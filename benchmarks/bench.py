"""Benchmark 10 bang cho shallowcliff-lab. Chay: python3 -m benchmarks.bench"""
import itertools
import time
from collections import Counter

from shallowcliff.core import (
    bfs_clifford, bfs_stabilizer, bridge_cnot, cluster_circuit,
    complete_edges, counting_lower_bound, gate_matrix, ghz_circuit, ghz_code,
    graph_state_code, left_local_canon, line_edges, mean, paper_bounds,
    permute_matrix_rows, permute_subspace, ring_edges, run_circuit_subspace,
    sp_order, stabilizer_states, stabilizer_subspaces, swap_gates,
    _perm_row_table,
)

CACHE = {}


def cliff(n, edges, **kw):
    key = ("cliff", n, tuple(edges), tuple(sorted(kw.items())))
    if key not in CACHE:
        CACHE[key] = bfs_clifford(n, edges, **kw)
    return CACHE[key]


def stab(n, edges, mode="depth", **kw):
    key = ("stab", n, tuple(edges), mode, tuple(sorted(kw.items())))
    if key not in CACHE:
        CACHE[key] = bfs_stabilizer(n, edges, mode, **kw)
    return CACHE[key]


def dist_str(counter):
    return "{" + ", ".join(f"{k}:{counter[k]}" for k in sorted(counter)) + "}"


def main():
    t0 = time.time()

    print("== Bang 1: so luong va can cua bai bao (arXiv:2612.39560) ==")
    for n in range(2, 11):
        b = paper_bounds(n)
        print(f"n={n} |Sp|={sp_order(n)} stab_subspaces="
              f"{stabilizer_subspaces(n)} stab_states={stabilizer_states(n)} "
              f"cliff<={b['clifford']} (perm {b['clifford_perm']}, "
              f"prev {b['clifford_prev']}) stab<={b['stab']} "
              f"(perm {b['stab_perm']}, prev {b['stab_prev']})")

    print("\n== Bang 2: Clifford census exact tren duong thang ==")
    for n in (2, 3):
        dist = cliff(n, line_edges(n))
        c = Counter(dist.values())
        print(f"n={n} total={len(dist)} dist={dist_str(c)} "
              f"max={max(c)} mean={mean(c):.4f} "
              f"paper6n={6*n} perm5n={5*n} prev={7*n-4}")

    print("\n== Bang 3: stabilizer census exact tren duong thang ==")
    for n in range(2, 6):
        dd = stab(n, line_edges(n), "depth")
        dc = stab(n, line_edges(n), "count")
        cd, cc = Counter(dd.values()), Counter(dc.values())
        saving = Counter(dc[s] - dd[s] for s in dd)
        print(f"n={n} total={len(dd)} depth={dist_str(cd)} "
              f"count={dist_str(cc)} maxdepth={max(cd)} maxcount={max(cc)} "
              f"meandepth={mean(cd):.4f} meancount={mean(cc):.4f} "
              f"saving={dist_str(saving)}")

    print("\n== Bang 4: kien truc duong thang / vong / day du ==")
    for label, edges in [("line", line_edges(3)), ("ring=all", ring_edges(3))]:
        dist = cliff(3, edges)
        c = Counter(dist.values())
        print(f"clifford n=3 {label}: max={max(c)} mean={mean(c):.4f} "
              f"dist={dist_str(c)}")
    for n in (4, 5):
        for label, edges in [("line", line_edges(n)), ("ring", ring_edges(n)),
                             ("complete", complete_edges(n))]:
            dd = stab(n, edges, "depth")
            c = Counter(dd.values())
            print(f"stab n={n} {label}: maxdepth={max(c)} "
                  f"meandepth={mean(c):.4f} dist={dist_str(c)}")

    print("\n== Bang 5: cho phep hoan vi qubit cuoi ==")
    dist = cliff(3, line_edges(3))
    perms3 = list(itertools.permutations(range(3)))
    pd = Counter(min(dist[permute_matrix_rows(m, 3, p)] for p in perms3)
                 for m in dist)
    print(f"clifford n=3 perm-allowed dist={dist_str(pd)} max={max(pd)} "
          f"mean={mean(pd):.4f}")
    for n in (4,):
        dd = stab(n, line_edges(n), "depth")
        perms = list(itertools.permutations(range(n)))
        tables = [_perm_row_table(n, p) for p in perms]
        pd = Counter(min(dd[permute_subspace(s, n, p, t)]
                         for p, t in zip(perms, tables)) for s in dd)
        print(f"stab n={n} perm-allowed depth dist={dist_str(pd)} "
              f"max={max(pd)} mean={mean(pd):.4f}")
    dd5 = stab(5, line_edges(5), "depth")
    hard5 = [s for s, d in dd5.items() if d == max(dd5.values())]
    perms5 = list(itertools.permutations(range(5)))
    tables5 = [_perm_row_table(5, p) for p in perms5]
    pd = Counter(min(dd5[permute_subspace(s, 5, p, t)]
                     for p, t in zip(perms5, tables5)) for s in hard5)
    print(f"stab n=5 hardest ({len(hard5)} states, depth "
          f"{max(dd5.values())}) perm-allowed depth {dist_str(pd)}")

    print("\n== Bang 6: cau truc ca kho nhat ==")
    for n in (2, 3):
        dist = cliff(n, line_edges(n))
        mx = max(dist.values())
        hard = [m for m, d in dist.items() if d == mx]
        print(f"clifford n={n} max={mx} hardest={len(hard)} "
              f"left-local classes among hardest="
              f"{len(set(left_local_canon(m, n) for m in hard))} "
              f"total left-local classes="
              f"{len(set(left_local_canon(m, n) for m in dist))}")
    dc5 = stab(5, line_edges(5), "count")
    print(f"stab n=5 hardest depth states: count dist="
          f"{dist_str(Counter(dc5[s] for s in hard5))}")
    hardc = [s for s, d in dc5.items() if d == max(dc5.values())]
    print(f"stab n=5 hardest count ({max(dc5.values())}) states="
          f"{len(hardc)} their depth dist="
          f"{dist_str(Counter(dd5[s] for s in hardc))}")

    print("\n== Bang 7: ho trang thai dac biet + construction lon ==")
    for n in range(2, 6):
        dd = stab(n, line_edges(n), "depth")
        dc = stab(n, line_edges(n), "count")
        fams = {
            "GHZ": ghz_code(n),
            "cluster": graph_state_code(n, line_edges(n)),
            "cycle": graph_state_code(n, ring_edges(n)),
            "star": graph_state_code(n, [(0, i) for i in range(1, n)]),
            "complete": graph_state_code(n, complete_edges(n)),
        }
        print(f"n={n} " + " ".join(
            f"{k}=(d{dd[v]},c{dc[v]})" for k, v in fams.items()))
    for n in range(2, 13):
        layers, depth = ghz_circuit(n)
        assert run_circuit_subspace(n, layers) == ghz_code(n)
        assert run_circuit_subspace(
            n, cluster_circuit(n)) == graph_state_code(n, line_edges(n))
    print("construction verified n=2..12: cluster depth=2 (n>=3), "
          "GHZ depth=ceil(n/2): " +
          ", ".join(f"n{n}:{ghz_circuit(n)[1]}" for n in range(2, 13)))

    print("\n== Bang 8: routing cong xa ==")
    dist3 = cliff(3, line_edges(3))
    for name, gates in [("CZ02", [("CZ", 0, 2)]),
                        ("CNOT02", [("CNOT", 0, 2)]),
                        ("SWAP01", swap_gates(0, 1)),
                        ("SWAP02", swap_gates(0, 1) + swap_gates(1, 2)
                         + swap_gates(0, 1))]:
        print(f"n=3 {name}: exact distance={dist3[gate_matrix(3, gates)]}")
    assert gate_matrix(3, bridge_cnot(0, 2, 1)) == gate_matrix(
        3, [("CNOT", 0, 2)])
    print("bridge CNOT02 via qubit1: 4 CNOT, exact (optimal by census)")
    # n=4 constructions for CNOT03
    bridge_seq = (bridge_cnot(0, 2, 1) + [("CNOT", 2, 3)]
                  + bridge_cnot(0, 2, 1) + [("CNOT", 2, 3)])
    assert gate_matrix(4, bridge_seq) == gate_matrix(4, [("CNOT", 0, 3)])
    swap_seq = (swap_gates(0, 1) + swap_gates(1, 2) + [("CNOT", 2, 3)]
                + swap_gates(1, 2) + swap_gates(0, 1))
    assert gate_matrix(4, swap_seq) == gate_matrix(4, [("CNOT", 0, 3)])
    print(f"n=4 CNOT03 constructions verified: bridge-recursive "
          f"{len(bridge_seq)} CNOT, swap-route {len(swap_seq)} CNOT")

    print("\n== Bang 9: can duoi dem (counting) vs can bai bao ==")
    for n in range(2, 13):
        b = paper_bounds(n)
        print(f"n={n} counting cliff>={counting_lower_bound(n, 'clifford')} "
              f"(paper <={b['clifford']}) counting stab>="
              f"{counting_lower_bound(n, 'stab')} (paper <={b['stab']})")

    print("\n== Bang 10: ablation ==")
    a = stab(4, line_edges(4), "depth", entangler="CZ")
    b = stab(4, line_edges(4), "depth", entangler="CNOT")
    print(f"stab n=4 CZ-only == CNOT-only distances: {a == b}")
    a = cliff(2, line_edges(2), entangler="CZ")
    b = cliff(2, line_edges(2), entangler="CNOT")
    print(f"clifford n=2 CZ-only == CNOT-only distances: {a == b}")
    paid = cliff(3, line_edges(3), free_locals=False)
    c = Counter(paid.values())
    print(f"clifford n=3 locals paid (H/S cost1): max={max(c)} "
          f"mean={mean(c):.4f} dist={dist_str(c)}")
    broken = [(0, 1), (1, 2), (3, 4)]
    dd = stab(5, broken, "depth")
    print(f"stab n=5 broken middle edge: reachable={len(dd)}/"
          f"{stabilizer_subspaces(5)} ({len(dd)/stabilizer_subspaces(5):.4f}) "
          f"maxdepth reachable={max(dd.values())}")
    dist_broken = cliff(3, [(0, 1)])
    print(f"clifford n=3 one edge only: reachable={len(dist_broken)}/"
          f"{sp_order(3)} ({len(dist_broken)/sp_order(3):.4f})")

    print(f"\nTong thoi gian: {time.time() - t0:.1f} giay")


if __name__ == "__main__":
    main()
