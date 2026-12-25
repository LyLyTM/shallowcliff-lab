"""Exact small-n census for shallow Clifford circuits and stabilizer-state
preparation on a line of qubits.

Model (defined by this lab, inspired by the abstract of arXiv:2612.39560;
the authors' constructions and proofs are NOT reproduced):

* A Clifford operator is represented modulo Pauli phases by its symplectic
  matrix over F_2 (action on Pauli X/Z generators).  Single-qubit Clifford
  gates are free (depth 0); a depth-1 layer is a matching of adjacent
  two-qubit gates.  Because single-qubit gates are free, every entangling
  gate on an edge is equivalent to CZ up to free locals (CNOT = (I x H) CZ
  (I x H)), and the edges of a matching are disjoint, so a layer is fully
  described by its matching.  Distances are computed by exact 0-1 BFS
  (locals cost 0, layers cost 1) with proper relaxation.
* A stabilizer state is represented modulo Pauli signs (Paulis are free
  single-qubit Cliffords) by its Lagrangian subspace of Pauli vectors
  (x|z) in F_2^{2n}, encoded by the reduced row echelon form of a basis.
  Preparation depth/count is the BFS distance from the |0...0> subspace.
* "Count" is the number of two-qubit gates (each gate its own layer);
  "depth" allows disjoint gates in one layer.  On a line with n <= 3 a
  matching has at most one edge, so depth == count there.
"""

from collections import deque
import itertools
import math


# ---------------------------------------------------------------- counts

def sp_order(n):
    """|Sp(2n, F_2)|: number of n-qubit Cliffords modulo Pauli phases."""
    out = 1 << (n * n)
    for k in range(1, n + 1):
        out *= (1 << (2 * k)) - 1
    return out


def stabilizer_subspaces(n):
    """Number of Lagrangian subspaces = stabilizer states modulo signs."""
    out = 1
    for k in range(1, n + 1):
        out *= (1 << k) + 1
    return out


def stabilizer_states(n):
    """Number of stabilizer states (including Pauli sign choices)."""
    return (1 << n) * stabilizer_subspaces(n)


def paper_bounds(n):
    """Depth bounds quoted in the abstract of arXiv:2612.39560."""
    return {
        "clifford": 6 * n,
        "clifford_perm": 5 * n,
        "clifford_prev": 7 * n - 4,
        "stab": n + (n + 1) // 2 + 3,
        "stab_perm": n + 3,
        "stab_prev": 2 * n - 2,
    }


def line_edges(n):
    return [(i, i + 1) for i in range(n - 1)]


def ring_edges(n):
    return line_edges(n) + [(n - 1, 0)] if n > 2 else line_edges(n)


def complete_edges(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def matchings(edges):
    """All nonempty matchings of the given edge list, as tuples of edges."""
    out = []

    def rec(i, used, cur):
        if i == len(edges):
            if cur:
                out.append(tuple(cur))
            return
        rec(i + 1, used, cur)
        a, b = edges[i]
        if a not in used and b not in used:
            cur.append((a, b))
            rec(i + 1, used | {a, b}, cur)
            cur.pop()

    rec(0, set(), [])
    return out


def counting_lower_bound(n, kind):
    """Smallest d not ruled out by counting circuits of depth d.

    A depth-d circuit has the form L_d E_d ... E_1 L_0 with L_i local
    Cliffords (6^n choices modulo Paulis) and E_i a matching layer
    (M choices including the empty matching, M = number of matchings of
    the path).  So at most 6^{n(d+1)} M^d distinct objects are reachable;
    the bound is the smallest d whose count reaches the total number of
    Cliffords (kind='clifford') or stabilizer subspaces (kind='stab').
    """
    total = sp_order(n) if kind == "clifford" else stabilizer_subspaces(n)
    m = len(matchings(line_edges(n))) + 1  # + empty matching
    d = 0
    while (6 ** (n * (d + 1))) * (m ** d) < total:
        d += 1
    return d


# ------------------------------------------------- stabilizer subspaces

def canon_subspace(rows, n):
    """Canonical code of the row space of `rows` (each a 2n-bit vector).

    Reduced row echelon form with pivots = highest set bits; the basis
    rows, sorted by decreasing pivot, are packed into one integer.
    """
    basis = [0] * (2 * n)
    for row in rows:
        while row:
            p = row.bit_length() - 1
            if basis[p]:
                row ^= basis[p]
            else:
                basis[p] = row
                break
    for q in range(2 * n - 1, -1, -1):
        bq = basis[q]
        if bq:
            for p in range(2 * n):
                if p != q and basis[p] and (basis[p] >> q) & 1:
                    basis[p] ^= bq
    code = 0
    w = 2 * n
    i = 0
    for p in range(2 * n - 1, -1, -1):
        if basis[p]:
            code |= basis[p] << (i * w)
            i += 1
    return code


def unpack_subspace(code, n):
    w = 2 * n
    mask = (1 << w) - 1
    return [(code >> (i * w)) & mask for i in range(n)]


def _row_gate_table(n, gate):
    """Table mapping a Pauli vector (x|z) to its image under conjugation
    by the given gate.  Gates: ('H',i), ('S',i), ('CZ',a,b), ('CNOT',c,t).
    """
    tab = []
    xmask = (1 << n) - 1
    for row in range(1 << (2 * n)):
        x = row & xmask
        z = row >> n
        kind = gate[0]
        if kind == "H":
            i = gate[1]
            xi = (x >> i) & 1
            zi = (z >> i) & 1
            x = (x & ~(1 << i)) | (zi << i)
            z = (z & ~(1 << i)) | (xi << i)
        elif kind == "S":
            i = gate[1]
            if (x >> i) & 1:
                z ^= 1 << i
        elif kind == "CZ":
            a, b = gate[1], gate[2]
            if (x >> b) & 1:
                z ^= 1 << a
            if (x >> a) & 1:
                z ^= 1 << b
        elif kind == "CNOT":
            c, t = gate[1], gate[2]
            if (x >> c) & 1:
                x ^= 1 << t
            if (z >> t) & 1:
                z ^= 1 << c
        else:
            raise ValueError(gate)
        tab.append(x | (z << n))
    return tab


def _transform_row(row, n, gate):
    x = row & ((1 << n) - 1)
    z = row >> n
    kind = gate[0]
    if kind == "H":
        i = gate[1]
        xi, zi = (x >> i) & 1, (z >> i) & 1
        x = (x & ~(1 << i)) | (zi << i)
        z = (z & ~(1 << i)) | (xi << i)
    elif kind == "S":
        if (x >> gate[1]) & 1:
            z ^= 1 << gate[1]
    elif kind == "CZ":
        a, b = gate[1], gate[2]
        if (x >> b) & 1:
            z ^= 1 << a
        if (x >> a) & 1:
            z ^= 1 << b
    elif kind == "CNOT":
        c, t = gate[1], gate[2]
        if (x >> c) & 1:
            x ^= 1 << t
        if (z >> t) & 1:
            z ^= 1 << c
    else:
        raise ValueError(gate)
    return x | (z << n)


def apply_gates_subspace(code, n, gates):
    rows = unpack_subspace(code, n)
    for gate in gates:
        rows = [_transform_row(r, n, gate) for r in rows]
    return canon_subspace(rows, n)


def zero_state_code(n):
    return canon_subspace([1 << (n + i) for i in range(n)], n)


def ghz_code(n):
    rows = [(1 << n) - 1] + [((1 << i) | (1 << (i + 1))) << n
                             for i in range(n - 1)]
    return canon_subspace(rows, n)


def graph_state_code(n, edges):
    rows = []
    for i in range(n):
        z = 0
        for a, b in edges:
            if a == i:
                z |= 1 << b
            if b == i:
                z |= 1 << a
        rows.append((1 << i) | (z << n))
    return canon_subspace(rows, n)


def bfs_stabilizer(n, edges, mode="depth", entangler="CZ"):
    """Exact BFS distances from |0...0> to every stabilizer subspace.

    mode='depth': one step = a matching layer.  mode='count': one step =
    a single two-qubit gate.  Single-qubit Cliffords (H, S per qubit)
    cost 0.  Returns dict code -> distance; unreachable subspaces (when
    the architecture is disconnected) are absent.
    """
    start = zero_state_code(n)
    dist = {start: 0}
    dq = deque([start])
    local_tabs = [_row_gate_table(n, g)
                  for g in [("H", i) for i in range(n)]
                  + [("S", i) for i in range(n)]]
    if mode == "depth":
        layers = matchings(edges)
    elif mode == "count":
        layers = [(e,) for e in edges]
    else:
        raise ValueError(mode)
    if entangler == "CZ":
        layer_tabs = [[_row_gate_table(n, ("CZ", a, b)) for a, b in layer]
                      for layer in layers]
    elif entangler == "CNOT":
        layer_tabs = [[_row_gate_table(n, ("CNOT", a, b)) for a, b in layer]
                      for layer in layers]
    else:
        raise ValueError(entangler)
    while dq:
        s = dq.popleft()
        d = dist[s]
        rows = unpack_subspace(s, n)
        for tab in local_tabs:
            t = canon_subspace([tab[r] for r in rows], n)
            if t not in dist or d < dist[t]:
                dist[t] = d
                dq.appendleft(t)
        for tabs in layer_tabs:
            rr = rows
            for tab in tabs:
                rr = [tab[r] for r in rr]
            t = canon_subspace(rr, n)
            if t not in dist or d + 1 < dist[t]:
                dist[t] = d + 1
                dq.append(t)
    return dist


def permute_subspace(code, n, perm, row_table=None):
    """Relabel qubits: new qubit i takes the role of old qubit perm[i]."""
    if row_table is None:
        row_table = _perm_row_table(n, perm)
    return canon_subspace([row_table[r] for r in unpack_subspace(code, n)], n)


def _perm_row_table(n, perm):
    tab = []
    xmask = (1 << n) - 1
    for row in range(1 << (2 * n)):
        x = row & xmask
        z = row >> n
        nx = nz = 0
        for i in range(n):
            if (x >> perm[i]) & 1:
                nx |= 1 << i
            if (z >> perm[i]) & 1:
                nz |= 1 << i
        tab.append(nx | (nz << n))
    return tab


# ------------------------------------------------------- Clifford group

def identity_matrix(n):
    w = 2 * n
    m = 0
    for r in range(2 * n):
        m |= (1 << r) << (r * w)
    return m


def matrix_rows(m, n):
    w = 2 * n
    mask = (1 << w) - 1
    return [(m >> (r * w)) & mask for r in range(2 * n)]


def apply_gate_matrix(m, n, gate):
    """Left-multiply symplectic matrix m by a gate (row operations).

    Rows 0..n-1 are x-rows, rows n..2n-1 are z-rows.
    H_i swaps rows i and n+i; S_i: row_{n+i} ^= row_i;
    CZ_{a,b}: row_{n+a} ^= row_b, row_{n+b} ^= row_a;
    CNOT_{c,t}: row_t ^= row_c, row_{n+c} ^= row_{n+t}.
    """
    w = 2 * n
    rows = matrix_rows(m, n)
    kind = gate[0]
    if kind == "H":
        i = gate[1]
        diff = rows[i] ^ rows[n + i]
        return m ^ (diff << (i * w)) ^ (diff << ((n + i) * w))
    if kind == "S":
        i = gate[1]
        return m ^ (rows[i] << ((n + i) * w))
    if kind == "CZ":
        a, b = gate[1], gate[2]
        return m ^ (rows[b] << ((n + a) * w)) ^ (rows[a] << ((n + b) * w))
    if kind == "CNOT":
        c, t = gate[1], gate[2]
        return m ^ (rows[c] << (t * w)) ^ (rows[n + t] << ((n + c) * w))
    raise ValueError(gate)


def gate_matrix(n, gates):
    m = identity_matrix(n)
    for gate in gates:
        m = apply_gate_matrix(m, n, gate)
    return m


def bfs_clifford(n, edges, free_locals=True, entangler="CZ"):
    """Exact BFS distances from identity to every symplectic matrix.

    One step = one two-qubit gate on an architecture edge (on a line with
    n <= 3 this equals depth, since matchings have at most one edge).
    H/S locals cost 0 if free_locals, else 1.
    """
    start = identity_matrix(n)
    dist = {start: 0}
    dq = deque([start])
    local_cost = 0 if free_locals else 1
    while dq:
        m = dq.popleft()
        d = dist[m]
        for i in range(n):
            for gate in (("H", i), ("S", i)):
                t = apply_gate_matrix(m, n, gate)
                nd = d + local_cost
                if t not in dist or nd < dist[t]:
                    dist[t] = nd
                    if free_locals:
                        dq.appendleft(t)
                    else:
                        dq.append(t)
        for a, b in edges:
            gate = ("CZ", a, b) if entangler == "CZ" else ("CNOT", a, b)
            t = apply_gate_matrix(m, n, gate)
            if t not in dist or d + 1 < dist[t]:
                dist[t] = d + 1
                dq.append(t)
    return dist


def left_local_canon(m, n):
    """Canonical representative under free locals applied on the left.

    Left locals act independently on each row pair (row_i, row_{n+i}) by
    SL(2, F_2); the orbit of a pair (u, v) is the six pairs below.
    """
    w = 2 * n
    rows = matrix_rows(m, n)
    out = 0
    for i in range(n):
        u, v = rows[i], rows[n + i]
        a, b = min([(u, v), (v, u), (u, u ^ v),
                    (u ^ v, v), (v, u ^ v), (u ^ v, u)])
        out |= a << (i * w)
        out |= b << ((n + i) * w)
    return out


def permute_matrix_rows(m, n, perm):
    """Left-multiply by a qubit permutation (final relabeling)."""
    w = 2 * n
    rows = matrix_rows(m, n)
    out = 0
    for i in range(n):
        out |= rows[perm[i]] << (i * w)
        out |= rows[n + perm[i]] << ((n + i) * w)
    return out


# ------------------------------------------------------- constructions

def cluster_circuit(n):
    """Layers preparing the path graph (cluster) state: H everywhere,
    then CZ on even edges, then CZ on odd edges.  Depth 2 for n >= 3."""
    layers = [[("H", i) for i in range(n)],
              [("CZ", i, i + 1) for i in range(0, n - 1, 2)],
              [("CZ", i, i + 1) for i in range(1, n - 1, 2)]]
    return [layer for layer in layers if layer]


def ghz_circuit(n):
    """Layers preparing GHZ by expanding an infected interval from the
    middle.  Returns (layers, two_qubit_depth)."""
    c = n // 2
    layers = [[("H", c)]]
    infected = {c}
    depth = 0
    while len(infected) < n:
        layer = []
        used = set()
        for i in range(n - 1):
            a, b = i, i + 1
            if (a in infected) == (b in infected):
                continue
            if a in used or b in used:
                continue
            src, dst = (a, b) if a in infected else (b, a)
            layer.append(("CNOT", src, dst))
            used.add(a)
            used.add(b)
        for _, dst in [(g[1], g[2]) for g in layer]:
            infected.add(dst)
        layers.append(layer)
        depth += 1
    return layers, depth


def run_circuit_subspace(n, layers):
    code = zero_state_code(n)
    for layer in layers:
        code = apply_gates_subspace(code, n, layer)
    return code


def bridge_cnot(c, t, mid):
    """CNOT c->t via intermediate qubit mid (bridge gate, 4 CNOTs,
    mid preserved)."""
    return [("CNOT", c, mid), ("CNOT", mid, t),
            ("CNOT", c, mid), ("CNOT", mid, t)]


def swap_gates(a, b):
    return [("CNOT", a, b), ("CNOT", b, a), ("CNOT", a, b)]


def mean(counter):
    total = sum(counter.values())
    return sum(k * v for k, v in counter.items()) / total
