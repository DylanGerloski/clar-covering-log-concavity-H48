#!/usr/bin/env python3
"""Check of the counterexample to the log-concave conjecture for Clar covering polynomials.

Standard library only. Usage: python3 verify.py

The program does these steps.
1. It builds the graph of the system C52 from the 52 centres of its hexagons.
2. It checks that C52 is a hexagonal system (connected, no hole, catacondensed).
3. It calculates the Clar covering polynomial with three different methods.
4. It checks the methods against known polynomials of small benzenoids.
5. It prints the failure of log-concavity.

Coordinates. The points of the triangular lattice are pairs (a, b) of integers. The six unit
vectors are UNIT. The points with 3 | a - b are the centres of the hexagons. The other points are
the vertices of the hexagonal lattice. The hexagon with centre c has the corners c + d, d in UNIT.
"""
import functools
import sys
from fractions import Fraction
from itertools import combinations

UNIT = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
CELLDIR = [(2, -1), (1, 1), (-1, 2), (-2, 1), (-1, -1), (1, -2)]

# The 52 centres of the hexagons of the counterexample. The index of a hexagon is its position.
C52 = [(-5, 4), (-3, 3), (-2, 1), (0, 0), (-3, 0), (1, 1), (-2, -2), (3, 0), (4, 1), (6, 0),
       (3, 3), (7, 1), (7, -2), (1, 4), (9, 0), (6, 3), (9, -3), (6, -3), (0, 6), (10, 1),
       (7, 4), (10, -5), (7, -5), (-2, 7), (12, 0), (6, 6), (12, -6), (6, -6), (-3, 9), (-3, 6),
       (13, 1), (7, 7), (13, -8), (7, -8), (-5, 10), (-5, 7), (15, 0), (12, 3), (9, 6), (6, 9),
       (15, -9), (12, -9), (9, -9), (6, -9), (16, 1), (13, 4), (10, 7), (7, 10), (16, -8),
       (13, -11), (10, -11), (4, -8)]


def add(p, d):
    return (p[0] + d[0], p[1] + d[1])


def corners(c):
    return [add(c, d) for d in UNIT]


class System:
    """The graph of a set of hexagons, given by the centres."""

    def __init__(self, cells):
        self.cells = sorted(cells)
        assert len(set(self.cells)) == len(self.cells)
        assert all((a - b) % 3 == 0 for a, b in self.cells)
        vs = set()
        es = set()
        for c in self.cells:
            cs = corners(c)
            vs.update(cs)
            for i in range(6):
                u, v = cs[i], cs[(i + 1) % 6]
                es.add((min(u, v), max(u, v)))
        # Order of the vertices: hexagon by hexagon along a depth-first walk over the hexagons.
        # This order keeps the number of states of the transfer method small.
        cellset = set(self.cells)
        order = []
        seen = set()
        todo = [self.cells[0]]
        while todo:
            c = todo.pop()
            if c in seen:
                continue
            seen.add(c)
            order.append(c)
            for d in CELLDIR:
                if add(c, d) in cellset and add(c, d) not in seen:
                    todo.append(add(c, d))
        order += [c for c in self.cells if c not in seen]
        self.verts = []
        for c in order:
            for v in corners(c):
                if v not in self.verts:
                    self.verts.append(v)
        assert set(self.verts) == vs
        self.vid = {v: i for i, v in enumerate(self.verts)}
        self.edges = sorted(es)
        self.n = len(self.verts)
        self.nb = [[] for _ in range(self.n)]
        for u, v in self.edges:
            self.nb[self.vid[u]].append(self.vid[v])
            self.nb[self.vid[v]].append(self.vid[u])
        self.hexv = [[self.vid[v] for v in corners(c)] for c in self.cells]
        self.hmask = [sum(1 << v for v in h) for h in self.hexv]

    def cells_connected(self):
        cs = set(self.cells)
        seen = {self.cells[0]}
        todo = [self.cells[0]]
        while todo:
            c = todo.pop()
            for d in CELLDIR:
                x = add(c, d)
                if x in cs and x not in seen:
                    seen.add(x)
                    todo.append(x)
        return len(seen) == len(cs)

    def euler(self):
        return self.n - len(self.edges) + len(self.cells)

    def no_hole_by_flood_fill(self):
        """Direct test: the cells outside the system form one connected region."""
        cs = set(self.cells)
        lo = min(min(a, b) for a, b in cs) - 4
        hi = max(max(a, b) for a, b in cs) + 4
        box = {(a, b) for a in range(lo, hi + 1) for b in range(lo, hi + 1) if (a - b) % 3 == 0}
        out = box - cs
        start = min(out)
        seen = {start}
        todo = [start]
        while todo:
            c = todo.pop()
            for d in CELLDIR:
                x = add(c, d)
                if x in out and x not in seen:
                    seen.add(x)
                    todo.append(x)
        return len(seen) == len(out)

    def catacondensed(self):
        """No three hexagons have a common vertex."""
        cnt = [0] * self.n
        for h in self.hexv:
            for v in h:
                cnt[v] += 1
        return max(cnt) <= 2

    def no_three_in_line(self):
        cs = set(self.cells)
        return not any(add(c, d) in cs and add(add(c, d), d) in cs for c in cs for d in CELLDIR)

    def graph_is_induced(self):
        """Each pair of vertices at distance 1 is an edge of the graph."""
        vs = set(self.verts)
        es = set(self.edges)
        for v in self.verts:
            for d in UNIT:
                w = add(v, d)
                if w in vs and (min(v, w), max(v, w)) not in es:
                    return False
        return True

    def unit_pairs_without_edge(self):
        """The number of pairs of vertices at distance 1 that are not joined by an edge."""
        vs = set(self.verts)
        es = set(self.edges)
        return sum(1 for v in self.verts for d in UNIT
                   if add(v, d) in vs and v < add(v, d) and (v, add(v, d)) not in es)

    def six_cycles(self):
        """The number of cycles of length 6 of the graph."""
        count = 0

        def walk(start, path):
            nonlocal count
            v = path[-1]
            for w in self.nb[v]:
                if len(path) == 6:
                    if w == start:
                        count += 1
                elif w not in path:
                    walk(start, path + [w])

        for v in range(self.n):
            walk(v, [v])
        return count // 12

    def bipartition(self):
        col = [-1] * self.n
        col[0] = 0
        todo = [0]
        while todo:
            v = todo.pop()
            for w in self.nb[v]:
                if col[w] < 0:
                    col[w] = 1 - col[v]
                    todo.append(w)
                else:
                    assert col[w] != col[v]
        assert min(col) >= 0
        return col

    # Method 1. Transfer over the vertices in sorted order. State: the set of covered vertices.
    def clar_transfer(self):
        layer = {0: [1]}
        for v in range(self.n):
            nxt = {}

            def put(m, p, shift):
                q = nxt.get(m)
                p = [0] * shift + p
                if q is None:
                    nxt[m] = p
                else:
                    if len(q) < len(p):
                        q, p = p, q
                    q = q[:]
                    for i, x in enumerate(p):
                        q[i] += x
                    nxt[m] = q

            bit = 1 << v
            for m, p in layer.items():
                if m & bit:
                    put(m, p, 0)
                    continue
                for w in self.nb[v]:
                    if w > v and not m >> w & 1:
                        put(m | bit | 1 << w, p, 0)
                for hm in self.hmask:
                    if hm & bit and hm & m == 0 and hm & (bit - 1) == 0:
                        put(m | hm, p, 1)
            layer = nxt
        full = (1 << self.n) - 1
        return layer.get(full, [0])

    # Method 2. Brute force without memory. Only for small systems.
    def clar_brute(self):
        res = {}

        def matchings(free):
            if not free:
                return 1
            v = min(free)
            t = 0
            for w in self.nb[v]:
                if w in free:
                    t += matchings(free - {v, w})
            return t

        h = len(self.cells)
        for k in range(h + 1):
            for sub in combinations(range(h), k):
                used = 0
                ok = True
                for i in sub:
                    if used & self.hmask[i]:
                        ok = False
                        break
                    used |= self.hmask[i]
                if not ok:
                    continue
                free = frozenset(v for v in range(self.n) if not used >> v & 1)
                c = matchings(free)
                if c:
                    res[k] = res.get(k, 0) + c
        d = max(res) if res else 0
        return [res.get(k, 0) for k in range(d + 1)]

    # Method 3. Number of perfect matchings as a determinant (all inner faces are hexagons).
    def kekule_count_det(self, removed_mask=0):
        col = self.bipartition()
        A = [v for v in range(self.n) if col[v] == 0 and not removed_mask >> v & 1]
        B = [v for v in range(self.n) if col[v] == 1 and not removed_mask >> v & 1]
        if len(A) != len(B):
            return 0
        pos = {v: i for i, v in enumerate(B)}
        M = [[0] * len(B) for _ in A]
        for i, v in enumerate(A):
            for w in self.nb[v]:
                if w in pos:
                    M[i][pos[w]] = 1
        return abs(det_bareiss(M))

    def disjoint_sets_of_size(self, k):
        """All sets of k pairwise disjoint hexagons, as lists of indices."""
        h = len(self.cells)
        conflict = [0] * h
        for i in range(h):
            for j in range(h):
                if i != j and self.hmask[i] & self.hmask[j]:
                    conflict[i] |= 1 << j
        sfx = [independence_bound(conflict, (1 << h) - (1 << i)) for i in range(h + 1)]
        out = []

        def rec(i, chosen, banned):
            if len(chosen) == k:
                out.append(list(chosen))
                return
            if len(chosen) + sfx[i] < k:
                return
            if not banned >> i & 1:
                chosen.append(i)
                rec(i + 1, chosen, banned | conflict[i])
                chosen.pop()
            rec(i + 1, chosen, banned)

        rec(0, [], 0)
        return out

    def clar_coefficient_det(self, k):
        t = 0
        for s in self.disjoint_sets_of_size(k):
            m = 0
            for i in s:
                m |= self.hmask[i]
            t += self.kekule_count_det(m)
        return t


def independence_bound(nbr, mask):
    """An upper bound for the size of a set of pairwise nonadjacent vertices inside `mask`.
    `nbr[i]` is the bit mask of the neighbours of the vertex i. The bound is exact for a forest."""
    count = 0
    while mask:
        pick = None
        for i in range(mask.bit_length()):
            if mask >> i & 1 and bin(nbr[i] & mask).count('1') <= 1:
                pick = i
                break
        if pick is None:
            pick = mask.bit_length() - 1
            mask &= ~(1 << pick)
        else:
            mask &= ~(1 << pick | nbr[pick])
        count += 1
    return count


def det_bareiss(M):
    n = len(M)
    if n == 0:
        return 1
    M = [row[:] for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    M[k], M[i] = M[i], M[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def axial(cells):
    """Axial cell coordinates (q, r) to the centre (2q + r, r - q)."""
    return [(2 * q + r, r - q) for q, r in cells]


def log_concave_failures(a):
    return [i for i in range(1, len(a) - 1) if a[i] * a[i] < a[i - 1] * a[i + 1]]


def poly_str(a):
    return ' + '.join('%d x^%d' % (c, i) for i, c in reversed(list(enumerate(a))))


SMALL = {
    'benzene': ([(0, 0)], [2, 1]),
    'naphthalene': ([(0, 0), (1, 0)], [3, 2]),
    'anthracene': ([(0, 0), (1, 0), (2, 0)], [4, 3]),
    'phenanthrene': ([(0, 0), (1, 0), (1, 1)], [5, 5, 1]),
    'triphenylene': ([(0, 0), (1, 0), (-1, 1), (0, -1)], [9, 13, 6, 1]),
    'pyrene': ([(0, 0), (1, 0), (0, 1), (1, -1)], [6, 6, 1]),
    'coronene': ([(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)], [20, 32, 15, 2]),
}


def main():
    global print
    print = functools.partial(print, flush=True)
    ok = True
    print('Small benzenoids: brute force, transfer method, value from the literature')
    for name, (cells, known) in SMALL.items():
        s = System(axial(cells))
        b = s.clar_brute()
        t = s.clar_transfer()
        d = [s.clar_coefficient_det(k) for k in range(len(known))]
        good = b == t == known == d and s.kekule_count_det() == known[0]
        ok &= good
        print('  %-13s %-28s %s' % (name, poly_str(b), 'OK' if good else 'MISMATCH'))

    if len(sys.argv) > 1:
        import ast
        with open(sys.argv[1], encoding='utf-8') as f:
            cells = [tuple(c) for c in ast.literal_eval(f.read())]
    else:
        cells = C52
    is_c52 = sorted(cells) == sorted(C52)
    s = System(cells)
    print('System%s: hexagons %d, vertices %d, edges %d'
          % (' (C52)' if is_c52 else '', len(s.cells), s.n, len(s.edges)))
    hexsys = [
        ('cells connected', s.cells_connected()),
        ('V - E + h = 1', s.euler() == 1),
        ('no hole (flood fill of the complement)', s.no_hole_by_flood_fill()),
    ]
    family = [
        ('catacondensed (no vertex in three hexagons)', s.catacondensed()),
        ('no three hexagons in a line', s.no_three_in_line()),
        ('degrees are 2 or 3', all(len(x) in (2, 3) for x in s.nb)),
    ]
    for name, val in hexsys:
        ok &= val
        print('  %-48s %s' % (name, 'OK' if val else 'FAIL'))
    for name, val in family:
        if is_c52:
            ok &= val
        print('  %-48s %s' % (name, val))

    pairs = s.unit_pairs_without_edge()
    cyc = s.six_cycles()
    ok &= cyc == len(s.cells)
    if is_c52:
        ok &= pairs == 15
    print('  Pairs of vertices at distance 1 without an edge: %d' % pairs)
    print('  Cycles of length 6 in the graph: %d (expected %d, the hexagons) %s'
          % (cyc, len(s.cells), 'OK' if cyc == len(s.cells) else 'FAIL'))
    cs = set(s.cells)
    deg = [sum(add(c, d) in cs for d in CELLDIR) for c in s.cells]
    tree = sum(deg) == 2 * (len(cs) - 1)
    if is_c52:
        ok &= tree
    print('  The graph of adjacent hexagons is a tree: %s. Degrees: %s'
          % (tree, {d: deg.count(d) for d in sorted(set(deg))}))
    z = s.clar_transfer()
    print('Clar covering polynomial (transfer method), coefficients c_0 .. c_%d:' % (len(z) - 1))
    print(' ', z)
    k = s.kekule_count_det()
    print('Number of Kekule structures as a determinant: %d (c_0 = %d) %s'
          % (k, z[0], 'OK' if k == z[0] else 'MISMATCH'))
    ok &= k == z[0] and k > 0
    D = len(z) - 1
    idx = [j for j in (D - 2, D - 1, D) if j >= 0]
    top = {j: s.clar_coefficient_det(j) for j in idx}
    sets = {j: len(s.disjoint_sets_of_size(j)) for j in idx + [D + 1]}
    print('Top coefficients by sets of disjoint hexagons and determinants:', top)
    print('Numbers of sets of pairwise disjoint hexagons of sizes %d..%d:' % (idx[0], D + 1), sets)
    ok &= all(top[j] == z[j] for j in top) and sets[D + 1] == 0 or (top and False)
    if is_c52:
        ok &= len(z) == 28 and z[25:] == [62832, 201, 1]
    fails = log_concave_failures(z)
    print('Indices k with c_k^2 < c_(k-1) c_(k+1):', fails)
    for j in fails:
        print('c_%d^2 = %d, c_%d c_%d = %d' % (j, z[j] ** 2, j - 1, j + 1, z[j - 1] * z[j + 1]))
    if is_c52:
        ok &= fails == [26] and z[26] ** 2 < z[25] * z[27]
    uni = all(z[i] <= z[i + 1] for i in range(z.index(max(z)))) and \
        all(z[i] >= z[i + 1] for i in range(z.index(max(z)), len(z) - 1))
    print('The coefficients are unimodal:', uni)
    print('LOG-CONCAVE:', 'NO, fails at %s' % fails if fails else 'yes')
    print('RESULT:', 'all checks passed' if ok else 'A CHECK FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
