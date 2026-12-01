"""the control counter for the (review control).
Written from the held README (state/reads/86/8676a5a74e0e..., the Lean Defs block) before reading verify.py's counting
code or any code.
Definitions (README, Lean Defs): lattice points (a, b); a hexagon centre has 3 | a - b; its corners are c + u for the six
unit vectors u. Graph edges are corner pairs of one hexagon at unit difference (sides only). A Clar cover is a set S of
pairwise vertex-disjoint hexagons plus a perfect matching of the remaining vertices using graph edges.
chi(H, x) = sum over Clar covers of x^|S|.
Count: an exact cover of the vertex set by items (edges, and hexagons as 6-vertex items of weight x), by a frontier DP:
items are grouped by the first hexagon (in BFS order of the hexagon adjacency) that contains them; a vertex is retired
once every item containing it has been processed, and must be covered then. Never uses the sextet / tree identity.
python -I my_clar.py CELLS.txt OUT.json      (CELLS: one "a b" per line; '#' comments allowed)
python -I my_clar.py --selftest OUT.json     (brute force on small systems + C52 against the README's 28 numbers)
Add --dfs to either form for the DFS hexagon order (the count is the same; only the frontier width changes)."""
import itertools, json, random, sys

U = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
CD = [(2, -1), (1, 1), (-1, 2), (-2, 1), (-1, -1), (1, -2)]   # centre-to-centre steps of edge-sharing hexagons


def add(p, q):
    return (p[0] + q[0], p[1] + q[1])


def structure(cells):
    cells = [tuple(c) for c in cells]
    assert len(set(cells)) == len(cells), "repeated cell"
    assert all((a - b) % 3 == 0 for a, b in cells), "not a hexagon centre"
    cs = set(cells)
    corners = {c: [add(c, u) for u in U] for c in cells}
    V = sorted({v for c in cells for v in corners[c]})
    E = set()
    for c in cells:
        k = corners[c]
        for i in range(6):
            a, b = k[i], k[(i + 1) % 6]
            E.add((min(a, b), max(a, b)))
    E = sorted(E)
    # connectivity by shared edges
    seen = {cells[0]}; st = [cells[0]]
    while st:
        c = st.pop()
        for d in CD:
            n = add(c, d)
            if n in cs and n not in seen:
                seen.add(n); st.append(n)
    inc = {}
    for c in cells:
        for v in corners[c]:
            inc[v] = inc.get(v, 0) + 1
    line3 = any(add(c, d) in cs and add(c, (-d[0], -d[1])) in cs for c in cells for d in CD[:3])
    return {"cells": cells, "corners": corners, "V": V, "E": E, "connected": len(seen) == len(cells),
            "euler_ok": len(V) - len(E) + len(cells) == 1, "cata": max(inc.values()) <= 2, "three_in_line": line3,
            "h": len(cells), "nV": len(V), "nE": len(E)}


def padd(p, q):
    n = max(len(p), len(q)); return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def clar(cells):
    s = structure(cells)
    cells, corners, V, E = s["cells"], s["corners"], s["V"], s["E"]
    cs = set(cells)
    # hexagon order: BFS from cells[0] (default, as validated 95d8c0c8b1), or with --dfs a DFS preorder from the
    # hexagon farthest from cells[0], so that one arm is finished before the next opens (order changes only speed)
    def bfs(src):
        o = [src]; p = {src: 0}; i = 0
        while i < len(o):
            c = o[i]; i += 1
            for d in CD:
                n = add(c, d)
                if n in cs and n not in p:
                    p[n] = len(o); o.append(n)
        return o, p
    if ORDER == "dfs":
        start = bfs(cells[0])[0][-1]
        order = []; pos = {}; st = [start]
        while st:
            c = st.pop()
            if c in pos:
                continue
            pos[c] = len(order); order.append(c)
            for d in reversed(CD):
                n = add(c, d)
                if n in cs and n not in pos:
                    st.append(n)
    else:
        order, pos = bfs(cells[0])
    for c in cells:              # disconnected leftovers (structure() reports connectivity separately)
        if c not in pos:
            pos[c] = len(order); order.append(c)
    vhex = {}
    for c in cells:
        for v in corners[c]:
            vhex.setdefault(v, []).append(pos[c])
    groups = [[] for _ in order]   # items: (vertex tuple, is_hex)
    for a, b in E:
        g = min(set(vhex[a]) & set(vhex[b]))
        groups[g].append(((a, b), 0))
    for c in cells:
        groups[pos[c]].append((tuple(corners[c]), 1))
    last = {}
    for g, items in enumerate(groups):
        for vs, _ in items:
            for v in vs:
                last[v] = g
    states = {frozenset(): [1]}
    maxw = 0
    for g, items in enumerate(groups):
        for vs, ish in items:
            new = {}
            for st, poly in states.items():
                # skip the item
                new[st] = padd(new.get(st, []), poly)
                if not any(v in st for v in vs):
                    st2 = st | frozenset(vs)
                    p2 = ([0] + poly) if ish else poly
                    new[st2] = padd(new.get(st2, []), p2)
            states = new
        retire = {v for v, lg in last.items() if lg == g}
        new = {}
        for st, poly in states.items():
            if retire <= st:
                st2 = st - retire
                new[st2] = padd(new.get(st2, []), poly)
        states = new
        maxw = max(maxw, max((len(x) for x in states), default=0), len(states))
    assert set(states) <= {frozenset()}
    poly = states.get(frozenset(), [0])
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return s, poly, maxw


def lc_report(a):
    n = len(a) - 1
    lc = [k for k in range(1, n) if a[k - 1] * a[k + 1] > a[k] ** 2]
    m = a.index(max(a))
    unimodal = all(a[i] <= a[i + 1] for i in range(m)) and all(a[i] >= a[i + 1] for i in range(m, n))
    return {"lc_failures": lc, "unimodal": unimodal}


def brute(cells):
    """Exact cover by brute force over hexagon subsets and matchings (small systems only)."""
    s = structure(cells)
    V, E, corners = s["V"], s["E"], s["corners"]
    out = {}
    for r in range(len(cells) + 1):
        for S in itertools.combinations(cells, r):
            used = [v for c in S for v in corners[c]]
            if len(used) != len(set(used)):
                continue
            rest = set(V) - set(used)
            Er = [e for e in E if e[0] in rest and e[1] in rest]
            out[r] = out.get(r, 0) + pm(sorted(rest), Er)
    k = max(out) if out else 0
    p = [out.get(i, 0) for i in range(k + 1)]
    while len(p) > 1 and p[-1] == 0:     # same normal form as clar(): no trailing zero coefficients
        p.pop()
    return p


def pm(vs, Er):
    if not vs:
        return 1
    v = vs[0]; tot = 0
    for a, b in Er:
        if v in (a, b):
            w = b if a == v else a
            if w in vs:
                r = [x for x in vs if x not in (v, w)]
                tot += pm(r, [e for e in Er if v not in e and w not in e])
    return tot


C52 = [(-5, 4), (-3, 3), (-2, 1), (0, 0), (-3, 0), (1, 1), (-2, -2), (3, 0), (4, 1), (6, 0), (3, 3), (7, 1), (7, -2),
       (1, 4), (9, 0), (6, 3), (9, -3), (6, -3), (0, 6), (10, 1), (7, 4), (10, -5), (7, -5), (-2, 7), (12, 0), (6, 6),
       (12, -6), (6, -6), (-3, 9), (-3, 6), (13, 1), (7, 7), (13, -8), (7, -8), (-5, 10), (-5, 7), (15, 0), (12, 3),
       (9, 6), (6, 9), (15, -9), (12, -9), (9, -9), (6, -9), (16, 1), (13, 4), (10, 7), (7, 10), (16, -8), (13, -11),
       (10, -11), (4, -8)]
C52_README = [123851055673, 1851369084747, 13224976620447, 60078166038156, 194855220104784, 480209018024280,
              934391412793769, 1472534007694276, 1912917979753806, 2074062066657811, 1893352169682756,
              1463824325032593, 961972964554354, 538219807821000, 256322864478483, 103695625357598, 35493416951619,
              10215329200899, 2450173987672, 483687086466, 77230591407, 9729284733, 931910733, 63966954, 2826643,
              62832, 201, 1]


def grow(rng, h):
    cells = [(0, 0)]
    while len(cells) < h:
        c = rng.choice(cells); d = rng.choice(CD); n = add(c, d)
        if n not in cells:
            cells.append(n)
    return cells


def read_cells(path):
    out = []
    for line in open(path, encoding="utf-8"):
        line = line.split("#")[0].strip()
        if line:
            a, b = line.replace(",", " ").split()[:2]
            out.append((int(a), int(b)))
    return out


ORDER = "bfs"

if __name__ == "__main__":
    if "--dfs" in sys.argv:
        sys.argv.remove("--dfs"); ORDER = "dfs"
    res = {"label": "TRIAGE", "order": ORDER}
    if sys.argv[1] == "--selftest":
        rng = random.Random(129)
        named = {"benzene": [(0, 0)], "naphthalene": [(0, 0), (2, -1)], "anthracene": [(0, 0), (2, -1), (4, -2)],
                 "phenanthrene": [(0, 0), (2, -1), (3, 0)], "pyrene": [(0, 0), (2, -1), (1, 1), (3, 0)]}
        bt = {}
        for name, cells in named.items():
            s, p, w = clar(cells); b = brute(cells)
            bt[name] = {"dp": p, "brute": b, "agree": p == b, "kekule": p[0]}
        rnd = []
        for t in range(40):
            cells = grow(rng, rng.randint(2, 6))
            s, p, w = clar(cells)
            if not s["euler_ok"]:
                continue
            b = brute(cells)
            rnd.append(p == b)
        res["named"] = bt
        res["random_small"] = {"n": len(rnd), "agree": sum(rnd)}
        if len(sys.argv) > 3 and sys.argv[3] == "--small-only":
            json.dump(res, open(sys.argv[2], "w"), indent=1); print(json.dumps(res)[:3000]); sys.exit(0)
        s, p, w = clar(C52)
        res["C52"] = {"struct": {k: s[k] for k in ("h", "nV", "nE", "connected", "euler_ok", "cata", "three_in_line")},
                      "coeffs_equal_readme": p == C52_README, "degree": len(p) - 1, **lc_report(p), "max_width": w}
        # plants: one leaf hexagon removed must change the polynomial; a coefficient tampered must change the LC report
        s2, p2, _ = clar(C52[:-1])
        res["plant_drop_last_cell"] = {"changed": p2 != p, **lc_report(p2), "degree": len(p2) - 1}
        q = list(p); q[26] = 251
        res["plant_c26_251"] = lc_report(q)
        json.dump(res, open(sys.argv[2], "w"), indent=1)
    else:
        cells = read_cells(sys.argv[1])
        s, p, w = clar(cells)
        res.update({k: s[k] for k in ("h", "nV", "nE", "connected", "euler_ok", "cata", "three_in_line")})
        res.update({"coeffs": [str(x) for x in p], **lc_report(p), "max_width": w})
        json.dump(res, open(sys.argv[2], "w"), indent=1)
    print(json.dumps(res)[:3000])
