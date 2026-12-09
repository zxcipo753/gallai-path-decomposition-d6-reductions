"""Exact finite checks for path-decomposition reductions at maximum degree six.

Run with ordinary Python (assertions enabled). Each successful search is
followed by an independent check of the path and edge constraints.
"""

from collections import Counter, deque
from functools import lru_cache
from itertools import (
    chain,
    combinations,
    combinations_with_replacement,
    permutations,
    product,
)
import tempfile
import itertools as it
import json
import os
from pathlib import Path
import platform
import sys
from time import perf_counter

sys.dont_write_bytecode = True
import networkx as nx
from solver_lib import can_decompose_k_paths


def rows(n, edges):
    a = [0] * n
    for x, y in edges:
        a[x] |= 1 << y
        a[y] |= 1 << x
    return tuple(a)


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def without(a, x, y):
    b = list(a)
    b[x] ^= 1 << y
    b[y] ^= 1 << x
    return tuple(b)


def validate(a, paths):
    for p in paths:
        assert len(set(p)) == len(p) >= 2
        for x, y in zip(p, p[1:]):
            assert a[x] & (1 << y)
            a = without(a, x, y)
    assert not any(a)


@lru_cache(maxsize=64000)
def cover(a, k):
    deg = [m.bit_count() for m in a]
    if not any(deg):
        return ()
    odd = [i for i, d in enumerate(deg) if d % 2]
    active = [i for i, d in enumerate(deg) if d]
    if (
        not k
        or max(deg) > 2 * k
        or len(odd) > 2 * k
        or sum(deg) > 2 * k * (len(active) - 1)
    ):
        return None
    needed = sum(1 << i for i in active if deg[i] >= 2 * k - 1)

    def walk(p, used, rem):
        x = p[-1]
        if len(p) > 1 and not (needed & ~used) and (len(odd) < 2 * k or deg[x] % 2):
            rest = cover(rem, k - 1)
            if rest is not None:
                return (p,) + rest
        for y in sorted(vertices(rem[x] & ~used), key=lambda j: (-deg[j], j)):
            res = walk(p + (y,), used | (1 << y), without(rem, x, y))
            if res is not None:
                return res
        return None

    starts = [min(odd, key=deg.__getitem__)] if odd else active
    for s in starts:
        res = walk((s,), 1 << s, a)
        if res is not None:
            return res
    return None


def connected(a):
    seen = 1
    queue = deque([0])
    while queue:
        fresh = a[queue.popleft()] & ~seen
        seen |= fresh
        queue.extend(vertices(fresh))
    return seen == (1 << len(a)) - 1


def order_nine(atlas):
    totals = Counter()
    masks = [sum(1 << i for i in s) for s in combinations(range(7), 5)]
    for h in (g for g in atlas if len(g) == 7):
        base = rows(7, h.edges)
        for u, v in combinations_with_replacement(masks, 2):
            totals["raw"] += 1
            a = tuple(
                base[i] | (((u >> i) & 1) << 7) | (((v >> i) & 1) << 8)
                for i in range(7)
            )
            a += (u | 256, v | 128)
            if max(m.bit_count() for m in a) > 6:
                continue
            totals["cap"] += 1
            if connected(a):
                paths = cover(a, 4)
                assert paths is not None and len(paths) <= 4
                validate(a, paths)
                totals["connected"] += 1
    return totals


def arm_certificate(a, terminals, k, through=False):
    def walk(p, used, rem):
        x = p[-1]
        if len(p) > 1:
            if len(p) == 2 and x in terminals:
                return False
            rest = cover(rem, k)
            if rest is not None and (not through or x in terminals):
                assert not terminals.intersection(p[1:-1])
                assert p[0] in terminals and len(rest) <= k
                validate(a, (p,) + rest)
                return True
            if x in terminals:
                return False
        return any(
            walk(p + (y,), used | (1 << y), without(rem, x, y))
            for y in vertices(rem[x] & ~used)
        )

    return any(walk((s,), 1 << s, a) for s in sorted(terminals))


def dense_sides(atlas, unrestricted=False):
    totals = Counter()
    for h in (g for g in atlas if len(g) in (3, 5, 7)):
        s = len(h)
        edges = set(tuple(sorted(e)) for e in h.edges)
        if s * (s - 1) // 2 - len(edges) > (s - 3) // 2 + 3:
            continue
        if s == 7 and len(edges) >= 19:
            continue
        if any(len(q) >= 6 for q in nx.find_cliques(h)):
            continue
        sym = list(nx.isomorphism.GraphMatcher(h, h).isomorphisms_iter())
        options = [
            [f for f in range(4) if h.degree(i) + f.bit_count() <= 6] for i in range(s)
        ]
        seen = set()
        for f in product(*options):
            if f in seen:
                continue
            degrees = [sum(bool(b & j) for b in f) for j in (1, 2)]
            if max(degrees) > 5 or min(degrees) > 4:
                continue
            if not unrestricted and not all(1 <= d <= 4 for d in degrees):
                continue
            for perm in sym:
                g = tuple(f[perm[i]] for i in range(s))
                seen.add(g)
                seen.add(tuple((b >> 1) | ((b & 1) << 1) for b in g))
            side = edges | {(i, s) for i, b in enumerate(f) if b & 1}
            side |= {(i, s + 1) for i, b in enumerate(f) if b & 2}
            full = side | {(s, s + 1)}
            g = nx.Graph()
            g.add_nodes_from(range(s + 2))
            g.add_edges_from(full)
            if not nx.is_connected(g) or (
                not unrestricted and not nx.is_biconnected(g)
            ):
                continue
            if any(len(q) >= 6 for q in nx.find_cliques(g)):
                continue
            if any(
                sum((i, j) in full for i, j in combinations(t, 2)) >= 19
                for t in combinations(range(s + 2), 7)
            ):
                continue
            ok = arm_certificate(rows(s + 2, side), {s, s + 1}, s // 2)
            if not ok:
                ok = arm_certificate(
                    rows(s + 2, full), {s, s + 1}, s // 2, through=unrestricted
                )
            if not ok:
                if not (s == 3 and f == (3, 3, 3) and len(edges) in (0, 3)):
                    # One isolated side vertex is a leaf. The remaining side
                    # vertices and their sole terminal form a pendant dense block.
                    assert unrestricted
                    (leaf,) = [
                        i for i in range(s) if g.degree(i) == 1 and not h.degree(i)
                    ]
                    block = set(range(s)) - {leaf}
                    terminals_used = set.union(*(set(g[i]) for i in block)) - block
                    assert len(terminals_used) == 1
                    block.update(terminals_used)
                    assert (len(block), g.subgraph(block).number_of_edges()) in [
                        (3, 3),
                        (5, 9),
                        (5, 10),
                    ]
            totals[s, ok] += 1
    return totals


def crossing_edge():
    # 0 is the deficient vertex incident with the single additional cut edge.
    inside = set(combinations(range(5), 2)) - {(0, 1)}
    count = 0
    for rest in product((0, 1, 2), repeat=4):
        f = (1,) + rest
        if max(f[2:].count(1), f[2:].count(2)) > 1:
            continue
        e = inside | {(i, 4 + b) for i, b in enumerate(f) if b} | {(0, 7)}
        assert arm_certificate(rows(8, e), {5, 6, 7}, 2)
        count += 1
    return count


def six_contacts():
    circ = [(i, (i + 1) % 6) for i in range(6)]
    count = 0
    for tail in permutations(range(1, 6)):
        order = (0,) + tail
        path = {tuple(sorted(e)) for e in zip(order, order[1:])}
        mandatory = {i for i, e in enumerate(circ) if tuple(sorted(e)) in path}
        for gaps in [mandatory] if mandatory else [{i} for i in range(6)]:
            circ_edges = []
            n = 6
            for i, (x, y) in enumerate(circ):
                if i in gaps:
                    circ_edges.extend([(x, n), (n, y)])
                    n += 1
                else:
                    circ_edges.append((x, y))
            a = rows(n, list(path) + circ_edges)
            cert = cover(a, 2)
            assert cert is not None and len(cert) == 2
            validate(a, cert)
            count += 1
    return count


def graph_key(g: nx.Graph) -> bytes:
    relabeled = nx.convert_node_labels_to_integers(g, ordering="sorted")
    return nx.to_graph6_bytes(relabeled, header=False).strip()


@lru_cache(None)
def exact_pn(key: bytes) -> int:
    g = nx.from_graph6_bytes(key)
    edges = {tuple(sorted(e)) for e in g.edges()}
    if not edges:
        return 0
    for k in range(1, len(edges) + 1):
        paths = can_decompose_k_paths(g, k)
        if paths is not None:
            flat = [tuple(sorted(e)) for p in paths for e in p]
            assert len(flat) == len(set(flat)) and set(flat) == edges
            for p in paths:
                h = nx.Graph(p)
                assert max(dict(h.degree()).values()) <= 2 and nx.is_tree(h)
            return len(paths)
    raise RuntimeError("No path decomposition found")


def validate_vertex_paths(
    g: nx.Graph, paths: list[tuple[int, ...]] | list[list[int]]
) -> None:
    expected = {tuple(sorted(e)) for e in g.edges()}
    used = Counter()
    for p in paths:
        assert len(p) >= 2 and len(set(p)) == len(p)
        for a, b in zip(p, p[1:]):
            e = (min(a, b), max(a, b))
            used[e] += 1
    assert set(used.keys()) == expected and all(v == 1 for v in used.values())


def choices(od: set[int], g: nx.Graph):
    yield None
    for a, b in it.combinations(sorted(od), 2):
        if not g.has_edge(a, b):
            yield (a, b)


def pair_data(g: nx.Graph, u: int, v: int):
    common = set(g[u]) & set(g[v])
    s_sets, h_sets = [], []
    for x, y in ((u, v), (v, u)):
        priv = set(g[x]) - common - {y}
        odds = {w for w in priv if g.degree(w) % 2 == 1}
        s_sets.append(odds)
        h_sets.append(priv - odds)
    return common, s_sets, h_sets


def eligible_trials(g: nx.Graph, u: int, v: int):
    common, s_sets, h_sets = pair_data(g, u, v)
    c = len(common)
    if c == 0:
        for pair in choices(s_sets[1], g):
            bv = 2 if pair else 0
            if len(s_sets[1]) - bv + len(h_sets[1]) // 2 > 1:
                continue
            if len(s_sets[0]) == 2 and len(h_sets[0]) <= 3:
                a, b = sorted(s_sets[0])
                if g.has_edge(a, b):
                    yield "adjacent_pair", [(a, b)], ([pair] if pair else [])
            if len(s_sets[0]) == 3 and len(h_sets[0]) == 1 and len(h_sets[1]) > 0:
                a, b, z = sorted(s_sets[0])
                if g.has_edge(a, b) and g.has_edge(a, z):
                    yield "three_odd", [(a, z)], ([pair] if pair else [])
    if c == 1:
        for a, b in it.product(choices(s_sets[0], g), choices(s_sets[1], g)):
            if (
                h_sets[0]
                and len(s_sets[0]) - 2 * bool(a) + len(h_sets[0]) // 2 <= 1
                and len(s_sets[1]) - 2 * bool(b) + (len(h_sets[1]) + 1) // 2 <= 1
            ):
                yield "one_common", [], [p for p in (a, b) if p]
    if c == 2:
        for z in common:
            if g.degree(z) % 2 == 0:
                continue
            for a, b in it.product(*s_sets):
                if (
                    not g.has_edge(z, a)
                    and not g.has_edge(z, b)
                    and h_sets[0]
                    and len(s_sets[0]) - 1 + len(h_sets[0]) // 2 <= 1
                    and len(s_sets[1]) - 1 + (len(h_sets[1]) + 1) // 2 <= 1
                ):
                    yield "two_common", [], [(z, a), (z, b)]
    if c == 3:
        for z, w in it.permutations(common, 2):
            if g.degree(z) % 2 == 1 and g.degree(w) % 2 == 0 and not g.has_edge(z, w):
                for b in s_sets[1]:
                    if (
                        not g.has_edge(b, z)
                        and h_sets[0]
                        and len(s_sets[0]) + len(h_sets[0]) // 2 <= 1
                        and len(s_sets[1]) - 1 + (len(h_sets[1]) + 2) // 2 <= 1
                    ):
                        yield "three_common_fan", [], [(z, w), (z, b)]
    if c in (3, 4, 5):
        for tri in it.combinations(common, 3):
            edges = list(it.combinations(tri, 2))
            if all(not g.has_edge(*e) for e in edges) and (
                c != 3 or not (s_sets[0] | h_sets[0]) or not (s_sets[1] | h_sets[1])
            ):
                yield f"triangle_marker_{c}", [], edges


def verify_atlas_lifts() -> Counter:
    counts = Counter()
    for g in nx.graph_atlas_g():
        if len(g) < 3 or not nx.is_biconnected(g):
            continue
        p = exact_pn(graph_key(g))
        for u, v in g.edges():
            h = g.copy()
            h.remove_nodes_from([u, v])
            for x, y in ((u, v), (v, u)):
                for label, drop, add in eligible_trials(g, x, y):
                    j = h.copy()
                    j.remove_edges_from(drop)
                    j.add_edges_from(add)
                    assert p <= exact_pn(graph_key(j)) + 1, (g.name, x, y, label)
                    counts[label] += 1
        for a, b in g.edges():
            if g.degree(a) != 3 or g.degree(b) != 3:
                continue
            for x in set(g[a]) & set(g[b]):
                m = (set(g[a]) - {b, x}).pop()
                n = (set(g[b]) - {a, x}).pop()
                j = g.copy()
                j.remove_nodes_from([a, b])
                if m == n:
                    if not g.has_edge(x, m) and (
                        g.degree(x) % 2 == 0 or g.degree(m) % 2 == 0
                    ):
                        j.add_edge(x, m)
                elif not g.has_edge(m, n):
                    j.add_edge(m, n)
                elif not g.has_edge(m, x) and not g.has_edge(n, x):
                    j.add_edges_from([(m, x), (n, x)])
                else:
                    j.remove_edge(m, n)
                assert p <= exact_pn(graph_key(j)) + 1
                counts["cubic_triangle"] += 1
        for s in it.combinations(g, 4):
            if not all(g.has_edge(a, b) for a, b in it.combinations(s, 2)):
                continue
            outside = [set(g[x]) - set(s) for x in s]
            if len(set.union(*outside)) != sum(len(a) for a in outside):
                continue
            options = []
            for tips in outside:
                opt = []
                if all(g.degree(x) % 2 == 0 for x in tips):
                    opt.append(None)
                if len(tips) == 2 and not g.has_edge(*tips):
                    opt.append(tuple(tips))
                options.append(opt)
            for enum in it.product(*options):
                j = g.copy()
                j.remove_nodes_from(s)
                j.add_edges_from(e for e in enum if e)
                assert p <= exact_pn(graph_key(j)) + 2
                counts["k4_four_root"] += 1
    return counts


def verify_examples() -> None:
    # 1. Bare-deletion counterexamples at positive codegree 1..4
    bare_cases = [
        (1, 9, [4, 5, 6, 7, 8], [0, 1, 2, 3, 8], (4, 0), (3, 1)),
        (2, 10, [0, 1, 3, 7, 8], [0, 4, 6, 8, 9], (3, 0), (2, 1)),
        (3, 7, [1, 2, 4, 5, 6], [0, 1, 3, 4, 5], (1, 1), (1, 1)),
        (4, 7, [0, 3, 4, 5, 6], [0, 2, 3, 5, 6], (1, 0), (1, 0)),
    ]
    for c, jlen, nu, nv, pu, pv in bare_cases:
        g = nx.path_graph(jlen)
        u, v = jlen, jlen + 1
        g.add_edge(u, v)
        g.add_edges_from((u, w) for w in nu)
        g.add_edges_from((v, w) for w in nv)
        assert nx.is_biconnected(g)
        common, s_sets, h_sets = pair_data(g, u, v)
        assert len(common) == c
        assert (len(s_sets[0]), len(h_sets[0])) == pu
        assert (len(s_sets[1]), len(h_sets[1])) == pv
        assert can_decompose_k_paths(g, 2) is None
        h = g.copy()
        h.remove_nodes_from([u, v])
        assert exact_pn(graph_key(h)) == 1

    # 2. K_{2,4} + ab and the two-root deletion of K_{5,5}
    k24p = nx.complete_bipartite_graph([4, 5], [0, 1, 2, 3])
    k24p.add_edge(4, 5)
    assert nx.is_biconnected(k24p) and exact_pn(graph_key(k24p)) == 3
    k24 = k24p.copy()
    k24.remove_edge(4, 5)
    validate_vertex_paths(k24, [[0, 4, 1, 5, 2], [0, 5, 3, 4, 2]])

    k44 = nx.complete_bipartite_graph([0, 1, 2, 3], [4, 5, 6, 7])
    validate_vertex_paths(
        k44, [[5, 0, 4], [4, 1, 5, 2, 6, 3, 7, 0], [0, 6, 1, 7, 2, 4, 3, 5]]
    )

    k55 = nx.complete_bipartite_graph(5, 5)
    assert sum(d % 2 for _, d in k55.degree()) == 10
    checked_cover(k55, 5)
    assert exact_pn(graph_key(k44)) == 3

    # 3. K_{3,3,3} 4-path partition
    k333 = nx.complete_multipartite_graph(3, 3, 3)
    validate_vertex_paths(
        k333,
        [
            [1, 4, 0, 3],
            [1, 3, 2, 6, 0, 7, 5, 8, 4],
            [3, 6, 4, 7, 1, 5, 2, 8, 0],
            [0, 5, 6, 1, 8, 3, 7, 2, 4],
        ],
    )

    # 4. Eleven-vertex C_5-blowup boundary graph
    cliques = [(0, 1, 2), (3, 4), (5, 6), (7, 8), (9, 10)]
    g11 = nx.Graph()
    for i, cls in enumerate(cliques):
        g11.add_edges_from(it.combinations(cls, 2))
        g11.add_edges_from(it.product(cls, cliques[(i + 1) % 5]))
    assert nx.node_connectivity(g11) == 4
    assert g11.number_of_edges() == 31
    assert max(g11.subgraph(s).number_of_edges() for s in it.combinations(g11, 7)) <= 17
    f_sub = g11.subgraph([v for v, d in g11.degree() if d % 2 == 0])
    assert sorted(dict(f_sub.degree()).values(), reverse=True) == [6, 6, 6, 4, 4, 4, 4]
    assert nx.is_biconnected(f_sub)
    assert sorted(map(len, nx.find_cliques(f_sub))) == [5, 5]
    assert len(set.intersection(*map(set, nx.find_cliques(f_sub)))) == 3
    for u, v in g11.edges():
        common = set(g11[u]) & set(g11[v])
        assert len(common) >= 2
        assert all(
            g11.subgraph(t).number_of_edges() for t in it.combinations(common, 3)
        )
    assert all(
        not list(eligible_trials(g11, x, y))
        for u, v in g11.edges()
        for x, y in ((u, v), (v, u))
    )
    validate_vertex_paths(
        g11,
        [
            [3, 5],
            [0, 3],
            [0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 8],
            [6, 3, 1, 4, 0, 10, 2, 9, 8, 7, 5],
            [5, 8, 6, 4, 2, 0, 9, 1, 10, 7],
        ],
    )

    # 5. Four degree-6 fixtures up to 12 vertices at c = 1..4
    for c in range(1, 5):
        u, v = 0, 1
        common = list(range(2, 2 + c))
        p_tips = list(range(2 + c, 7))
        q_tips = list(range(7, 12 - c))
        g = nx.Graph()
        g.add_edge(u, v)
        g.add_edges_from((u, w) for w in p_tips + common)
        g.add_edges_from((v, w) for w in q_tips + common)
        ce = (
            [p_tips[-1], p_tips[-2], q_tips[-1], q_tips[-2]]
            if c in (1, 2)
            else ([p_tips[-1], q_tips[-1]] if c == 3 else [])
        )
        if c in (2, 3):
            ce.append(common[0])
        helper = max(g) + 1
        g.add_edges_from((a, helper) for a in ce)
        assert max(dict(g.degree()).values()) <= 6 and len(g) <= 12
        _, s_sets, h_sets = pair_data(g, u, v)
        expected = {
            1: [(2, 2), (2, 2)],
            2: [(1, 2), (1, 2)],
            3: [(1, 1), (1, 1)],
            4: [(1, 0), (1, 0)],
        }[c]
        assert [(len(s), len(h)) for s, h in zip(s_sets, h_sets)] == expected
        trials = list(eligible_trials(g, u, v))
        assert trials
        for _, drop, add in trials:
            j = g.copy()
            j.remove_nodes_from([u, v])
            j.remove_edges_from(drop)
            j.add_edges_from(add)
            assert exact_pn(graph_key(g)) <= exact_pn(graph_key(j)) + 1

    # 6. K_7 minus <= 2 edges need 4 paths (not 3)
    for miss in ([], [(0, 1)], [(0, 1), (0, 2)], [(0, 1), (2, 3)]):
        h = nx.complete_graph(7)
        h.remove_edges_from(miss)
        assert can_decompose_k_paths(h, 3) is None
        checked_cover(h, 4)
    return {
        "bare_deletions": 4,
        "degree_six_fixtures": 4,
        "seven_vertex_patterns": 4,
        "blowup_connectivity": nx.node_connectivity(g11),
        "blowup_paths": 5,
        "bipartite_controls": 3,
        "tripartite_control": 1,
    }


def checked_cover(g, k):
    g = nx.convert_node_labels_to_integers(g)
    a = rows(len(g), g.edges)
    cert = cover(a, k)
    assert cert is not None and len(cert) <= k
    validate(a, cert)
    return cert


def small_orders():
    atlas = nx.graph_atlas_g()
    totals = Counter()
    for g in atlas:
        n = len(g)
        if n == 0 or not nx.is_connected(g):
            continue
        value = exact_pn(graph_key(g))
        exceptional = n >= 3 and n % 2 and g.number_of_edges() > (n - 1) * (n // 2)
        assert value <= (n + 1) // 2 and (value > n // 2) == bool(exceptional)
        totals["connected"] += 1
        totals["exceptions"] += int(bool(exceptional))
    for miss in [[(0, 1)], [(0, 1), (0, 2)], [(0, 1), (2, 3)]]:
        base = nx.complete_graph(7)
        base.remove_edges_from(miss)
        tips = [x for x, d in base.degree() if d < 6]
        for size in range(1, len(tips) + 1):
            for nbrs in combinations(tips, size):
                g = base.copy()
                g.add_edges_from((x, 7) for x in nbrs)
                checked_cover(g, 4)
                totals["near_seven_extensions"] += 1
    # A root with degree at most four is needed on each exceptional side.
    rooted = [(3, ()), (5, ()), (5, ((0, 1),)), (5, ((1, 2),)), (7, ((0, 1), (0, 2)))]
    for n, missing in rooted:
        h = nx.complete_graph(n)
        h.remove_edges_from(missing)
        h.add_edges_from([(0, n), (0, n + 1)])
        witness = checked_cover(h, (n + 1) // 2)
        assert len([p for p in witness if n in p or n + 1 in p]) == 2
        totals["rooted_absorbers"] += 1
    for a, b in combinations_with_replacement(rooted, 2):
        sides = []
        for n, missing in (a, b):
            h = nx.complete_graph(n)
            h.remove_edges_from(missing)
            sides.append(h)
        if sum(h.degree(0) for h in sides) > 6:
            continue
        g = nx.disjoint_union(*sides)
        g = nx.contracted_nodes(g, 0, len(sides[0]), self_loops=False)
        checked_cover(g, len(g) // 2)
        totals["exceptional_gluings"] += 1
    assert totals["connected"] == 996 and totals["exceptions"] == 7
    assert totals["near_seven_extensions"] == 25 and totals["exceptional_gluings"] == 6
    return totals


def set_classes():
    # Each pair of odd vertices misses the same triangle vertex.
    pairs = list(combinations(range(6), 2))
    bit = {e: 1 << i for i, e in enumerate(pairs)}
    stars = [sum(bit[e] for e in pairs if v in e) for v in range(6)]
    maps = []
    for perm in permutations(range(3)):
        for flip in product(range(2), repeat=3):
            f = [2 * perm[i // 2] + ((i % 2) ^ flip[i // 2]) for i in range(6)]
            maps.append([bit[tuple(sorted((f[a], f[b])))] for a, b in pairs])
    seen = set()
    counts = Counter()
    for mask in range(1 << 15):
        if mask in seen or any((mask & s).bit_count() % 2 == 0 for s in stars):
            continue
        indices = [i for i in range(15) if mask >> i & 1]
        orbit = {sum(mapping[i] for i in indices) for mapping in maps}
        assert seen.isdisjoint(orbit)
        seen.update(orbit)
        g = nx.complete_graph([6, 7, 8])
        g.add_edges_from((v, t) for v in range(6) for t in (6, 7, 8) if t != 6 + v // 2)
        g.add_edges_from(pairs[i] for i in indices)
        checked_cover(g, 4)
        counts["classes"] += 1
        if max(dict(g.degree()).values()) <= 6:
            counts["degree_cap_classes"] += 1
            counts["degree_cap_labelings"] += len(orbit)
    counts["labelings"] = len(seen)
    assert counts == {
        "classes": 56,
        "degree_cap_classes": 38,
        "degree_cap_labelings": 730,
        "labelings": 1024,
    }
    return counts


def ek(u, v):
    return (min(u, v), max(u, v))


def verify_paths(expected_edges, path_strs):
    used = Counter()
    for ps in path_strs:
        vs = [int(c) for c in ps] if isinstance(ps, str) else list(ps)
        assert len(vs) >= 2 and len(set(vs)) == len(vs), f"Not simple path: {ps}"
        for a, b in zip(vs, vs[1:]):
            used[ek(a, b)] += 1
    assert used == Counter(expected_edges), (
        f"Mismatch! diff={used - Counter(expected_edges)} vs {Counter(expected_edges) - used}"
    )


def cluster_certificates():
    for sizes, paths in [
        ((9,), ["1302", "140572683", "246358170", "061528473"]),
        ((6, 3), ["1302", "140627583", "246537180", "074825163"]),
        ((5, 4), ["1302", "142570683", "261735480", "051827463"]),
        ((3, 3, 3), ["1403", "132607584", "364715280", "056183724"]),
    ]:
        F = nx.disjoint_union_all([nx.cycle_graph(s) for s in sizes])
        G = nx.complement(F)
        verify_paths([ek(u, v) for u, v in G.edges()], paths)

    for missing, n7, n8, paths in [
        ([(0, 1)], [0], [1], ["302", "2134560", "04253618", "326415078"]),
        ([(0, 1), (0, 2)], [1], [2], ["03", "0412563", "05164328", "062453178"]),
        (
            [(0, 1), (0, 2)],
            [0, 1, 2],
            [0],
            ["03", "04135627", "321546078", "716342508"],
        ),
        (
            [(0, 1), (2, 3)],
            [0, 1, 2],
            [3],
            ["02", "03145627", "215364078", "716052438"],
        ),
    ]:
        G = nx.complete_graph(7)
        G.remove_edges_from(missing)
        G.add_edge(7, 8)
        for w in n7:
            G.add_edge(7, w)
        for w in n8:
            G.add_edge(8, w)
        assert all(d % 2 == 0 for _, d in G.degree())
        verify_paths([ek(u, v) for u, v in G.edges()], paths)

    records = [
        ("01 02", "0 0 12", "70 80319", "0412563 3245061 1534629"),
        ("01 02", "0 0 12", "708 912", "2304561 1346250 06351429"),
        ("01 02", "0 01", "70318", "2140563 325461 15342608"),
        ("01 02", "0 01 2", "70 80329", "0412563 3154260 0534618"),
        ("01 02", "0 01 2", "708 921", "1304562 2346150 06352418"),
        ("01 02", "0 01 2", "70329 80", "0412563 3154260 0534618"),
        ("01 02", "0 012", "70318", "3625041 1234560 08246153"),
        ("01 02", "0 12", "70318", "0412563 3245061 1534628"),
        ("01 02", "01 02", "70328", "71240563 315462 25341608"),
        ("01 02", "01 2", "70328", "0412563 3154260 0534617"),
        ("01 23", "0 1 23", "70 8129", "02415639 2645031 1604352"),
        ("01 23", "0 1 23", "70218 92", "2403561 1345062 2514639"),
        ("01 23", "0 12", "70218", "3041562 2435061 1364528"),
        ("01 23", "0 12 3", "70 8139", "0214563 3046251 16053428"),
        ("01 23", "0 12 3", "7039 81", "1204563 3146250 06153428"),
        ("01 23", "0 123", "70218", "2654031 1425360 05164382"),
        ("01 23", "0 23", "7028", "12405638 0315462 0614352"),
        ("01 23", "01 23", "7028", "712405638 0315462 0614352"),
        ("01 23", "02 13", "70218", "72403561 1345062 2514638"),
    ]
    patterns = {}
    for miss_s, nbr_s, route_s, local_s in records:
        G = nx.complete_graph(7)
        for m in miss_s.split():
            G.remove_edge(int(m[0]), int(m[1]))
        nbr_groups = nbr_s.split()
        for idx, grp in enumerate(nbr_groups):
            out_v = 7 + idx
            for in_c in grp:
                G.add_edge(out_v, int(in_c))
        routes = route_s.split()
        locals_ = local_s.split()
        for r in routes:
            vs = [int(c) for c in r]
            assert vs[0] >= 7 and (vs[-1] >= 7 or len(vs) >= 2)
            if vs[-1] >= 7:
                assert all(v <= 6 for v in vs[1:-1])
            else:
                assert all(v <= 6 for v in vs[1:])
        ends = [int(r[0]) for r in routes] + [
            int(r[-1]) for r in routes if int(r[-1]) >= 7
        ]
        assert sorted(ends) == list(range(7, 7 + len(nbr_groups))) and len(locals_) == 3
        (pair,) = [
            tuple(int(v) - 7 for v in (r[0], r[-1])) for r in routes if int(r[-1]) >= 7
        ]
        miss = tuple(tuple(map(int, m)) for m in miss_s.split())
        groups = tuple(tuple(map(int, g)) for g in nbr_groups)
        patterns.setdefault(miss, set()).add(boundary_key(miss, groups, pair))
        verify_paths([ek(u, v) for u, v in G.edges()], routes + locals_)
    for missing, patterns_seen in patterns.items():
        assert patterns_seen == boundary_orbits(missing)
    assert sorted(map(len, patterns.values())) == [9, 10]

    for miss, reserved, paths in [
        ([(0, 1)], [0, 1], ["0213456", "1403526", "0516324", "064"]),
        ([(0, 1), (2, 3)], [0, 1, 2, 3], ["0213456", "1403526", "246051", "361"]),
        ([(0, 1), (0, 2)], [0, 1, 0, 2], ["0312456", "1405236", "061534", "264"]),
    ]:
        G = nx.complete_graph(7)
        G.remove_edges_from(miss)
        verify_paths([ek(u, v) for u, v in G.edges()], paths)
        for r, p in zip(reserved, paths):
            assert int(p[0]) == r, f"Expected start {r}, got {p}"
    return {
        "regular_nine": 4,
        "near_seven_nine": 4,
        "boundary_routes": len(records),
        "reserved_ends": 3,
    }


def boundary_key(missing, sets, pair):
    cap = Counter(chain.from_iterable(missing))
    tips = sorted(cap)
    tip_maps = [dict(zip(tips, p)) for p in permutations(tips)]
    allowed = [
        f
        for f in tip_maps
        if {tuple(sorted((f[a], f[b]))) for a, b in missing} == set(missing)
    ]
    return min(
        (
            tuple(tuple(sorted(f[a] for a in sets[i])) for i in order),
            tuple(sorted(order.index(i) for i in pair)),
        )
        for f in allowed
        for order in permutations(range(len(sets)))
    )


def boundary_orbits(missing):
    cap = Counter(chain.from_iterable(missing))
    tips = sorted(cap)
    subsets = [s for k in range(1, 4) for s in combinations(tips, k)]
    keys = set()
    for m in (2, 3):
        for sets in combinations_with_replacement(subsets, m):
            counts = Counter(chain.from_iterable(sets))
            if max(map(len, sets)) < 2 or any(counts[a] > cap[a] for a in tips):
                continue
            for pair in combinations(range(m), 2):
                keys.add(boundary_key(missing, sets, pair))
    return keys


def constructed_families():
    G64 = nx.Graph()
    s_clones = {(s, c): f"s{s}_{c}" for s in range(5) for c in range(2)}
    t_clones = {(t, c): f"t{t}_{c}" for t in range(6) for c in range(4)}
    w_nodes = {(s, t): f"w{s}_{t}" for s in range(5) for t in range(6)}
    for s in range(5):
        for t in range(6):
            w = w_nodes[(s, t)]
            for c in range(2):
                G64.add_edge(w, s_clones[(s, c)])
            for c in range(4):
                G64.add_edge(w, t_clones[(t, c)])

    assert G64.number_of_nodes() == 64
    assert G64.number_of_edges() == 5 * 12 + 6 * 20 == 180
    degs = Counter(d for _, d in G64.degree())
    assert degs == Counter({6: 40, 5: 24}), degs
    assert nx.is_bipartite(G64)
    nc = nx.node_connectivity(G64)
    assert nc == 5

    all_paths = []
    matched_k26_end = {}
    for s in range(5):
        order = [s] + [t for t in range(6) if t != s]
        a, b = s_clones[(s, 0)], s_clones[(s, 1)]
        p0 = [
            w_nodes[(s, order[0])],
            a,
            w_nodes[(s, order[1])],
            b,
            w_nodes[(s, order[2])],
        ]
        p1 = [
            w_nodes[(s, order[2])],
            a,
            w_nodes[(s, order[3])],
            b,
            w_nodes[(s, order[4])],
        ]
        p2 = [
            w_nodes[(s, order[4])],
            a,
            w_nodes[(s, order[5])],
            b,
            w_nodes[(s, order[0])],
        ]
        matched_k26_end[s] = p0
        all_paths.extend([p1, p2])

    for t in range(6):
        c0, c1, c2, c3 = [t_clones[(t, c)] for c in range(4)]
        if t < 5:
            order = [t] + [s for s in range(5) if s != t]
            w4, w5, w6, w7, w8 = [w_nodes[(s, t)] for s in order]
            q0 = [c0, w4, c1, w5, c2, w6, c3]
            q1 = [w4, c2, w8, c3, w7, c0, w6, c1]
            q2 = [c2, w7, c1, w8, c0, w5, c3, w4]
            joined = list(reversed(matched_k26_end[t])) + q1[1:]
            all_paths.extend([q0, q2, joined])
        else:
            w4, w5, w6, w7, w8 = [w_nodes[(s, t)] for s in range(5)]
            q0 = [c0, w4, c1, w5, c2, w6, c3]
            q1 = [c1, w6, c0, w7, c3, w8, c2, w4]
            q2 = [c2, w7, c1, w8, c0, w5, c3, w4]
            all_paths.extend([q0, q1, q2])

    assert len(all_paths) == 28
    validate_vertex_paths(G64, all_paths)

    for t in range(6, 16):
        G = nx.Graph()
        L = lambda i: ("L", i % t)
        R = lambda i: ("R", i % t)
        U = lambda i: ("U", i % t)
        W = lambda i: ("W", i % t)
        for i in range(t):
            for j in (0, 1, 2, 3):
                G.add_edge(L(i), R(i + j))
            for j in (0, 1, 2):
                G.add_edge(U(i), W(i + j))
            for j in (0, 1):
                G.add_edge(L(i), W(i + j))
                G.add_edge(U(i), R(i + j))
        paths = []
        for i in range(t):
            p = [
                U(i),
                W(i),
                U(i - 1),
                R(i - 1),
                L(i - 1),
                R(i),
                L(i - 3),
                W(i - 3),
                L(i - 4),
                R(i - 2),
                U(i - 3),
                W(i - 1),
            ]
            paths.append(p)
        assert len(paths) == t and sum(d % 2 for _, d in G.degree()) == 2 * t
        validate_vertex_paths(G, paths)
        long_paths = [
            [L(i), R(i), L(i - 1), R(i + 1), U(i + 1), W(i + 1), U(i), W(i + 2)]
            for i in range(t)
        ]
        short_paths = [[L(i), W(i), L(i - 1), R(i + 2), U(i + 1)] for i in range(t)]
        validate_vertex_paths(G, long_paths + short_paths)

    left_paths = [
        [2, 0, 3, 5, 1, 6, 4, 7],
        [3, 1, 4, 5, 0, 7, 2, 6],
        [4, 0, 6, 3, 7, 1, 2, 5],
    ]
    right_paths = [
        [0, 2, 7, 1, 6, 3],
        [1, 3, 4, 6],
        [3, 7, 5, 1, 4, 2],
        [4, 0, 6, 2, 5, 3],
        [7, 0, 5],
    ]

    def L(x):
        return ("L", x)

    def R(x):
        return ("R", x)

    G16 = nx.Graph()
    for p in left_paths:
        for a, b in zip(p, p[1:]):
            G16.add_edge(L(a), L(b))
    for p in right_paths:
        for a, b in zip(p, p[1:]):
            G16.add_edge(R(a), R(b))
    G16.add_edges_from([(L(2), L(3)), (L(4), R(0)), (L(5), R(1))])
    assert G16.number_of_nodes() == 16 and all(d in (5, 6) for _, d in G16.degree())
    rep_right = [
        [R(0), R(2), R(7), R(1), R(6), R(3), R(4)],
        [R(2), R(6), R(0), R(4), R(1), R(5), R(7), R(3)],
        [R(1), R(3), R(5), R(2), R(4), R(6)],
        [R(7), R(0), R(5)],
    ]
    right = nx.complete_graph(8)
    right.remove_edges_from([(i, 4 * (i // 4) + (i + 1) % 4) for i in range(8)])
    left = nx.complete_multipartite_graph(2, 3, 3)
    validate_vertex_paths(left, left_paths)
    validate_vertex_paths(right, right_paths)
    validate_vertex_paths(nx.relabel_nodes(right, R), rep_right)
    original = [[L(v) for v in p] for p in left_paths] + [
        [R(v) for v in p] for p in right_paths
    ]
    trials = 0
    for k in (1, 2, 3):
        for selection in combinations(original, k):
            h = nx.Graph()
            h.add_edge(L(2), L(3))
            for path in selection:
                nx.add_path(h, path)
            required = sum(
                exact_pn(graph_key(h.subgraph(c))) for c in nx.connected_components(h)
            )
            assert required > k
            trials += 1
    assert trials == 92
    return {
        "block_graph_paths": len(all_paths),
        "block_graph_connectivity": nc,
        "cyclic_orders": 10,
        "repair_negative_selections": trials,
        "repair_positive": 1,
    }


def find_two(edges):
    n = 1 + max(max(e) for e in edges)
    adj = [[] for _ in range(n)]
    for j, (u, v) in enumerate(edges):
        adj[u].append((v, 1 << j))
        adj[v].append((u, 1 << j))
    full = (1 << len(edges)) - 1
    required = sum(1 << v for v in range(n) if len(adj[v]) >= 3)

    def complement_path(mask):
        degrees = [sum(bool(b & mask) for _, b in row) for row in adj]
        ends = [v for v, d in enumerate(degrees) if d == 1]
        if len(ends) != 2 or max(degrees) > 2:
            return None
        path = [ends[0]]
        while mask:
            choices = [(w, b) for w, b in adj[path[-1]] if mask & b]
            if len(choices) != 1:
                return None
            w, b = choices[0]
            path.append(w)
            mask ^= b
        return tuple(path)

    def grow(path, seen, used):
        v = path[-1]
        if used and not (required & ~seen) and len(adj[v]) <= 3:
            other = complement_path(full ^ used)
            if other is not None:
                return path, other
        for w, b in adj[v]:
            if not (seen & (1 << w)):
                result = grow(path + (w,), seen | (1 << w), used | b)
                if result is not None:
                    return result
        return None

    odd = [v for v in range(n) if len(adj[v]) % 2]
    starts = odd[:1] or [v for v in range(n) if len(adj[v]) == 2]
    for v in starts:
        result = grow((v,), 1 << v, 0)
        if result is not None:
            verify_paths(edges, result)
            return result
    return None


def kernels(s, cycle, red_min, blue_min):
    red = [ek(i, (i + 1) % s) for i in range(s)]
    for tail in permutations(range(1, s)):
        p = (0,) + tail
        blue = [ek(u, v) for u, v in zip(p, p[1:] + ((0,) if cycle else ()))]
        shared = [(red.index(e), s + j) for j, e in enumerate(blue) if e in red]
        colors = [set(range(s)), set(range(s, s + len(blue)))]
        masks = set()
        for choices in product(*shared):
            base = set(choices)
            extra = [
                combinations(sorted(color - base), max(0, need - len(color & base)))
                for color, need in zip(colors, (red_min, blue_min))
            ]
            for a, b in product(*extra):
                masks.add(frozenset(base.union(a, b)))
        for marked in sorted(masks, key=lambda m: tuple(sorted(m))):
            edges = []
            fresh = s
            for i, (x, y) in enumerate(red + blue):
                if i in marked:
                    edges.extend([ek(x, fresh), ek(y, fresh)])
                    fresh += 1
                else:
                    edges.append(ek(x, y))
            assert len(edges) == len(set(edges))
            yield edges


def contact_kernels():
    expected = {
        5: [218, 194, 410, 582],
        6: [1246, 1126, 2236, 3742],
        7: [8362, 7642, 15554, 28198],
    }
    result = {}
    for s, target in expected.items():
        counts = []
        for spec in [(False, 1, 0), (False, 0, 1), (True, 1, 1), (True, 0, 2)]:
            count = 0
            for edges in kernels(s, *spec):
                assert find_two(edges) is not None
                count += 1
            counts.append(count)
        assert counts == target
        result[str(s)] = counts
    return result


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    atlas = nx.graph_atlas_g()
    assert sum(len(h) == 7 for h in atlas) == 1044

    def nine():
        counts = order_nine(atlas)
        assert counts == {"raw": 241164, "cap": 149455, "connected": 145683}
        return dict(counts)

    def sides():
        counts = dense_sides(atlas)
        assert counts == {
            (3, True): 22,
            (3, False): 2,
            (5, True): 1833,
            (7, True): 6823,
        }
        return {"three_certified": 22, "three_analytic": 2, "five": 1833, "seven": 6823}

    def general_sides():
        counts = dense_sides(atlas, unrestricted=True)
        assert counts == {
            (3, True): 53,
            (3, False): 3,
            (5, True): 2479,
            (5, False): 2,
            (7, True): 8570,
        }
        return {
            f"{s}_{'certified' if positive else 'analytic'}": v
            for (s, positive), v in counts.items()
        }

    def returns_to_one_vertex():
        totals = {}
        for size in [5, 6, 7]:
            cycle = {ek(i, (i + 1) % size) for i in range(size)}
            count = 0
            for tail in permutations(range(1, size)):
                p = (0,) + tail
                inside = {ek(x, y) for x, y in zip(p, p[1:])}
                if inside & cycle:
                    continue
                h = inside | cycle | {(0, size), (p[-1], size)}
                assert arm_certificate(rows(size + 1, h), {size}, (size - 1) // 2)
                count += 1
            totals[str(size)] = count
        assert totals == {"5": 2, "6": 10, "7": 66}
        return totals

    def exchanges():
        counts = {"crossing_edge": crossing_edge(), "six_contacts": six_contacts()}
        assert counts == {"crossing_edge": 39, "six_contacts": 170}
        return counts

    def local():
        counts = verify_atlas_lifts()
        assert counts == {
            "one_common": 1588,
            "two_common": 14,
            "three_common_fan": 14,
            "triangle_marker_3": 164,
            "triangle_marker_4": 238,
            "triangle_marker_5": 152,
            "adjacent_pair": 173,
            "three_odd": 7,
            "cubic_triangle": 406,
            "k4_four_root": 3,
        }
        return counts

    started = perf_counter()
    report = {
        "python": platform.python_version(),
        "networkx": nx.__version__,
        "omp_num_threads": os.getenv("OMP_NUM_THREADS"),
        "checks": {},
    }
    for name, check in [
        ("small_orders", small_orders),
        ("set_counts", set_classes),
        ("cluster_certificates", cluster_certificates),
        ("families", constructed_families),
        ("local_examples", verify_examples),
        ("atlas_lifts", local),
        ("order_nine", nine),
        ("dense_sides", sides),
        ("exchanges", exchanges),
        ("general_dense_sides", general_sides),
        ("single_outside_terminal", returns_to_one_vertex),
        ("contact_kernels", contact_kernels),
    ]:
        t = perf_counter()
        counts = check()
        seconds = round(perf_counter() - t, 3)
        report["checks"][name] = {"counts": dict(counts), "seconds": seconds}
        print(f"{name} {seconds:.3f}s {json.dumps(counts, sort_keys=True)}", flush=True)
    report["elapsed_seconds"] = round(perf_counter() - started, 3)
    report["status"] = "PASS"
    dest = Path(__file__).resolve().with_name("verification_summary.json")
    with tempfile.NamedTemporaryFile(mode="w", dir=dest.parent, delete=False) as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    Path(f.name).replace(dest)
    print(f"PASS {report['elapsed_seconds']:.3f}s")


if __name__ == "__main__":
    main()
