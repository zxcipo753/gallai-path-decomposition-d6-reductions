import networkx as nx

def can_decompose_k_paths(G, k):
    """Exact backtracking solver to decide if E(G) decomposes into <= k simple paths."""
    edges = [tuple(sorted(e)) for e in G.edges()]
    m = len(edges)
    if m == 0:
        return []
    nodes = list(G.nodes())
    odd_deg = sum(1 for v in nodes if G.degree(v) % 2 == 1)
    if odd_deg > 2 * k:
        return None
    n = len(nodes)
    if n <= 1:
        return None
    if m > k * (n - 1):
        return None

    full_mask = (1 << m) - 1
    inc = {v: [] for v in nodes}
    for i, (u, v) in enumerate(edges):
        inc[u].append((v, i))
        inc[v].append((u, i))

    def dfs(rem_mask, k_left, rem_m):
        if rem_m == 0:
            return []
        if k_left == 0:
            return None
        odds = []
        active_nodes = 0
        for v in nodes:
            d = 0
            for _, ei in inc[v]:
                if (rem_mask >> ei) & 1:
                    d += 1
            if d > 0:
                active_nodes += 1
                if d & 1:
                    odds.append(v)
        if len(odds) > 2 * k_left:
            return None
        if rem_m > k_left * (active_nodes - 1):
            return None

        if odds:
            start = odds[0]
            visited = {start}
            path_edges = []
            min_len = max(1, rem_m - (k_left - 1) * (n - 1))

            def extend_from_start(curr, cur_mask, cur_len):
                if cur_len >= min_len:
                    res = dfs(cur_mask, k_left - 1, rem_m - cur_len)
                    if res is not None:
                        return [list(path_edges)] + res
                for nxt, ei in inc[curr]:
                    if ((cur_mask >> ei) & 1) and nxt not in visited:
                        visited.add(nxt)
                        path_edges.append(ei)
                        res = extend_from_start(nxt, cur_mask ^ (1 << ei), cur_len + 1)
                        if res is not None:
                            return res
                        path_edges.pop()
                        visited.remove(nxt)
                return None

            return extend_from_start(start, rem_mask, 0)
        else:
            if k_left == 1:
                return None
            ei0 = (rem_mask & -rem_mask).bit_length() - 1
            u0, v0 = edges[ei0]
            visited = {u0, v0}
            left_edges = []
            right_edges = [ei0]
            cur_mask0 = rem_mask ^ (1 << ei0)
            min_len = max(1, rem_m - (k_left - 1) * (n - 1))

            def extend_right(lu, ru, cur_mask, cur_len):
                res = extend_left(lu, ru, cur_mask, cur_len)
                if res is not None:
                    return res
                for nxt, ei in inc[ru]:
                    if ((cur_mask >> ei) & 1) and nxt not in visited:
                        visited.add(nxt)
                        right_edges.append(ei)
                        res = extend_right(lu, nxt, cur_mask ^ (1 << ei), cur_len + 1)
                        if res is not None:
                            return res
                        right_edges.pop()
                        visited.remove(nxt)
                return None

            def extend_left(lu, ru, cur_mask, cur_len):
                if cur_len >= min_len:
                    res = dfs(cur_mask, k_left - 1, rem_m - cur_len)
                    if res is not None:
                        return [list(reversed(left_edges)) + list(right_edges)] + res
                for nxt, ei in inc[lu]:
                    if ((cur_mask >> ei) & 1) and nxt not in visited:
                        visited.add(nxt)
                        left_edges.append(ei)
                        res = extend_left(nxt, ru, cur_mask ^ (1 << ei), cur_len + 1)
                        if res is not None:
                            return res
                        left_edges.pop()
                        visited.remove(nxt)
                return None

            return extend_right(u0, v0, cur_mask0, 1)

    res = dfs(full_mask, k, m)
    if res is None:
        return None
    return [[edges[i] for i in p] for p in res]
