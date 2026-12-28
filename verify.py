#!/usr/bin/env python3
"""Independent verifier: builds each graph explicitly from graphs.json,
checks simplicity, regularity, connectivity, vertex diameter, and the
line-graph diameter by brute force over ALL pairs of edges.
Usage: python3 verify.py [--negative-controls]"""
import json, sys
from collections import deque

def build(g):
    m, n, a = g["m"], g["n"], g["a"]
    assert pow(a, m, n) == 1, "a^m != 1 mod n"
    apow = [pow(a, i, n) for i in range(m)]
    def mul(p, q):
        x, y = p; u, v = q
        return ((x + u) % m, (y + apow[x] * v) % n)
    def inv(p):
        x, y = p; ux = (-x) % m
        return (ux, (-apow[ux] * y) % n)
    nb = []
    for gen in g["generators"]:
        gen = tuple(gen); nb += [gen, inv(gen)]
    if g["involution"] is not None:
        s = tuple(g["involution"])
        assert mul(s, s) == (0, 0) and s != (0, 0), "not an involution"
        nb.append(s)
    assert len(set(nb)) == len(nb) == g["d"], "neighbour generators not distinct / wrong degree"
    assert (0, 0) not in nb, "identity generator (loop)"
    verts = [(x, y) for x in range(m) for y in range(n)]
    idx = {v: i for i, v in enumerate(verts)}
    adj = [set() for _ in verts]; edges = set()
    for v in verts:
        for gen in nb:
            w = mul(v, gen)
            assert w != v
            adj[idx[v]].add(idx[w])
            edges.add(tuple(sorted((idx[v], idx[w]))))
    return adj, sorted(edges)

def check(g, t_claim=None):
    adj, edges = build(g)
    N = len(adj)
    assert N == g["vertices"] and len(edges) == g["edges"], (N, len(edges))
    assert all(len(adj[i]) == g["d"] for i in range(N)), "not regular of degree d"
    # all-pairs BFS distances (no vertex-transitivity assumption)
    D = []
    for s in range(N):
        dist = [-1] * N; dist[s] = 0; dq = deque([s])
        while dq:
            u = dq.popleft()
            for w in adj[u]:
                if dist[w] < 0:
                    dist[w] = dist[u] + 1; dq.append(w)
        assert all(x >= 0 for x in dist), "disconnected"
        D.append(dist)
    diam = max(max(r) for r in D)
    lined = 0
    for i, (a1, b1) in enumerate(edges):
        Da, Db = D[a1], D[b1]
        for (c, dd) in edges[i + 1:]:
            mm = min(Da[c], Da[dd], Db[c], Db[dd])
            if mm + 1 > lined:
                lined = mm + 1
    t = g["t"] if t_claim is None else t_claim
    ok = lined <= t
    print(f"d={g['d']} t={g['t']} N={N} edges={len(edges)} diam={diam} "
          f"line_diam={lined} claim_t={t} {'OK' if ok else 'FAIL'} "
          f"-> h_{g['t']}({g['d']}) >= {len(edges) + 1}")
    return ok

def main():
    data = json.load(open("graphs.json"))
    if "--negative-controls" in sys.argv:
        # Each graph must FAIL the stronger claim t-1 (line diameter is exactly t),
        # and a corrupted generator must be rejected or change the verdict.
        all_rejected = True
        for g in data["graphs"]:
            if check(g, t_claim=g["t"] - 1):
                all_rejected = False
                print("  NEGATIVE CONTROL FAILED: t-1 claim accepted")
        g = dict(data["graphs"][0]); g["a"] = 45  # 45^6 != 1 mod 63
        try:
            check(g); all_rejected = False
            print("  NEGATIVE CONTROL FAILED: wrong a accepted")
        except AssertionError as e:
            print(f"  wrong-a control rejected: {e}")
        print("NEGATIVE CONTROLS", "PASS" if all_rejected else "FAIL")
        return 0 if all_rejected else 1
    ok = all(check(g) for g in data["graphs"])
    print("ALL", "PASS" if ok else "FAIL")
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
