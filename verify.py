#!/usr/bin/env python3
"""Finite checks for Pairing Bounds and Charging Obstructions for Splay Trees.

Standard library only. All combinatorial decisions use integers. Tree nodes are
immutable triples (key, left, right). Keys are consecutive, starting at 1.
"""

import itertools
import math
import random
import sys
from collections import defaultdict, deque
from functools import lru_cache

if not __debug__:
    raise RuntimeError("The checks require assertions. Remove -O.")
sys.setrecursionlimit(8000)


def recurrence(G, b, tau, growing=3):
    """Upper coefficients for truncated traces, including arbitrary resets."""
    F = H = 0
    c = (1 + growing) * tau
    q = 4 + 2 * c
    while G > 1:
        G = (G + b - 1) // b
        H = max((tau + 1) * H, 1 + c + b * c + q * (tau + (tau + 1) * F))
        F = b + 2 * tau + 2 * (tau + 1) * F
    return F, H


def pairing_test():
    for L in (20, 50, 100, 200, 512, 1024):
        G = 1 << L
        d = math.ceil(math.sqrt(2 * L / math.log2(L)))
        b = 1 << ((L + d - 1) // d)
        tau = 3 + math.ceil(30 * math.sqrt(L * math.log2(L)))
        F, H = recurrence(G, b, tau)
        # Three exempt passes. The tail fraction is at most (9/10)^(tau-3).
        assert 4 * (F + 1) * 9 ** (tau - 3) <= 10 ** (tau - 3)
        if L >= 100:
            assert max(F, H) < G
    rng = random.Random(137)
    counts = [0] * 4
    for trial in range(96):
        # A fresh source with a dummy creator 0, valued 1. Every member
        # carries its immutable entry buckets and entry time.
        G, tau, b, n = 64, 5, 4, 128
        f = [1] + [rng.randrange(2, G + 1) for _ in range(n)]
        bucket = lambda i: (f[i] - 1) // 16
        time = changes = outer = activity = 0
        last = [-1] * (n + 1)
        moves = [[] for _ in f]
        target = [[] for _ in f]

        def join(x, u):
            nonlocal time
            time += 1
            assert f[x] > f[u]
            return (x, time, bucket(x), bucket(u))

        blocks = [(0, [join(x, 0) for x in range(1, n + 1)][::-1], 0)]
        local = [0] * 4
        for step in range(400):
            for _ in range(rng.randrange(4)):
                x = rng.randrange(1, n + 1)
                old = bucket(x)
                f[x] = rng.randrange(1, G + 1)
                changes += 1
                time += 1
                if old != bucket(x):
                    moves[x].append(time)
                    last[x] = time
                    outer += 1
            for u in range(1, n + 1):
                if len(target[u]) >= 2 and (not blocks or rng.randrange(8) == 0):
                    blocks.append((u, target[u][::-1], 0))
                    target[u] = []
            if not blocks:
                break
            u, B, p = blocks.pop(rng.randrange(len(blocks)))
            if p == tau or len(B) < 2:
                continue
            if len(B) > 7 and rng.randrange(5) == 0:
                k = rng.randrange(2, len(B) - 1)
                blocks.append((u, B[k:], p))
                B = B[:k]
            survivors = []
            it = iter(B)
            for a in it:
                z = next(it, None)
                if z is None or f[a[0]] == f[z[0]]:
                    survivors.append(a)
                    if z is not None:
                        survivors.append(z)
                    continue
                winner, loser = sorted((a, z), key=lambda ent: f[ent[0]])
                v, s, bv, bu = winner
                w, t, _, _ = loser
                dirty = (
                    last[v] > s
                    or last[w] > t
                    or any(min(s, t) < j < max(s, t) for j in moves[u])
                )
                kind = 0 if dirty else 1 if bv > bu else 2 if bucket(w) == bv else 3
                if kind == 3:
                    assert bucket(w) > bv
                local[kind] += 1
                activity += 1
                survivors.append(winner)
                target[v].append(join(w, v))
            blocks.append((u, survivors, p + 1))
        F, H = recurrence(G, b, tau)
        assert local[0] <= (4 * tau + 1) * outer
        assert local[1] <= b * (n + 4 * tau * outer)
        assert local[3] <= tau * (2 * n + (4 + 8 * tau) * outer + local[2])
        assert activity <= F * n + H * changes
        counts = [x + y for x, y in zip(counts, local)]
    assert min(counts) > 0
    print(
        "T1    6 integer tail certificates and 96 reset/split traces, case counts", counts
    )


def phase_test():
    # For offset j/q, floor(log2(x)+j/q) uses the bit length of x^q * 2^j.
    q = 37
    for j in range(q):
        a = [((x**q << j).bit_length() - 1) // q for x in range(101)]
        for y in range(2, 101):
            for x in range(1, y):
                assert a[y - x] <= a[y]
                if a[x] == a[y]:
                    assert a[y - x] < a[y]
    for y in range(2, 101):
        for x in range(1, y):
            hits = sum(
                ((y**q << j).bit_length() - 1) // q
                > (((y - x) ** q << j).bit_length() - 1) // q
                for j in range(q)
            )
            if y >= 2 * (y - x):
                assert hits == q
            else:
                assert (
                    (y - x) ** q << max(0, hits - 1)
                    <= y**q
                    <= (y - x) ** q << (hits + 1)
                )
            for k in (3, 8, 32):
                if x * k < y:
                    assert y**k < 8 * (y - x) ** k
    for a, b in itertools.product(range(-48, 49), repeat=2):
        assert 1 + abs(a + b) <= (1 + abs(a)) * (1 + abs(b))
        assert abs(a) + abs(b) - abs(a - b) == (
            2 * min(abs(a), abs(b)) if a * b > 0 else 0
        )
    print(
        "T2/11 4,950 gap pairs, 37 rational phases, tiny drops and variation identities"
    )


def sorting(pi):
    n = len(pi)
    g = list(pi)
    children = [[] for _ in pi]
    bits = []
    active = list(range(n))
    first = []
    for rank in range(1, n + 1):
        assert active
        owner = rank - 1
        while len(active) >= 2:
            out = []
            for i in range(0, len(active) - 1, 2):
                u, v = active[i : i + 2]
                assert g[u] == pi[u] - owner and g[v] == pi[v] - owner
                bits.append(int(g[u] > g[v]))
                if bits[-1]:
                    u, v = v, u
                g[v] -= g[u]
                assert g[v] == pi[v] - pi[u] > 0
                if rank == 1:
                    first.append(g[v])
                children[u].append(v)
                out.append(u)
            assert 3 * (len(active) // 2) >= len(active)
            active = out + (active[-1:] if len(active) % 2 else [])
        (u,) = active
        assert pi[u] == rank
        active = children[u][::-1]
    assert not active
    return bytes(bits), first


def tv(seq):
    return sum(abs(a - b) for a, b in zip(seq, seq[1:]))


def sorting_test():
    total = 0
    for n in range(2, 9):
        words = {sorting(p)[0] for p in itertools.permutations(range(1, n + 1))}
        assert len(words) == math.factorial(n)
        ordered = sorted(words)
        assert all(not y.startswith(x) for x, y in zip(ordered, ordered[1:]))
        d = max(map(len, words))
        assert sum(1 << (d - len(w)) for w in words) <= (1 << d)
        assert (1 << sum(map(len, words))) >= len(words) ** len(words)
        total += len(words)
    for k in range(4, 11):
        n = 1 << k
        for pi in [
            list(range(1, n + 1)),
            random.Random(k).sample(range(1, n + 1), n),
            [int(format(i, "0%db" % k)[::-1], 2) + 1 for i in range(n)],
        ]:
            _, first = sorting(pi)
            V = tv(pi)
            assert sum(first) <= k * V
            for h in [2, 4, 8, 16, 32, 64]:
                p = 0
                while V * 3**p < n * h * 2**p:
                    p += 1
                assert h * sum(x >= h for x in first) <= (p + 1) * V
    print(
        "T5/6  %d permutations through size 8, exact code lengths and 21 variation tests"
        % total
    )


def path(T, key):
    ans = []
    while T:
        v, l, r = T
        ans.append(v)
        if v == key:
            return ans
        T = l if key < v else r
    raise AssertionError(key)


def rot(T, x):
    v, l, r = T
    if x < v:
        if l[0] == x:
            return x, l[1], (v, l[2], r)
        return v, rot(l, x), r
    if r[0] == x:
        return x, (v, l, r[1]), r[2]
    return v, l, rot(r, x)


def splay(T, x):
    p = path(T, x)
    while len(p) > 2:
        a, b, c = p[-3:]
        T = rot(rot(T, b if (a < b) == (b < c) else x), x)
        p[-3:] = [x]
    return rot(T, x) if len(p) == 2 else T


def spine(keys):
    T = None
    for key in reversed(list(keys)):
        T = key, None, T
    return T


def balanced(keys):
    if keys:
        k = len(keys) // 2
        return keys[k], balanced(keys[:k]), balanced(keys[k + 1 :])


def inorder(T):
    return inorder(T[1]) + [T[0]] + inorder(T[2]) if T else []


@lru_cache(None)
def all_bsts(keys):
    if not keys:
        return (None,)
    return tuple(
        (k, L, R)
        for i, k in enumerate(keys)
        for L in all_bsts(keys[:i])
        for R in all_bsts(keys[i + 1 :])
    )


def info(T):
    # Internal key i is represented by 2*i. Nulls are odd.
    depth, parent = {}, {}

    def visit(t, p, d, lo):
        v = 2 * t[0] if t else 2 * lo + 1
        depth[v], parent[v] = d, p
        if t:
            visit(t[1], v, d + 1, lo)
            visit(t[2], v, d + 1, t[0])

    visit(T, None, 0, 0)
    return depth, parent


def children(S, depth, owner=None):
    out = defaultdict(list)

    def walk(t, lo):
        if not t:
            return 2 * lo + 1
        k, l, r = t
        group = walk(l, lo), 2 * k, walk(r, k)
        u = min(group, key=depth.get)
        for v in group:
            if v != u:
                out[u, v > u].append(v)
        return u

    walk(S, 0)
    return [sorted(B) for (u, side), B in out.items() if owner is None or owner == u]


def ancestors(v, p):
    a = set()
    while v is not None:
        a.add(v)
        v = p[v]
    return a


def interior(B, d, p):
    if not B:
        return set()
    # Compute the genuine LCA, even for non-closed filtered subsets.
    chains = [ancestors(x, p) for x in sorted(B)]
    return set.union(*chains) - chains[0] - chains[-1]


def snapshots():
    pairs = 0
    for n in range(1, 6):
        trees = all_bsts(tuple(range(1, n + 1)))
        for T in trees:
            d, p = info(T)
            anc = {i: ancestors(i, p) for i in d}
            for S in trees:
                seen = set()
                for B in children(S, d):
                    for i, a in enumerate(B):
                        for j in range(i, len(B)):
                            lca = max(anc[a] & anc[B[j]], key=d.get)
                            assert lca == min(B[i : j + 1], key=d.get)
                            U = interior(B[i : j + 1], d, p)
                            assert U <= interior(B, d, p)
                    D = interior(B, d, p)
                    assert not seen & D
                    seen |= D
                assert len(seen) <= 2 * n + 1
                pairs += 1
    rng = random.Random(17)
    for _ in range(100):
        n = 63
        T = balanced(list(range(1, n + 1)))
        _, p0 = info(T)
        hit = set()
        for j in range(41):
            d, p = info(T)
            hit |= {x for x in d if d[x] <= 2}
            assert len(set.union(*(ancestors(x, p0) for x in hit))) <= 7 + 5 * j
            v = rng.choice(
                [x for x in d if x % 2 == 0 and d[x] and (j % 2 or d[x] <= 3)]
            )
            T = rot(T, v // 2)
    print(
        "T7/8  %d exhaustive snapshot pairs and 4,100 shallow-hit prefix bounds" % pairs
    )


def drift_test():
    # D is relative to the initial tree, including nulls. A later live
    # participant reaches depth <= C. Its entry gap is bounded at ALL times.
    C = 2
    checks = 0
    for n in range(2, 6):
        for T in all_bsts(tuple(range(1, n + 1))):
            d0, _ = info(T)
            for k in range(1, n + 1):
                if k == T[0]:
                    continue
                U = rot(T, k)
                for j in range(1, n + 1):
                    if j == U[0]:
                        continue
                    ds = [d0, info(U)[0], info(rot(U, j))[0]]
                    D = max(abs(d[v] - d0[v]) for d in ds for v in d)
                    for v in d0:
                        if min(d[v] for d in ds) <= C:
                            assert max(d[v] for d in ds) <= C + 2 * D
                        for u in d0:
                            g0 = d0[v] - d0[u]
                            if g0 <= 0:
                                continue
                            for d in ds:
                                sigma = d[v] - d[u] - g0
                                assert abs(sigma) <= 4 * D
                                if any(s[u] <= C for s in ds):
                                    for w in d:
                                        if min(s[w] for s in ds) <= C:
                                            assert abs(d[v] - d[w] - g0) <= 4 * D + C
                    checks += 1
    print(
        "T4    %d two-rotation drift histories with nulls, transfers and activation"
        % checks
    )


def flatten(T):
    """Shallow rotations to the right spine, recorded as (promoted, demoted)."""
    moves = []

    def step(x):
        nonlocal T
        a = path(T, x)
        assert len(a) <= 3
        moves.append((x, a[-2]))
        T = rot(T, x)

    while T and T[2]:
        step(T[2][0])
    while T and T[1]:
        if T[1][2]:
            step(T[1][2][0])
        else:
            step(T[1][0])
    assert T == spine(inorder(T)) and len(moves) <= 2 * len(inorder(T))
    return moves


def reshape(A, B):
    assert inorder(A) == inorder(B)
    return [x for x, y in flatten(A)] + [y for x, y in reversed(flatten(B))]


def top(T, keys):
    if T and T[0] in keys:
        return T[0], top(T[1], keys), top(T[2], keys)


def four_table():
    trees = all_bsts((1, 2, 3, 4))
    table = {}
    for A in trees:
        paths = {A: ()}
        q = deque([A])
        while q:
            U = q.popleft()
            for x in range(1, 5):
                V = splay(U, x)
                if V not in paths:
                    paths[V] = paths[U] + (x,)
                    q.append(V)
        assert len(paths) == 14
        for B, w in paths.items():
            table[A, B] = w
    return table


TABLE = four_table()


def rename(T, lookup):
    if T:
        return lookup[T[0]], rename(T[1], lookup), rename(T[2], lookup)


def sample(h, r):
    """Construct the two starting trees. Lower and upper fillers alternate."""
    s = list(range(1, h + 1))  # sentinel followed by h-1 preparation keys
    x = [None] + [h + 2 * i - 1 for i in range(1, h + 1)]
    p = [None] + [v + 1 for v in x[1:]]
    lo = list(range(x[h] + 1, x[h] + 1 + r))
    f = lo[-1] + 1
    p[h], z, t, d, e = range(f + 1, f + 6)
    hi = list(range(e + 1, e + 1 + r))
    b = hi[-1] + 1
    tooth = (x[1], None, None)
    for i in range(2, h + 1):
        F = (f, spine(lo), None) if i == h else None
        tooth = (p[i - 1], (s[h + 1 - i], None, tooth), (x[i], None, F))
    S = (
        s[0],
        None,
        (z, (p[h], tooth, None), (d, spine([t]), (b, (e, None, spine(hi)), None))),
    )
    center = (z, spine([p[h]]), (d, spine([t]), None))
    U = (f, None, (e, center, None))
    for a, c in reversed(list(zip(lo, reversed(hi)))):
        U = (a, None, (c, U, None))
    U = (b, U, None)
    for i in range(h, 0, -1):
        U = (x[i], spine([p[i - 1]]) if i > 1 else None, U)
    for a in reversed(s):
        U = (a, None, U)
    assert inorder(S) == inorder(U) == list(range(1, b + 1)) and b == 3 * h + 2 * r + 6
    return S, U, s, x, p, b, z, f, e, t, d, lo, hi, center


def triples(S, x, dep):
    """Disjoint zig-zig triples in the ternary representation."""

    def rep(T, lo):
        return min([2 * v for v in inorder(T)], key=dep.get) if T else 2 * lo + 1

    chain = []
    while S[0] != x:
        v, l, r = S
        chain.append((v, rep(l, v - 1)) if v < x else (v, rep(r, v)))
        S = r if v < x else l
    while len(chain) >= 2:
        (a, A), (c, C) = chain[-2:]
        del chain[-2:]
        if (a < x) == (c < x):
            yield A, 2 * a, C


def witness(h, r, rounds):
    S, T, s, x, p, b, z, f, e, t, d, lo, hi, center = sample(h, r)
    S0, T0 = S, T
    cost = scost = rotations = m = maxdepth = 0
    previous = None
    total_tv = total_interior = 0

    def step(a, v=None):
        nonlocal T, S, scost, cost, rotations, m, maxdepth
        # Move to the lower node, rotate there, then visit the root if needed.
        cost += 1
        if v is not None:
            depth = len(path(T, v)) - 1
            assert 1 <= depth <= 3
            maxdepth = max(maxdepth, depth)
            T = rot(T, v)
            rotations += 1
            cost += depth + 1 + len(path(T, v)) - 1
        assert T[0] == a
        scost += 2 * len(path(S, a)) - 1
        m += 1
        S = splay(S, a)
        assert S[0] == a

    def fixed(target, atomic=()):
        # Omit specified hanging subtrees from the top transformation.
        assert T[0] == S[0] == target[0]
        keys = set(inorder(T)) - set(atomic)
        for i in (1, 2):
            for v in reshape(top(T[i], keys), top(target[i], keys)):
                step(target[0], v)
        assert T == target

    def reset():
        # Mirror each shallow rotation by a bounded word on a four-key top.
        nonlocal S
        fixed(S)
        for v in reshape(S, S0):
            A, B = S, rot(S, v)
            keys = set(path(A, v))
            while len(keys) < 4:
                keys.add(
                    next(
                        u
                        for u in inorder(A)
                        if u not in keys and set(path(A, u)[:-1]) <= keys
                    )
                )
            ordered = sorted(keys)
            ix = {u: j + 1 for j, u in enumerate(ordered)}
            word = TABLE[rename(top(A, keys), ix), rename(top(B, keys), ix)]
            for j in word:
                u = ordered[j - 1]
                if T[0] != u:
                    side = 1 if u < T[0] else 2
                    tmp = T[side]
                    while tmp[0] != u:
                        tmp = rot(tmp, u)
                    for k in reshape(top(T[side], keys), top(tmp, keys)):
                        step(T[0], k)
                    step(u, u)
                else:
                    step(u)
            assert S == B
            fixed(B, set(inorder(B)) - keys)
        assert S == S0
        fixed(T0)

    for epoch in range(rounds):
        start = m, rotations, cost, scost
        # Track just the membership chains used in the proof, in doubled
        # coordinates. A node outside the tracked groups can be a singleton.
        groups = {}
        marked = []
        events = []
        opened = {}
        pre = {}

        def check_group(owner, B):
            D, _ = info(T)
            ok = any(
                all(w in A for w in B)
                and [v for v in A if min(B) <= v <= max(B)] == sorted(B)
                for A in children(S, D, owner)
            )
            assert ok, (owner, B)
            if owner is not None:
                assert all(D[w] - D[owner] == pre[owner][w] for w in B)

        def run(a, turn=True):
            nonlocal T, cost, rotations, maxdepth
            if turn:
                assert path(T, a) == [T[0], a]
                # Split the literal step for pre-splay inspection.
                T = rot(T, a)
                rotations += 1
                cost += 2
                maxdepth = max(maxdepth, 1)
            assert T[0] == a
            D, P = info(T)
            for u in list(opened):
                check_group(u, opened[u])
            source = children(S, D)
            for triple in triples(S, a, D):
                winner = min(triple, key=D.get)
                losers = [v for v in triple if v != winner]
                if winner == triple[-1]:
                    losers.reverse()
                for loser in losers:
                    # Name the original growing block by (creator, side).
                    gid = (winner, loser > winner)
                    old = groups.get(loser, ("singleton", loser))
                    internal = old == groups.get(winner, ("singleton", winner))
                    if internal:
                        assert (
                            D[loser] - D[winner]
                            == predecessor[old][loser] - predecessor[old][winner]
                        )
                        assert any(loser in Q and winner in Q for Q in source)
                    events.append((old, winner, loser, gid, internal))
                    groups[loser] = gid
                    predecessor[gid][loser] = D[loser] - D[winner]
            step(a)
            return D, P

        predecessor = defaultdict(dict)
        for j in range(1, h):
            i = h + 1 - j
            run(s[j])
            u = 2 * x[i]
            pair = [2 * p[i], 2 * x[i + 1] if i < h else 2 * p[h] + 1]
            gid = (u, True)
            assert all(groups[w] == gid for w in pair)
            assert all(not ev[4] for ev in events if ev[3] == gid)
            pre[u] = dict(predecessor[gid])
            opened[u] = pair
            check_group(u, pair)
        for i in range(1, h + 1):
            u = 2 * x[i]
            if i > 1:
                check_group(
                    u, [2 * p[i], 2 * x[i + 1] if i < h else 2 * p[h] + 1, 2 * z, 2 * b]
                )
            D, P = run(x[i])
            if i < h:
                v = 2 * x[i + 1]
                B = opened[v] + [2 * z, 2 * b]
                gid = (v, True)
                assert all(groups[w] == gid for w in B)
                assert all(D[w] - D[v] == predecessor[gid][w] for w in B)
                pre[v] = dict(predecessor[gid])
                check_group(v, B)
                del opened[v]
                if i + 1 <= h - 2:
                    marked.append((gid, B, D, P))

        assert groups[2 * p[h] + 1] == groups[2 * z] == (2 * b, False)
        run(b)
        assert groups[2 * p[h] + 1] == (2 * z, False)
        # Expose f and e without rotating through the three-key subtree at z.
        X = (x[h], T[1][1], spine(lo))
        target = (b, (f, X, (e, center, spine(hi))), None)
        fixed(target, inorder(center))
        run(f)
        step(f, e)
        run(e)
        last = [2 * f + 1, 2 * p[h], 2 * p[h] + 1]
        assert all(groups[v] == (2 * z, False) for v in last)
        check_group(None, last)
        # Expose t. The three members below z stay in the same left segment.
        target = (
            e,
            (t, (f, X, (z, spine([p[h]]), None)), spine([d])),
            (b, spine(hi), None),
        )
        fixed(target, [p[h]])
        check_group(None, last)
        run(t)
        assert events[-1][0] == (2 * z, False) and events[-1][4]
        # Reverse-time closure. The displayed subtrace has at most two
        # nonempty passes per marked block, so both passes are significant.
        used = {src for src, w, l, gid, same in events if same}
        live = set()
        for src, w, l, gid, same in reversed(events):
            if same and gid in used:
                live.add((src, w))
                if (gid, l) in live:
                    live.add((src, l))
        assert ((2 * b, False), 2 * z) in live
        assert (2 * z, False) in used
        vt = it = 0
        for gid, B, D, P in marked:
            V = sorted(v for v in B if (gid, v) in live)
            assert {2 * b, 2 * z, 2 * x[x.index(gid[0] // 2) + 1]} <= set(V)
            assert any(g == gid and not internal for _, _, _, g, internal in events)
            W = interior(V, D, P)
            assert len(W) == 2 * r + 3 and D[2 * z] - D[2 * b] == 2 * r + 3
            assert tv([D[v] for v in V]) == 4 * r + 6 + h - x.index(gid[0] // 2)
            vt += tv([D[v] for v in V])
            it += len(W)
        assert len(marked) == h - 3
        assert it == (h - 3) * (2 * r + 3)
        assert vt == (h - 3) * (4 * r + 6) + (h - 3) * h // 2
        total_tv += vt
        total_interior += it
        reset()
        assert S == S0 and T == T0
        current = tuple(v - w for v, w in zip((m, rotations, cost, scost), start)) + (
            vt,
            it,
        )
        assert previous is None or previous == current
        previous = current
    assert maxdepth <= 3 and rotations <= m
    return (m, rotations, cost, scost, total_tv, total_interior), maxdepth


def periodic_test():
    print("T12   four-key directed diameter", max(map(len, TABLE.values())))
    for h in (5, 8, 16, 32):
        a, d = witness(h, h, 1)
        b, k = witness(h, h, 4)
        assert b == tuple(4 * x for x in a) and d == k == 3
        print(
            "    h=%2d: m=%d rotations=%d cost=%d splay=%d TV=%d interior=%d, exact x4"
            % ((h,) + a)
        )


def live_test():
    """Replay sorting as a truncated trace with a full backward projection."""
    checked = 0
    for n in (31, 64, 257, 512):
        for seed in (1, 7, 19):
            pi = random.Random(seed).sample(range(1, n + 1), n)
            for tau in (2, 4, 7):
                lists = defaultdict(list)
                lists[0] = pi
                events = []
                late = 0
                for src in range(n):
                    B = lists[src]
                    p = 0
                    while len(B) > 1:
                        out = []
                        for j in range(0, len(B) - 1, 2):
                            v, w = sorted(B[j : j + 2])
                            events.append((src, p, v, w))
                            late += int(p >= tau)
                            out.append(v)
                            lists[v].insert(0, w)
                        B = out + (B[-1:] if len(B) % 2 else [])
                        p += 1
                assert late * 3**tau <= (n + len(events)) * 2**tau
                used = {src for src, p, v, w in events if p < tau}
                live = set()
                retained = set()
                for src, p, v, w in reversed(events):
                    if p < tau and v in used:
                        live.add((src, v))
                        if (v, w) in live:
                            live.add((src, w))
                            retained.add((src, p, v, w))
                # Each creator in these sorting plays grows just one list.
                # A membership is uniquely specified by (creator, member).
                dead = sum(p < tau and v not in used for src, p, v, w in events)
                starts = {(0, w) for w in pi if (0, w) in live}
                starts.update(
                    (v, w) for src, p, v, w in events if p >= tau and (v, w) in live
                )
                Z = len(starts)
                Astar = len(retained)
                assert live == starts | {(v, w) for _, _, v, w in retained}
                assert len(live) == Z + Astar
                assert dead <= n + late
                assert len(events) - late - dead <= tau * (Z + Astar)
                assert len(events) - late <= n + late + tau * (Z + Astar)

                # Count unit changes with a bottom and a spare top label.
                # Each start raises a free element to G and settles it.
                G = 4 + (n - 1).bit_length()

                def label(gap):
                    assert 1 <= gap <= n
                    return 1 + gap.bit_length()

                paid = sum(G - 1 + G - label(w - u) for u, w in starts)
                falls = ties = 0
                exits = set(live)
                active = defaultdict(list)
                active[0] = [v for v in pi if (0, v) in live]
                for event in events:
                    src, p, v, w = event
                    if event in retained:
                        assert abs(active[src].index(v) - active[src].index(w)) == 1
                        # Here the permanent priorities are the keys themselves.
                        win, lose = label(v - src), label(w - src)
                        drop = lose - label(w - v)
                        tie = int(win == lose)
                        assert 1 <= win - tie < lose < G
                        assert drop >= tie
                        falls += drop
                        ties += tie
                        exits.remove((src, w))
                    if (src, w) in live:
                        active[src].remove(w)
                    if (v, w) in live:
                        assert p >= tau or event in retained
                        active[v].insert(0, w)
                # Delete the final survivors as well as the omitted losers.
                clears = sum(label(w - u) - 1 for u, w in exits)
                assert len(exits) == Z and ties <= falls <= G * Z
                assert paid + falls + clears == 2 * (G - 1) * Z
                V = paid + falls + clears + 2 * ties
                assert V <= 4 * G * Z and Astar <= G * Z + 2 * tau * V
                checked += 1
    print(
        "T3/4  %d projections with paid starts, dead targets and unit changes"
        % checked
    )


def worked_junction():
    """The ten-key junction in Section 3, with doubled symbol coordinates."""

    def leaf(k):
        return k, None, None

    at_five = (5, (4, leaf(3), None), (6, None, leaf(7)))
    S = (10, (2, leaf(1), (8, at_five, leaf(9))), None)
    at_six = (6, leaf(5), (8, leaf(7), (9, None, leaf(10))))
    T = (1, None, (4, (3, leaf(2), None), at_six))
    assert inorder(S) == inorder(T) == list(range(1, 11))
    before, _ = info(T)
    after, _ = info(rot(T, 6))

    def side_list(depth, owner, right):
        # children() sorts by inorder key. Right lists run in reverse.
        (block,) = (
            b for b in children(S, depth, 2 * owner) if (b[0] > 2 * owner) == right
        )
        return block[::-1] if right else block

    parent = side_list(before, 1, True)
    old = side_list(before, 4, True)
    assert parent == [21, 20, 8, 4, 3] and old == [18, 16, 12, 10, 9]
    assert side_list(after, 1, True) == parent[:2] + [12] + parent[3:]
    assert side_list(after, 6, False) == [8, 10] + side_list(before, 6, False)
    assert side_list(after, 4, True) == old[4:]
    assert side_list(after, 6, True) == old[:2] + side_list(before, 6, True)
    change = {v: after[v] - before[v] for v in before}
    shift = before[8] - before[12]
    for v in old[:2]:
        updated = shift + change[v] - change[12]
        assert shift == updated == -1
        assert before[v] - before[8] == after[v] - after[12] - updated
    assert before[16] - before[8] == 2
    for v, u, expected in ((12, 2, (1, 0)), (10, 12, (0, 1)), (8, 12, (-2, 0))):
        offset = before[v] - before[u] - 1
        updated = offset + change[v] - change[u]
        assert after[v] - after[u] - updated == 1
        assert (offset, updated) == expected
    print("Sec 3 ten-key junction, parent exchange, child lists and signed offsets")


def junction_test():
    """Per-path offset variation under a reversible depth-two rotation."""

    def variation(S, T):
        d, _ = info(T)
        return sum(
            tv([0] + [d[w] - d[u] for w in B] + [0])
            for u in d
            for B in children(S, d, u)
        )

    for r in (5, 6, 7, 8, 16, 31, 32, 64):
        top = r + 3
        v = top + 1
        a = 2 + r // 2
        b = a + 1
        rem = deque(range(2, top))
        seq = [rem.popleft() if i % 2 == 0 else rem.pop() for i in range(r - 1)]
        assert list(rem) == [a, b]
        T = spine([a, b])
        for i in reversed(seq):
            T = (i, None, T) if i < a else (i, T, None)
        T = (1, None, (top, T, spine([v])))
        S = (
            1,
            None,
            (
                a,
                spine(range(2, a)),
                (v, (b, None, (top, spine(range(b + 1, top)), None)), None),
            ),
        )
        U = rot(T, v)
        assert inorder(S) == inorder(T) and rot(U, top) == T
        assert len(path(T, v)) == len(path(U, top)) == 3 and splay(S, 1) == S
        assert variation(S, U) - variation(S, T) == 2 * r
    print("T10   8 exact sentinel increments from reversible depth-two rotations")


def sweep_test():
    """Check the separate singleton-refinement family, r=h^2."""
    for h in (5, 8, 12, 16):
        r = h * h
        _, T, s, x, p, b, z, f, e, t, d, lo, hi, _ = sample(h, r)
        # Keep the earlier s keys on the left spine after the initial scan.
        for a in s[1:]:
            T = rot(T, a)
        P = None
        for i in range(h, 0, -1):
            tooth = (x[i], None, (f, spine(lo), None) if i == h else None)
            P = (p[i], tooth, P)
        S = (s[-1], T[1], (z, P, (b, (t, None, spine([d, e] + list(hi))), None)))
        assert inorder(S) == inorder(T)
        for i in range(1, h):
            assert path(T, x[i]) == [T[0], x[i]]
            T = rot(T, x[i])
            dep, _ = info(T)
            triple = next(triples(S, x[i], dep))
            assert triple == (2 * b, 2 * z, 2 * x[i + 1])
            assert min(triple, key=dep.get) == 2 * x[i + 1]
            assert dep[2 * z] - dep[2 * b] == 2 * r + 3
            if i >= 2:
                # The two adjacent nulls belong to unchanged singletons.
                left, right = 2 * z - 1, 2 * z + 1
                assert any(left in B for B in children(S, dep, 2 * x[h]))
                assert any(right in B for B in children(S, dep, 2 * hi[-1]))
                l = dep[left] - dep[2 * x[h]]
                q = dep[right] - dep[2 * hi[-1]]
                old = dep[2 * z] - dep[2 * x[i]]
                assert (l, q, old) == (2 * r + 6, 2 * r + 4, 2 * r + 4 + h - i)
                for shift in (0, dep[2 * b] - dep[2 * x[i + 1]]):
                    inc = tv([l, shift, q]) - tv([l, old, q])
                    assert abs(inc - 4 * r) <= 4 * h
            S = splay(S, x[i])
            assert any(
                2 * z in B and 2 * b in B for B in children(S, dep, 2 * x[i + 1])
            )
    print("T9/10 4 singleton sweeps, insertion differences and global shift variation")


def repeat_test():
    def evaluate(seq, n):
        T = U = spine(range(1, n + 1))
        seen = False
        previous = None
        visits = full = 0
        for x in seq:
            repeat = x == previous
            if repeat and not seen:
                T = balanced(list(range(1, n + 1)))
                seen = True
            if seen:
                T = splay(T, x)
            previous = x
            if repeat:
                visits += 1
                full += 1
                continue
            V = T
            while V[0] != x:
                V = rot(V, x)
            depth = len(path(U, x)) - 1
            visits += 1 + depth
            full += 1 + 2 * depth

            # Restrict the rebuild to the common top that needs rearrangement.
            def changed(A, B):
                if A == B:
                    return set()
                if A[0] != B[0]:
                    return set(inorder(A))
                return {A[0]} | changed(A[1], B[1]) | changed(A[2], B[2])

            # Trim identical hanging subtrees even when roots differ.
            def subtrees(A):
                return set() if not A else {A} | subtrees(A[1]) | subtrees(A[2])

            same = subtrees(U) & subtrees(V)
            keys = changed(U, V) - {a[0] for a in same}
            for v in reshape(top(U, keys), top(V, keys)):
                d = len(path(U, v)) - 1
                assert 1 <= d <= 2
                full += 2 * d
                U = rot(U, v)
            assert U == V
        return visits, full

    for n, m in [(30, 20), (64, 64), (128, 128)]:
        X = [1, n] * m
        a, b = evaluate(X, n)
        c, d = evaluate([1] + X, n)
        assert a == m * (n + 2) - 1 and a > c and b > d
        assert c <= 2 + n + 3 * (2 * m - 2)
        assert d <= 2 + 18 * n + 53 * (2 * m - 2)
        if n == 30:
            assert (a, c, b, d) == (639, 108, 12392, 689)
            print(
                "P2    search visits %d/%d, explicit return-and-rebuild costs %d/%d"
                % (a, c, b, d)
            )
    # The logarithmic separation counts schedules, including initial shapes.
    # Check a finite union bound for n=2^k and n blocks via logarithms
    # rounded upward to integers. A bad block has a shallow key.
    for k in (64, 128, 256, 512, 1024):
        n = 1 << k
        B = k // 32
        K = n // B
        assert (1 << B) * (1 << (k // 2)) <= K
        assert 2 + 4 * B + 1 < k // 4
    print("T13   5 offline schedule-count margins")


if __name__ == "__main__":
    pairing_test()
    worked_junction()
    phase_test()
    live_test()
    drift_test()
    sorting_test()
    snapshots()
    junction_test()
    sweep_test()
    periodic_test()
    repeat_test()
    print("All finite checks passed.")
