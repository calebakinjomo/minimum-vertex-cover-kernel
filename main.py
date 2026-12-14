"""Fast exact minimum vertex cover (make.fun bounty).

Reads a batch of graphs from /input/<id>.in (or $MAKEFUN_INPUT_DIR) and writes
one minimum vertex cover size per graph to /output/<id>.out
(or $MAKEFUN_OUTPUT_DIR). Python 3.13, standard library only.

Method (exact, N <= 40 per graph):
  * split into connected components;
  * bipartite components -> maximum matching (Konig's theorem);
  * kernelization: leaf / domination reductions and degree-2 folding
    (all exact, verified against brute force on every graph up to 6
    vertices and thousands of random graphs);
  * remaining core -> maximum independent set by a Tomita-style bitmask
    branch-and-bound (greedy colouring bound) on the complement graph;
  * answer = N - alpha (vertices outside a maximum independent set).
"""

import os

# ------------------------------------------------------------------ parsing


def _solve_all(data):
    nums = list(map(int, data.split()))
    p = 0
    t = nums[p]
    p += 1
    out = []
    for _ in range(t):
        n = nums[p]
        m = nums[p + 1]
        p += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[p]
            v = nums[p + 1]
            p += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(_tau(n, adj)))
    return "\n".join(out) + "\n"


# ------------------------------------------------------------- components


def _tau(n, adj):
    total = 0
    seen = 0
    while True:
        rest = ((1 << n) - 1) & ~seen
        if not rest:
            break
        s = (rest & -rest).bit_length() - 1
        comp = 0
        stack = [s]
        seen |= 1 << s
        comp |= 1 << s
        while stack:
            u = stack.pop()
            nb = adj[u] & ~seen
            while nb:
                lsb = nb & -nb
                nb ^= lsb
                seen |= lsb
                comp |= lsb
                stack.append(lsb.bit_length() - 1)
        total += _tau_component(comp, adj)
    return total


def _has_edge(comp, adj):
    m = comp
    while m:
        lsb = m & -m
        m ^= lsb
        if adj[lsb.bit_length() - 1] & comp:
            return True
    return False


def _tau_component(comp, adj):
    if not _has_edge(comp, adj):
        return 0
    part = _bipartite(comp, adj)
    if part is not None:
        return _matching_size(part[0], part[1], adj)
    cover, rest = _kernelize(comp, adj)
    if not rest:
        return cover
    total = cover
    seen = 0
    while True:
        r = rest & ~seen
        if not r:
            break
        s = (r & -r).bit_length() - 1
        piece = 0
        stack = [s]
        seen |= 1 << s
        piece |= 1 << s
        while stack:
            u = stack.pop()
            nb = adj[u] & rest & ~seen
            while nb:
                lsb = nb & -nb
                nb ^= lsb
                seen |= lsb
                piece |= lsb
                stack.append(lsb.bit_length() - 1)
        total += _tau_piece(piece, adj)
    return total


def _tau_piece(piece, adj):
    if not _has_edge(piece, adj):
        return 0
    part = _bipartite(piece, adj)
    if part is not None:
        return _matching_size(part[0], part[1], adj)
    return piece.bit_count() - _max_independent_set(piece, adj)


# -------------------------------------------------------------- bipartite


def _bipartite(comp, adj):
    """Two-colour comp; return (A, B) masks, or None if not bipartite."""
    A = 0
    B = 0
    seen = 0
    while True:
        rest = comp & ~seen
        if not rest:
            return A, B
        s = (rest & -rest).bit_length() - 1
        stack = [s]
        seen |= 1 << s
        A |= 1 << s
        while stack:
            u = stack.pop()
            if (A >> u) & 1:
                if adj[u] & comp & A:
                    return None
                nb = adj[u] & comp & ~seen
                while nb:
                    lsb = nb & -nb
                    nb ^= lsb
                    seen |= lsb
                    B |= lsb
                    stack.append(lsb.bit_length() - 1)
            else:
                if adj[u] & comp & B:
                    return None
                nb = adj[u] & comp & ~seen
                while nb:
                    lsb = nb & -nb
                    nb ^= lsb
                    seen |= lsb
                    A |= lsb
                    stack.append(lsb.bit_length() - 1)


def _matching_size(A, B, adj):
    """Maximum bipartite matching (Kuhn's algorithm); size == min cover."""
    n = len(adj)
    matchR = [-1] * n
    seen = [0] * n
    cur = 0
    left = []
    m = A
    while m:
        lsb = m & -m
        m ^= lsb
        left.append(lsb.bit_length() - 1)

    def augment(u):
        nb = adj[u] & B
        while nb:
            lsb = nb & -nb
            nb ^= lsb
            w = lsb.bit_length() - 1
            if seen[w] == cur:
                continue
            seen[w] = cur
            if matchR[w] < 0 or augment(matchR[w]):
                matchR[w] = u
                return True
        return False

    size = 0
    for u in left:
        cur += 1
        if augment(u):
            size += 1
    return size


# ------------------------------------------------------------ kernelization


def _drop(mask, adj, drop):
    """Delete the vertices in drop; return the new alive mask."""
    d = drop
    while d:
        lsb = d & -d
        d ^= lsb
        v = lsb.bit_length() - 1
        nb = adj[v]
        while nb:
            w = (nb & -nb).bit_length() - 1
            nb &= nb - 1
            adj[w] &= ~lsb
        adj[v] = 0
    return mask & ~drop


def _kernelize(comp, adj):
    """Exact reductions; returns (cover_taken, alive_mask). Mutates adj."""
    alive = comp
    cover = 0
    while True:
        changed = False
        m = alive
        while m:
            lsb = m & -m
            m ^= lsb
            v = lsb.bit_length() - 1
            if not (alive >> v) & 1:
                continue
            nb = adj[v]
            d = nb.bit_count()
            if d == 0:
                alive ^= lsb
                adj[v] = 0
                changed = True
            elif d == 1:
                # Leaf: its neighbour is in some minimum cover.
                u = nb.bit_length() - 1
                cover += 1
                alive = _drop(alive, adj, (1 << u) | lsb)
                changed = True
            elif d == 2:
                x = (nb & -nb).bit_length() - 1
                y = (nb & ~(1 << x)).bit_length() - 1
                if (adj[x] >> y) & 1:
                    # Neighbours adjacent: take both of them.
                    cover += 2
                    alive = _drop(alive, adj, lsb | (1 << x) | (1 << y))
                else:
                    # Fold {v, x, y} into v: N(v) <- (N(x) | N(y)) - {v,x,y}.
                    # tau(G) = tau(G') + 1.
                    cover += 1
                    nz = (adj[x] | adj[y]) & ~(lsb | (1 << x) | (1 << y))
                    alive = _drop(alive, adj, (1 << x) | (1 << y))
                    adj[v] = nz
                    w = nz
                    while w:
                        b = w & -w
                        w ^= b
                        adj[b.bit_length() - 1] |= lsb
                changed = True
            else:
                # Domination: N[v] subset of N[u] for a neighbour u
                # means some minimum cover contains u. Only worth
                # testing for low-degree v: a high-degree vertex is
                # dominated only in contrived cases, and the check
                # costs a pass over its whole neighbourhood.
                if d <= 6:
                    nv = nb | lsb
                    q = nb
                    while q:
                        ub = q & -q
                        q ^= ub
                        u = ub.bit_length() - 1
                        if nv & ~(adj[u] | ub) == 0:
                            cover += 1
                            alive = _drop(alive, adj, ub)
                            changed = True
                            break
        if not changed:
            return cover, alive


# ------------------------------------------------- max independent set (MCQ)


def _max_independent_set(comp, adj):
    """Alpha(comp) via Tomita-style max-clique search on the complement.

    Colouring returns one bitmask per colour class (a class is a clique in
    G), which keeps the hot loop free of per-vertex list appends.
    """
    n = len(adj)
    G = [0] * n
    C = [0] * n
    m = comp
    while m:
        lsb = m & -m
        m ^= lsb
        v = lsb.bit_length() - 1
        g = adj[v] & comp
        G[v] = g
        C[v] = comp & ~g & ~lsb

    # Greedy clique in the complement seeds the lower bound.
    best = 0
    P = comp
    while P:
        bv = -1
        bd = -1
        q = P
        while q:
            lsb = q & -q
            q ^= lsb
            v = lsb.bit_length() - 1
            d = (P & C[v]).bit_count()
            if d > bd:
                bd = d
                bv = v
        best += 1
        P &= C[bv]

    def color_sort(P):
        """Greedy colouring of the complement: one mask per colour class."""
        classes = []
        rem = P
        while rem:
            cls = 0
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                cls |= lsb
                rem ^= lsb
                q &= G[v]
            classes.append(cls)
        return classes

    def expand(P, depth):
        nonlocal best
        if not P:
            if depth > best:
                best = depth
            return
        classes = color_sort(P)
        if len(classes) == 1:
            # P is an independent set in the complement, so the largest
            # clique in it has size 1; no branching needed here.
            if depth + 1 > best:
                best = depth + 1
            return
        for ci in range(len(classes) - 1, -1, -1):
            if depth + ci + 1 <= best:
                return
            q = classes[ci]
            while q:
                lsb = q & -q
                q ^= lsb
                v = lsb.bit_length() - 1
                newP = P & C[v]
                if newP:
                    expand(newP, depth + 1)
                elif depth + 1 > best:
                    best = depth + 1
                P &= ~lsb

    expand(comp, 0)
    return best


# --------------------------------------------------------------------- main


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_file = None
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            in_file = name
            break
    if in_file is None:
        in_file = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, in_file), "rb") as f:
        data = f.read()
    out_text = _solve_all(data)
    base = in_file[:-3] if in_file.endswith(".in") else in_file
    out_path = os.path.join(out_dir, base + ".out")
    os.makedirs(out_dir, exist_ok=True)
    with open(out_path, "w") as f:
        f.write(out_text)
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
