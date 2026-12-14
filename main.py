"""Exact minimum vertex cover sizes for batches of small undirected graphs.

Strategy, per graph (at most 40 vertices, adjacency as Python int bitmasks):
  * Bipartite graphs are solved exactly by Koenig's theorem: a maximum
    matching (greedy bitmask matching first, Kuhn augmentation for the
    rest) has the same size as a minimum vertex cover.  A triangle at the
    highest-degree vertex short-circuits the bipartite test, and the
    two-colouring itself is done with bitmask frontier expansion.
  * Otherwise the answer is n - alpha, where alpha is the size of a
    maximum independent set.  Alpha is found by a Tomita-style branch and
    bound (maximum clique on the complement graph): a greedy clique cover
    of the remaining graph colours the complement, so the colour number of
    a vertex bounds any independent set drawn from the vertices up to it,
    and branching includes a vertex (removing it and its neighbours) in
    decreasing colour order.  Connected components are solved apart,
    degree-at-most-one vertices are taken into the independent set at
    once (always safe), and sparse graphs are relabelled by increasing
    degree so the colouring meets low-degree vertices first.

Input is the single file in MAKEFUN_INPUT_DIR (default /input); answers go
to the same stem with a .out suffix in MAKEFUN_OUTPUT_DIR (default
/output), one integer per line.  Standard library only.
"""

import os

BIT = [1 << i for i in range(40)]


def parse_ints(data):
    """All integers in the input, as a list.

    The input is plain decimal integers separated by single spaces and
    newlines, which is one translate away from a JSON array; the C JSON
    scanner then converts them far faster than int() per token.  Only the
    private _json scanner is imported (importing the json package costs
    more than it saves at this size), with a plain fallback.
    """
    try:
        import _json

        class _Ctx:
            pass

        ctx = _Ctx()
        ctx.object_hook = None
        ctx.object_pairs_hook = None
        ctx.parse_int = int
        ctx.parse_float = float
        ctx.parse_constant = lambda _x: None
        ctx.memo = {}
        ctx.strict = True
        scan = _json.make_scanner(ctx)
        text = data.translate(_SEPARATORS).decode()
        if text.endswith(","):
            text = text[:-1]
        return scan("[" + text + "]", 0)[0]
    except Exception:
        return list(map(int, data.split()))


_SEPARATORS = bytes.maketrans(b" \n", b",,")


def bipartite_cover(n, adj, degs):
    """Minimum vertex cover size if the graph is bipartite, else None."""
    # A triangle at the busiest vertex settles non-bipartiteness at once.
    v = degs.index(max(degs))
    av = adj[v]
    q = av
    while q:
        b = q & -q
        if adj[b.bit_length() - 1] & av:
            return None
        q ^= b
    active = 0
    for i in range(n):
        if adj[i]:
            active |= BIT[i]
    # Two-colour by bitmask frontier expansion, component by component.
    c0 = 0
    c1 = 0
    colored = 0
    rem = active
    while rem:
        frontier = rem & -rem
        c0 |= frontier
        colored |= frontier
        cur_is0 = True
        while frontier:
            neigh = 0
            q = frontier
            while q:
                b = q & -q
                neigh |= adj[b.bit_length() - 1]
                q ^= b
            if neigh & (c0 if cur_is0 else c1):
                return None
            nxt = neigh & ~colored
            if cur_is0:
                c1 |= nxt
            else:
                c0 |= nxt
            colored |= nxt
            frontier = nxt
            cur_is0 = not cur_is0
        rem = active & ~colored
    # Maximum matching from the smaller colour class (Koenig's theorem).
    if c0.bit_count() <= c1.bit_count():
        left_mask, right_mask = c0, c1
    else:
        left_mask, right_mask = c1, c0
    left = []
    q = left_mask
    while q:
        b = q & -q
        left.append(b.bit_length() - 1)
        q ^= b
    left.sort(key=lambda x: degs[x])
    match_r = [-1] * n
    free = right_mask
    unmatched = []
    matching = 0
    for u in left:
        cand = adj[u] & free
        if cand:
            b = cand & -cand
            match_r[b.bit_length() - 1] = u
            free ^= b
            matching += 1
        else:
            unmatched.append(u)
    if not unmatched:
        return matching
    neigh = {}
    for u in left:
        lst = []
        q = adj[u]
        while q:
            b = q & -q
            lst.append(b.bit_length() - 1)
            q ^= b
        neigh[u] = lst
    seen = [0] * n
    stamp = 0

    def augment(u, stamp):
        for v in neigh[u]:
            if seen[v] == stamp:
                continue
            seen[v] = stamp
            if match_r[v] < 0 or augment(match_r[v], stamp):
                match_r[v] = u
                return True
        return False

    for u in unmatched:
        stamp += 1
        if augment(u, stamp):
            matching += 1
    return matching


def alpha_branch(adj, cand_mask, best):
    """Maximum independent set size within cand_mask, improving best[0].

    Tomita branch and bound on the complement graph: each round greedily
    covers the candidates with cliques (colouring the complement), then
    branches on vertices in decreasing colour order; a vertex whose
    colour cannot beat the incumbent prunes the whole remaining tail.
    """

    adj_local = adj
    bit_local = BIT

    def expand(cand, cur):
        order = []
        colors = []
        rem = cand
        color = 0
        while rem:
            color += 1
            avail = rem
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                colors.append(color)
                rem ^= b
                avail &= adj_local[v]
        pool = cand
        for i in range(len(order) - 1, -1, -1):
            if cur + colors[i] <= best[0]:
                return
            v = order[i]
            bit = bit_local[v]
            new_cand = pool & ~adj_local[v] ^ bit
            if new_cand:
                expand(new_cand, cur + 1)
            elif cur + 1 > best[0]:
                best[0] = cur + 1
            pool ^= bit

    expand(cand_mask, 0)
    return best[0]


def components(adj, mask):
    comps = []
    rem = mask
    while rem:
        seed = rem & -rem
        comp = seed
        frontier = seed
        while frontier:
            neigh = 0
            q = frontier
            while q:
                b = q & -q
                neigh |= adj[b.bit_length() - 1]
                q ^= b
            frontier = neigh & rem & ~comp
            comp |= frontier
        comps.append(comp)
        rem &= ~comp
    return comps


def relabel_by_degree(adj, degs):
    order = sorted(range(len(adj)), key=lambda v: degs[v])
    pos = [0] * len(adj)
    for i, v in enumerate(order):
        pos[v] = i
    new_adj = [0] * len(adj)
    for i, v in enumerate(order):
        m = 0
        q = adj[v]
        while q:
            b = q & -q
            m |= BIT[pos[b.bit_length() - 1]]
            q ^= b
        new_adj[i] = m
    return new_adj, [degs[v] for v in order]


def solve_one(n, adj):
    degs = [a.bit_count() for a in adj]
    if not any(degs):
        return 0
    cover = bipartite_cover(n, adj, degs)
    if cover is not None:
        return cover
    # Sparse graphs colour better when low-degree vertices come first;
    # dense or regular graphs gain nothing and skip the relabelling cost.
    if sum(degs) < 8 * n and max(degs) - min(degs) > 3:
        adj, degs = relabel_by_degree(adj, degs)
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BIT[v]
    alpha = n - active.bit_count()  # isolated vertices are always taken
    min_deg = min(degs[v] for v in range(n) if adj[v])
    for comp in components(adj, active):
        cand = comp
        if min_deg <= 1:
            # A vertex of degree at most one can always join some maximum
            # independent set; taking it (and dropping its neighbour, if
            # any) is safe and shrinks the core before branching.
            while cand:
                q = cand
                leaf = -1
                while q:
                    b = q & -q
                    v = b.bit_length() - 1
                    q ^= b
                    if (adj[v] & cand).bit_count() <= 1:
                        leaf = v
                        break
                if leaf < 0:
                    break
                alpha += 1
                cand &= ~(adj[leaf] | BIT[leaf])
        if cand:
            alpha += alpha_branch(adj, cand, [0])
    return n - alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        ints = parse_ints(fh.read())
    answers = []
    i = 1
    for _ in range(ints[0]):
        n = ints[i]
        m = ints[i + 1]
        i += 2
        adj = [0] * n
        seg = ints[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(solve_one(n, adj)))
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    try:
        with open(out_path, "w") as fh:
            fh.write("\n".join(answers) + "\n")
    except FileNotFoundError:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "w") as fh:
            fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
