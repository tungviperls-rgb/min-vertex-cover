import os
import sys

sys.setrecursionlimit(10000)

BIT = [1 << i for i in range(64)]


def bipartite_cover(a, n, degs):
    """Exact minimum vertex cover if the graph is bipartite (Koenig's
    theorem: size of a maximum matching), else a negative code
    -(seen + 1) where `seen` is how many vertices had been coloured
    before the odd cycle was found.  A late conflict means the graph is
    nearly bipartite, which the caller uses to pick its next strategy.

    Colouring is a bitmask BFS: each layer's neighbour set is one OR of
    adjacency masks per frontier vertex, instead of walking every edge.
    Matching starts from a greedy pass over the smaller colour class
    (lowest degree first, one AND against the still-free mask per
    vertex) and only the vertices greedy left unmatched run Kuhn
    augmenting-path searches, so structured bipartite graphs (grids,
    circulants, complete bipartite) usually finish in the greedy pass.
    """
    black = 0
    white = 0
    rest = (1 << n) - 1
    seen_total = 0
    while rest:
        b = rest & -rest
        if not a[b.bit_length() - 1]:
            rest ^= b
            seen_total += 1
            continue
        frontier = b
        layer = b
        comp_seen = b
        is_black = True
        while frontier:
            union = 0
            f = frontier
            while f:
                bb = f & -f
                union |= a[bb.bit_length() - 1]
                f ^= bb
            if union & layer:
                return -(seen_total + comp_seen.bit_count() + 1)
            if is_black:
                black |= layer
            else:
                white |= layer
            nxt = union & ~comp_seen
            comp_seen |= nxt
            frontier = nxt
            layer = nxt
            is_black = not is_black
        seen_total += comp_seen.bit_count()
        rest &= ~comp_seen

    if black.bit_count() <= white.bit_count():
        left_mask, free = black, white
    else:
        left_mask, free = white, black
    left = []
    q = left_mask
    while q:
        b = q & -q
        left.append(b.bit_length() - 1)
        q ^= b
    left.sort(key=degs.__getitem__)

    match_r = [-1] * n
    match_l = [-1] * n
    total = 0
    for u in left:
        cand = a[u] & free
        if cand:
            b = cand & -cand
            v = b.bit_length() - 1
            match_r[v] = u
            match_l[u] = v
            total += 1
            free ^= b
    if total == len(left) or not free:
        return total

    seen = [0] * n
    stamp = 0

    def try_k(u):
        nb = a[u]
        while nb:
            b = nb & -nb
            v = b.bit_length() - 1
            nb ^= b
            if seen[v] == stamp:
                continue
            seen[v] = stamp
            w = match_r[v]
            if w < 0 or try_k(w):
                match_r[v] = u
                match_l[u] = v
                return 1
        return 0

    for u in left:
        if match_l[u] < 0:
            stamp += 1
            total += try_k(u)
    return total


def max_clique_size(a, n):
    """Tomita-style branch and bound on bitmask candidate sets.

    Greedy colouring of the candidate set is inlined and packs each
    (colour, vertex) pair into one small int, so a node allocates a
    single list.  `best` is a plain local read/written via nonlocal.
    """
    full = (1 << n) - 1
    # First-fit greedy clique seed for an initial lower bound.  On
    # regular/circulant complements this already meets the colouring
    # bound, and the search below returns after one root colouring.
    p = full
    best = 0
    while p:
        b = p & -p
        best += 1
        p &= a[b.bit_length() - 1]

    def expand(size, p):
        nonlocal best
        packed = []
        append = packed.append
        uncolored = p
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            c6 = color << 6
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                append(c6 | v)
                uncolored ^= b
                avail &= ~(b | a[v])
        for i in range(len(packed) - 1, -1, -1):
            pk = packed[i]
            if size + (pk >> 6) <= best:
                return
            v = pk & 63
            new_p = p & a[v]
            if new_p:
                expand(size + 1, new_p)
            elif size + 1 > best:
                best = size + 1
            p ^= BIT[v]

    expand(0, full)
    return best


def mvc_branch(a, n, degs):
    """Branch and bound directly on the cover, for very sparse graphs.

    Reductions: isolated vertices drop out, a leaf forces its neighbour
    in.  Lower bound: greedy maximal matching.  Branch on a max-degree
    vertex: take it, or take all its neighbours.  The initial upper
    bound is a greedy cover in static degree order -- recomputing a
    dynamic max-degree greedy costs O(n^2) popcounts and bought no
    better bound in measurements, it only dominated the runtime.
    """
    full = (1 << n) - 1
    rem = full
    best = 0
    for v in sorted(range(n), key=degs.__getitem__, reverse=True):
        if a[v] & rem:
            best += 1
            rem &= ~BIT[v]
    memo = {}

    def rec(mask, chosen):
        nonlocal best
        while True:
            if not mask:
                if chosen < best:
                    best = chosen
                return
            if chosen >= best:
                return
            forced = 0
            q = mask
            changed = False
            while q:
                b = q & -q
                v = b.bit_length() - 1
                q ^= b
                nb = a[v] & mask
                if not nb:
                    mask ^= b
                    changed = True
                elif nb & (nb - 1) == 0:
                    # Force one leaf's neighbour at a time: forcing every
                    # leaf at once would take both ends of a lone edge.
                    forced = nb
                    break
            if forced:
                chosen += 1
                if chosen >= best:
                    return
                mask &= ~forced
                continue
            if not changed:
                break
        prev = memo.get(mask)
        if prev is not None and prev <= chosen:
            return
        memo[mask] = chosen
        lb = 0
        q = mask
        while q:
            b = q & -q
            v = b.bit_length() - 1
            nb = a[v] & q
            if nb:
                lb += 1
                q &= ~b
                q &= ~(nb & -nb)
            else:
                q ^= b
        if chosen + lb >= best:
            return
        bv = -1
        bd = -1
        q = mask
        while q:
            b = q & -q
            v = b.bit_length() - 1
            q ^= b
            d = (a[v] & mask).bit_count()
            if d > bd:
                bd = d
                bv = v
        rec(mask & ~BIT[bv], chosen + 1)
        nb = a[bv] & mask
        rec(mask & ~nb, chosen + nb.bit_count())

    rec(full, 0)
    return best


def solve_component(a, n):
    if n == 1:
        return 0
    degs = [x.bit_count() for x in a]
    edges = sum(degs) // 2
    if edges == 0:
        return 0

    # Bipartite attempt: with bitmask colouring + greedy matching it is
    # cheaper than the clique search on every bipartite family we
    # measured up to average degree 12, and it fails within a few BFS
    # layers on random non-bipartite graphs, so the attempt is nearly
    # free there.  Denser graphs go straight to the clique search,
    # whose complement is then sparse.
    conflict_seen = 0
    if edges <= 6 * n:
        bc = bipartite_cover(a, n, degs)
        if bc >= 0:
            return bc
        conflict_seen = -bc - 1

    spread = max(degs) - min(degs)
    early_conflict = conflict_seen * 5 <= 3 * n

    # Very sparse, uneven-degree graphs: cover branching with leaf
    # reductions beats both clique variants measured.  Regular sparse
    # graphs (small spread) and nearly-bipartite ones (late conflict)
    # are exceptions and fall through to the clique search.
    if edges * 10 <= 21 * n and spread >= 4 and early_conflict:
        return mvc_branch(a, n, degs)

    # Minimum cover = n - maximum independent set = n - maximum clique
    # of the complement.  For sparse-to-medium graphs whose degrees are
    # uneven (random graphs), relabelling vertices by ascending degree
    # makes the colouring inside the clique search pick high-degree
    # complement vertices first, which tightens the bound a lot; the
    # relabel only walks the original (sparse) adjacency.  Regular
    # graphs gain nothing from relabelling, nearly-bipartite graphs
    # (late colouring conflict) are hurt by it, and dense graphs would
    # pay more to relabel than the search saves, so those keep the
    # original labelling.
    full = (1 << n) - 1
    if (
        n >= 12
        and edges * 4 <= 21 * n
        and spread >= 5
        and early_conflict
    ):
        order = sorted(range(n), key=degs.__getitem__)
        pos = [0] * n
        for i, v in enumerate(order):
            pos[v] = i
        comp = [0] * n
        for i, v in enumerate(order):
            m = 0
            nb = a[v]
            while nb:
                b = nb & -nb
                m |= BIT[pos[b.bit_length() - 1]]
                nb ^= b
            comp[i] = full & ~m & ~BIT[i]
        return n - max_clique_size(comp, n)

    comp = [full & ~a[v] & ~BIT[v] for v in range(n)]
    return n - max_clique_size(comp, n)


def solve_graph(adj, n):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BIT[v]
    total = 0
    while active:
        # Extract one connected component by bitmask frontier expansion.
        seed = active & -active
        comp = seed
        frontier = seed
        while frontier:
            union = 0
            f = frontier
            while f:
                b = f & -f
                union |= adj[b.bit_length() - 1]
                f ^= b
            frontier = union & active & ~comp
            comp |= frontier
        active &= ~comp
        if comp == (1 << n) - 1:
            total += solve_component(adj, n)
            break
        verts = []
        q = comp
        while q:
            b = q & -q
            verts.append(b.bit_length() - 1)
            q ^= b
        pos = [-1] * n
        for i, v in enumerate(verts):
            pos[v] = i
        a = []
        for v in verts:
            m = 0
            nb = adj[v] & comp
            while nb:
                b = nb & -nb
                m |= BIT[pos[b.bit_length() - 1]]
                nb ^= b
            a.append(m)
        total += solve_component(a, len(verts))
    return total


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        loops = 0
        seg = nums[pos:pos + 2 * m]
        pos += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            if u != v:
                adj[u] |= BIT[v]
                adj[v] |= BIT[u]
            else:
                loops |= BIT[u]
        ans = 0
        if loops:
            # A self-loop forces its vertex into every cover.
            ans = loops.bit_count()
            for v in range(n):
                adj[v] &= ~loops
        out.append(str(ans + solve_graph(adj, n)))
    return "\n".join(out) + "\n"


def main():
    in_dir = "/input"
    name = None
    if os.path.isdir(in_dir):
        for f in os.listdir(in_dir):
            if f.endswith(".in"):
                name = f
                break
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = run(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
