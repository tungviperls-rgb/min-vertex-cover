import os
import sys

BIT = [1 << i for i in range(64)]


def matching_size(left_mask, adj):
    """Maximum bipartite matching size; left_mask is one colour class."""
    left = []
    m = left_mask
    while m:
        lsb = m & -m
        left.append(lsb.bit_length() - 1)
        m ^= lsb
    # Fewest options first makes Kuhn's algorithm nearly backtrack-free here.
    left.sort(key=lambda v: adj[v].bit_count())
    match_r = {}  # right vertex -> left vertex
    seen = [0] * 64
    stamp = [0]

    def augment(v):
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            if seen[u] == stamp[0]:
                continue
            seen[u] = stamp[0]
            w = match_r.get(u)
            if w is None or augment(w):
                match_r[u] = v
                return True
        return False

    size = 0
    for v in left:
        stamp[0] += 1
        if augment(v):
            size += 1
    return size


def bbmc_cover(mask, adj):
    """Exact minimum vertex cover of one non-bipartite component.

    Minimum vertex cover = n - maximum independent set, and a maximum
    independent set is a maximum clique in the complement graph.  This is
    a bit-parallel branch-and-bound maximum-clique search (Tomita-style
    greedy-colouring bound) on the complement, with Python ints as bitsets.
    """
    verts = []
    m = mask
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    degs = [(adj[v] & mask).bit_count() for v in verts]
    # Lowest original degree first = highest complement degree first,
    # which makes the greedy colouring of the complement tighter.
    order = sorted(range(len(verts)), key=degs.__getitem__)
    verts = [verts[i] for i in order]
    degs = [degs[i] for i in order]
    n = len(verts)
    pos = [0] * 64
    for i, v in enumerate(verts):
        pos[v] = i
    full = (1 << n) - 1
    cadj = [0] * n
    ladj = [0] * n
    # Build each adjacency row by iterating the smaller side (neighbours
    # or non-neighbours); for dense graphs iterating all neighbours to
    # relabel costs more than the search itself.
    for i, v in enumerate(verts):
        nb = adj[v] & mask
        if degs[i] * 2 <= n:
            lm = 0
            while nb:
                lsb = nb & -nb
                lm |= BIT[pos[lsb.bit_length() - 1]]
                nb ^= lsb
            ladj[i] = lm
            cadj[i] = full ^ lm ^ BIT[i]
        else:
            comp = mask ^ nb ^ BIT[v]
            cm = 0
            while comp:
                lsb = comp & -comp
                cm |= BIT[pos[lsb.bit_length() - 1]]
                comp ^= lsb
            cadj[i] = cm
            ladj[i] = full ^ cm ^ BIT[i]

    # Lower bound on the independence number: greedy independent sets
    # scanned in degree order and in reverse degree order.  (A dynamic
    # minimum-degree greedy was measured slower overall: its O(n^2)
    # degree scans cost more than the extra pruning saved.)
    best = 0
    for seq in (range(n), range(n - 1, -1, -1)):
        blocked = 0
        cnt = 0
        for v in seq:
            if not (blocked >> v) & 1:
                cnt += 1
                blocked |= ladj[v] | BIT[v]
        if cnt > best:
            best = cnt

    bit = BIT

    def expand(depth, cand):
        nonlocal best
        # Greedy colouring of the complement graph restricted to cand.
        # Same colour = independent in complement = clique in original,
        # so colours[i] bounds how much the clique can still grow.
        order_v = []
        order_c = []
        uncoloured = cand
        colour = 0
        while uncoloured:
            colour += 1
            avail = uncoloured
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order_v.append(v)
                order_c.append(colour)
                uncoloured ^= lsb
                avail &= ~cadj[v]
                avail &= uncoloured
        for i in range(len(order_v) - 1, -1, -1):
            if depth + order_c[i] <= best:
                return
            v = order_v[i]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(depth + 1, new_cand)
            elif depth + 1 > best:
                best = depth + 1
            cand ^= bit[v]

    expand(0, full)
    return n - best


def solve_mask(mask, adj):
    """Exact minimum vertex cover size of the subgraph induced by mask."""
    total = 0
    while mask:
        # Extract one connected component, 2-colouring it on the way.
        seed = mask & -mask
        black = seed
        white = 0
        visited = seed
        frontier = seed
        frontier_black = True
        bipartite = True
        while frontier:
            neigh = 0
            f = frontier
            while f:
                lsb = f & -f
                neigh |= adj[lsb.bit_length() - 1]
                f ^= lsb
            if neigh & (black if frontier_black else white):
                bipartite = False
            new = neigh & mask & ~visited
            if frontier_black:
                white |= new
            else:
                black |= new
            visited |= new
            if visited == mask and not bipartite:
                # Component is everything left and colour classes are no
                # longer needed; if still possibly bipartite we must keep
                # scanning to check edges inside the last layer.
                break
            frontier = new
            frontier_black = not frontier_black
        mask &= ~visited
        if bipartite:
            # Koenig's theorem: min vertex cover = max matching.
            left = black if black.bit_count() <= white.bit_count() else white
            total += matching_size(left, adj)
            continue
        # Leaf reduction: some minimum cover contains every neighbour of
        # a degree-1 vertex (swap each leaf in the cover for its
        # neighbour), so take them all at once and recurse on the rest,
        # which may have split or become bipartite.
        comp = visited
        reduced = comp
        taken = 0
        max_deg = 0
        while True:
            iso = 0
            leaf_neigh = 0
            max_deg = 0
            mm = reduced
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm ^= lsb
                nb = adj[v] & reduced
                d = nb.bit_count()
                if d > max_deg:
                    max_deg = d
                if d == 0:
                    iso |= lsb
                elif d == 1:
                    # Only take the neighbour if it is not itself a leaf;
                    # for a lone edge both endpoints are leaves and taking
                    # both neighbours would take both endpoints.
                    u = nb.bit_length() - 1
                    if (adj[u] & reduced).bit_count() > 1:
                        leaf_neigh |= nb
            if iso:
                reduced &= ~iso
                continue
            if leaf_neigh:
                taken += leaf_neigh.bit_count()
                reduced &= ~leaf_neigh
                continue
            break
        if reduced == comp and max_deg <= 2:
            # Connected, non-bipartite, max degree 2: an odd cycle.
            total += (comp.bit_count() + 1) // 2
        elif reduced == comp:
            total += bbmc_cover(comp, adj)
        else:
            total += taken
            if reduced:
                total += solve_mask(reduced, adj)
    return total


def solve_text(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        if idx + 1 >= len(nums):
            break
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        seg = nums[idx:idx + 2 * m]
        idx += 2 * m
        adj = [0] * n
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        mask = 0
        for i in range(n):
            adj[i] &= ~BIT[i]  # drop any self-loop
            if adj[i]:
                mask |= BIT[i]
        out.append(str(solve_mask(mask, adj)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    ins = sorted(name for name in names if name.endswith(".in"))
    if ins:
        os.makedirs("/output", exist_ok=True)
        for name in ins:
            with open("/input/" + name, "rb") as fh:
                result = solve_text(fh.read())
            with open("/output/" + name[:-3] + ".out", "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
