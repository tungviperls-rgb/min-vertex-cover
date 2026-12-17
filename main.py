import os
import sys
sys.setrecursionlimit(10000)


def bipartite_cover(a, n):
    color = [-1] * n
    for s in range(n):
        if color[s] >= 0:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            nb = a[v]
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                if color[u] < 0:
                    color[u] = color[v] ^ 1
                    stack.append(u)
                elif color[u] == color[v]:
                    return -1
    match_r = [-1] * n

    def try_k(u, seen):
        nb = a[u]
        while nb:
            b = nb & -nb
            v = b.bit_length() - 1
            nb ^= b
            if seen[v]:
                continue
            seen[v] = 1
            if match_r[v] < 0 or try_k(match_r[v], seen):
                match_r[v] = u
                return 1
        return 0

    total = 0
    for u in range(n):
        if color[u] == 0:
            total += try_k(u, bytearray(n))
    return total


def max_clique_size(a, n):
    # Tomita MCQ branch and bound with greedy coloring, bitmask candidate set.
    best = [0]

    def expand(size, p):
        # Greedy colouring of the candidate set, inlined: vertices sharing
        # a colour form an independent set, so the colour number bounds
        # how much any clique below this node can still grow.
        order = []
        colors = []
        uncolored = p
        color = 0
        append_o = order.append
        append_c = colors.append
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                append_o(v)
                append_c(color)
                uncolored ^= b
                avail &= ~b & ~a[v]
        for i in range(len(order) - 1, -1, -1):
            if size + colors[i] <= best[0]:
                return
            v = order[i]
            new_p = p & a[v]
            if new_p:
                expand(size + 1, new_p)
            elif size + 1 > best[0]:
                best[0] = size + 1
            p &= ~(1 << v)

    # First-fit greedy clique seed for an initial lower bound.
    p = (1 << n) - 1
    seed = 0
    while p:
        b = p & -p
        seed += 1
        p &= a[b.bit_length() - 1]
    best[0] = seed
    expand(0, (1 << n) - 1)
    return best[0]


def mvc_branch(a, n):
    full = (1 << n) - 1
    # Greedy upper bound: repeatedly take a max-degree vertex.
    mask = full
    ub = 0
    while True:
        bv, bd = -1, 0
        q = mask
        while q:
            b = q & -q
            v = b.bit_length() - 1
            q ^= b
            d = (a[v] & mask).bit_count()
            if d > bd:
                bd, bv = d, v
        if bd == 0:
            break
        ub += 1
        mask &= ~(1 << bv)
    best = [ub]
    memo = {}

    def rec(mask, chosen):
        # Reductions: isolated vertices drop out; a leaf forces its neighbour in.
        while True:
            if not mask:
                if chosen < best[0]:
                    best[0] = chosen
                return
            if chosen >= best[0]:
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
                if chosen >= best[0]:
                    return
                mask &= ~forced
                continue
            if not changed:
                break
        prev = memo.get(mask)
        if prev is not None and prev <= chosen:
            return
        memo[mask] = chosen
        # Lower bound: greedy maximal matching.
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
        if chosen + lb >= best[0]:
            return
        # Branch on a max-degree vertex: take it, or take all its neighbours.
        bv, bd = -1, -1
        q = mask
        while q:
            b = q & -q
            v = b.bit_length() - 1
            q ^= b
            d = (a[v] & mask).bit_count()
            if d > bd:
                bd, bv = d, v
        rec(mask & ~(1 << bv), chosen + 1)
        nb = a[bv] & mask
        rec(mask & ~nb, chosen + nb.bit_count())

    rec(full, 0)
    return best[0]


def solve_component(a, n):
    if n == 1:
        return 0
    edges = 0
    for v in range(n):
        edges += a[v].bit_count()
    edges //= 2
    if edges == 0:
        return 0
    if edges <= 3 * n:
        bc = bipartite_cover(a, n)
        if bc >= 0:
            return bc
    # Minimum cover = n - maximum independent set, and an independent set
    # in G is a clique in the complement. The colouring bound of the clique
    # search stays strong well into sparse territory (regular and circulant
    # graphs included), so only very sparse components use cover branching.
    if edges * 2 >= 3 * n:
        full = (1 << n) - 1
        comp = [full & ~a[v] & ~(1 << v) for v in range(n)]
        return n - max_clique_size(comp, n)
    return mvc_branch(a, n)


def solve_graph(adj, n):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    total = 0
    while active:
        # Extract one connected component.
        seed = active & -active
        comp = seed
        frontier = seed
        while frontier:
            b = frontier & -frontier
            v = b.bit_length() - 1
            frontier ^= b
            new = adj[v] & active & ~comp
            comp |= new
            frontier |= new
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
        idx = {v: i for i, v in enumerate(verts)}
        a = []
        for v in verts:
            m = 0
            nb = adj[v] & comp
            while nb:
                b = nb & -nb
                m |= 1 << idx[b.bit_length() - 1]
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
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(adj, n)))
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
