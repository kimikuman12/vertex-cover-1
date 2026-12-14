import os
from os import listdir, environ

BITS = tuple(1 << i for i in range(64))


def greedy_alpha(adj, cand, order):
    # Greedy independent set in degree order, then (1,2)-swap local search:
    # replace one chosen vertex by two unchosen non-adjacent vertices whose
    # only chosen neighbour it is. A strong lower bound prunes the exact
    # search far more than it costs on n <= 40.
    chosen = 0
    rest = cand
    for v in order:
        if rest >> v & 1:
            chosen |= 1 << v
            rest &= ~adj[v]
            rest &= ~(1 << v)
            if not rest:
                break
    while True:
        groups = {}
        m = cand & ~chosen
        grew = False
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb = adj[v] & chosen
            if not nb:
                chosen |= lsb
                grew = True
                break
            if nb & (nb - 1) == 0:
                if nb in groups:
                    groups[nb].append(v)
                else:
                    groups[nb] = [v]
        if grew:
            continue
        swapped = False
        for nb, vs in groups.items():
            for i in range(len(vs)):
                ai = adj[vs[i]]
                for j in range(i + 1, len(vs)):
                    if not ai >> vs[j] & 1:
                        chosen = (chosen & ~nb) | (1 << vs[i]) | (1 << vs[j])
                        swapped = True
                        break
                if swapped:
                    break
            if swapped:
                break
        if not swapped:
            return chosen.bit_count()


def alpha_branch(adj, cand, order, reductions):
    """Exact maximum independent set by include/exclude branch and bound
    on bitmask candidate sets. With reductions, degree-0/1 vertices are
    taken greedily (always safe for MIS) and a greedy clique-cover bound
    prunes; without, plain max-degree branching suits dense graphs."""
    best = [greedy_alpha(adj, cand, order)]

    def rec(cand, cur):
        while True:
            if not cand:
                if cur > best[0]:
                    best[0] = cur
                return
            if cur + cand.bit_count() <= best[0]:
                return
            # One scan: find max-degree vertex, spot a reducible vertex.
            m = cand
            bv = -1
            bd = -1
            reduced = False
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & cand
                d = nb.bit_count()
                if reductions and d <= 1:
                    # Leaf/isolated: some maximum independent set takes v.
                    cur += 1
                    cand &= ~lsb
                    cand &= ~nb
                    reduced = True
                    break
                if d > bd:
                    bd = d
                    bv = v
            if not reduced:
                break
        if reductions:
            # Bound: alpha <= size of any clique cover of cand.
            rest = cand
            cliques = 0
            limit = best[0] - cur
            while rest:
                cliques += 1
                if cliques > limit:
                    break
                avail = rest
                while avail:
                    lsb = avail & -avail
                    v = lsb.bit_length() - 1
                    rest &= ~lsb
                    avail &= ~lsb
                    avail &= adj[v]
            if cliques <= limit:
                return
        bit = BITS[bv]
        rec(cand & ~adj[bv] & ~bit, cur + 1)  # include bv
        rec(cand & ~bit, cur)  # exclude bv

    rec(cand, 0)
    return best[0]


def alpha_bbmc(adj, verts, degrees):
    """Maximum independent set = maximum clique in the complement.
    Bitset branch and bound (Tomita/BBMC) with greedy colouring bound,
    vertices relabelled by ascending original degree."""
    k = len(verts)
    perm = sorted(verts, key=degrees.__getitem__)
    pos = [0] * 64
    for i, v in enumerate(perm):
        pos[v] = i
    full = (1 << k) - 1
    cadj = [0] * k
    for i, v in enumerate(perm):
        mask = 0
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            mask |= BITS[pos[w]]
        cadj[i] = full ^ mask ^ BITS[i]
    # Lower bound: greedy independent set + (1,2)-swap local search,
    # computed in original labels in ascending-degree order.
    comp = 0
    for v in verts:
        comp |= 1 << v
    best = [greedy_alpha(adj, comp, perm)]
    vs = [0] * (k * (k + 1))
    cs = [0] * (k * (k + 1))

    def expand(size, cand, depth):
        base = depth * k
        cnt = 0
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                vs[base + cnt] = v
                cs[base + cnt] = color
                cnt += 1
                uncolored ^= lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        for i in range(cnt - 1, -1, -1):
            if size + cs[base + i] <= best[0]:
                return
            v = vs[base + i]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(size + 1, new_cand, depth + 1)
            elif size + 1 > best[0]:
                best[0] = size + 1
            cand &= ~BITS[v]

    expand(0, full, 0)
    return best[0]


def bipartite_cover(adj, left, n):
    # Konig's theorem: min vertex cover = max matching (Kuhn's algorithm).
    match_r = [-1] * n

    def try_k(u, seen):
        nb = adj[u]
        while nb:
            lsb = nb & -nb
            v = lsb.bit_length() - 1
            nb ^= lsb
            if seen[v]:
                continue
            seen[v] = True
            if match_r[v] < 0 or try_k(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    matching = 0
    m = left
    while m:
        lsb = m & -m
        u = lsb.bit_length() - 1
        m ^= lsb
        if try_k(u, [False] * n):
            matching += 1
    return matching


def cover_size(n, adj, forced):
    total = forced.bit_count()
    if forced:
        for v in range(n):
            adj[v] &= ~forced
        m = forced
        while m:
            lsb = m & -m
            adj[lsb.bit_length() - 1] = 0
            m ^= lsb
    degrees = [a.bit_count() for a in adj]
    remaining = 0
    for v in range(n):
        if adj[v]:
            remaining |= BITS[v]
    while remaining:
        # Bitset BFS: component, bipartition layers, bipartiteness.
        layer = remaining & -remaining
        comp = 0
        left = 0
        bipartite = True
        parity = 0
        while layer:
            if bipartite:
                if parity == 0:
                    left |= layer
                m = layer
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    m ^= lsb
                    if adj[v] & layer:
                        bipartite = False
                        break
            nxt = 0
            m = layer
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nxt |= adj[v]
            comp |= layer
            layer = nxt & ~comp
            parity ^= 1
        remaining &= ~comp
        if bipartite:
            total += bipartite_cover(adj, left, n)
            continue
        verts = []
        m = comp
        deg_sum = 0
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            verts.append(v)
            deg_sum += degrees[v]
        avg_deg = deg_sum / len(verts)
        if avg_deg <= 3.2:
            order = sorted(verts, key=degrees.__getitem__)
            total += len(verts) - alpha_branch(adj, comp, order, True)
        elif avg_deg >= 26.0:
            order = sorted(verts, key=degrees.__getitem__)
            total += len(verts) - alpha_branch(adj, comp, order, False)
        else:
            total += len(verts) - alpha_bbmc(adj, verts, degrees)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    idx = 1
    out = []
    bits = BITS
    for _ in range(nums[0]):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        forced = 0
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if u == v:
                forced |= bits[u]
            else:
                adj[u] |= bits[v]
                adj[v] |= bits[u]
        out.append(str(cover_size(n, adj, forced)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    for name in listdir(in_dir):
        if name.endswith(".in"):
            with open(os.path.join(in_dir, name), "rb") as f:
                data = f.read()
            result = solve(data)
            with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
                f.write(result)


if __name__ == "__main__":
    main()
