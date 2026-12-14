import os
import sys


def greedy_bounds(adj, n, full):
    # Upper bound on vertex cover: greedy max-degree cover, and the
    # complement of a greedy min-degree independent set (two tie orders).
    best = n
    alive = full
    cover = 0
    while alive:
        bv = -1
        bd = 0
        m = alive
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & alive).bit_count()
            if d > bd:
                bd = d
                bv = v
        if bd == 0:
            break
        cover += 1
        alive &= ~(1 << bv)
    if cover < best:
        best = cover
    for rev in (False, True):
        alive = full
        mis = 0
        while alive:
            bv = -1
            bd = n + 1
            m = alive
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & alive).bit_count()
                if d < bd or (rev and d == bd):
                    bd = d
                    bv = v
            mis += 1
            alive &= ~adj[bv]
            alive &= ~(1 << bv)
        c = n - mis
        if c < best:
            best = c
    return best


def matching_lb(adj, alive, order):
    # Size of a greedy maximal matching: a lower bound on vertex cover.
    matched = 0
    cnt = 0
    for v in order:
        bit = 1 << v
        if alive & bit and not matched & bit:
            cand = adj[v] & alive & ~matched & ~bit
            if cand:
                w = (cand & -cand).bit_length() - 1
                matched |= bit | (1 << w)
                cnt += 1
    return cnt


def max_clique(cadj, n, init_best):
    # Tomita-style branch and bound with greedy coloring bound (bitsets).
    best = init_best

    def expand(rsize, P):
        nonlocal best
        order = []
        colors = []
        color = 0
        Q = P
        while Q:
            color += 1
            avail = Q
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                avail ^= lsb
                Q ^= lsb
                order.append(v)
                colors.append(color)
                avail &= ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if rsize + colors[i] <= best:
                return
            v = order[i]
            new_p = P & cadj[v]
            if new_p:
                expand(rsize + 1, new_p)
            elif rsize + 1 > best:
                best = rsize + 1
            P &= ~(1 << v)

    expand(0, (1 << n) - 1)
    return best


def solve_clique_route(adj, n, ub):
    # MVC = n - alpha, alpha = max clique of the complement graph.
    # Order vertices by complement degree descending (= degree ascending)
    # so the coloring pass meets high-degree vertices first.
    degs = [adj[v].bit_count() for v in range(n)]
    perm = sorted(range(n), key=lambda v: degs[v])
    pos = [0] * n
    for i, v in enumerate(perm):
        pos[v] = i
    full = (1 << n) - 1
    cadj = [0] * n
    for i, v in enumerate(perm):
        m = adj[v]
        mapped = 0
        while m:
            lsb = m & -m
            mapped |= 1 << pos[lsb.bit_length() - 1]
            m ^= lsb
        cadj[i] = full & ~mapped & ~(1 << i)
    alpha = max_clique(cadj, n, n - ub)
    return n - alpha


def solve_branch_route(adj, n, ub, order):
    # Branch and bound directly on vertex cover: branch on a max-degree
    # vertex v (take v, or take all of N(v)); leaf reduction (take the
    # parent), isolated removal, maximal-matching lower bound.
    best = ub

    def search(alive, cost):
        nonlocal best
        while True:
            if cost >= best:
                return
            isolated = 0
            leaf_parent = -1
            maxv = -1
            maxd = -1
            m = alive
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nbrs = adj[v] & alive
                d = nbrs.bit_count()
                if d == 0:
                    isolated |= lsb
                elif d == 1:
                    leaf_parent = nbrs.bit_length() - 1
                if d > maxd:
                    maxd = d
                    maxv = v
            if isolated:
                alive &= ~isolated
                continue
            if leaf_parent >= 0:
                alive &= ~(1 << leaf_parent)
                cost += 1
                continue
            break
        if not alive:
            if cost < best:
                best = cost
            return
        if maxd <= 2:
            # Disjoint paths and cycles: exact closed form per component.
            total = cost
            rest = alive
            while rest:
                start = (rest & -rest).bit_length() - 1
                comp = 0
                stack = [start]
                rest &= ~(1 << start)
                size = 0
                deg_sum = 0
                while stack:
                    v = stack.pop()
                    size += 1
                    nbrs = adj[v] & alive
                    deg_sum += nbrs.bit_count()
                    new = nbrs & rest
                    while new:
                        lsb = new & -new
                        stack.append(lsb.bit_length() - 1)
                        rest ^= lsb
                        new ^= lsb
                if deg_sum == 2 * size:  # cycle
                    total += (size + 1) // 2
                else:  # path
                    total += size // 2
            if total < best:
                best = total
            return
        if cost + matching_lb(adj, alive, order) >= best:
            return
        v = maxv
        nbrs = adj[v] & alive
        search(alive & ~(1 << v), cost + 1)
        if cost + maxd < best:
            search(alive & ~nbrs & ~(1 << v), cost + maxd)

    search((1 << n) - 1, 0)
    return best


def bipartite_cover(adj, n, color):
    # Koenig: min vertex cover = max matching in a bipartite graph.
    right_pos = {}
    left = []
    for v in range(n):
        if color[v] == 0:
            left.append(v)
        else:
            right_pos[v] = len(right_pos)
    adj_lr = []
    for v in left:
        lst = []
        m = adj[v]
        while m:
            lsb = m & -m
            w = right_pos.get(lsb.bit_length() - 1)
            if w is not None:
                lst.append(w)
            m ^= lsb
        adj_lr.append(lst)
    match_r = [-1] * len(right_pos)

    def augment(u, seen):
        for w in adj_lr[u]:
            if not seen[w]:
                seen[w] = True
                if match_r[w] < 0 or augment(match_r[w], seen):
                    match_r[w] = u
                    return True
        return False

    order = sorted(range(len(left)), key=lambda u: len(adj_lr[u]))
    matching = 0
    for u in order:
        if augment(u, [False] * len(right_pos)):
            matching += 1
    return matching


_component_cache = {}


def solve_component(adj, n, color, bipartite):
    # Exact memoization: repeated components within a batch are free.
    key = (tuple(adj), tuple(color) if bipartite else None)
    hit = _component_cache.get(key)
    if hit is not None:
        return hit
    result = _solve_component(adj, n, color, bipartite)
    if len(_component_cache) < 8192:
        _component_cache[key] = result
    return result


def _solve_component(adj, n, color, bipartite):
    if n == 1:
        return 0
    edges2 = sum(map(int.bit_count, adj))
    if edges2 == 0:
        return 0
    if bipartite:
        return bipartite_cover(adj, n, color)
    if edges2 == n * (n - 1):
        return n - 1
    full = (1 << n) - 1
    ub = greedy_bounds(adj, n, full)
    order = sorted(range(n), key=lambda v: adj[v].bit_count())
    lb = matching_lb(adj, full, order)
    if lb >= ub:
        return ub
    avg_deg = edges2 / n
    # Benchmarks (random/regular/structured N=40): the complement-clique
    # route wins almost everywhere except very sparse leaf-heavy graphs,
    # where direct vertex-cover branch and bound wins.
    if avg_deg >= 2.8 or n - ub <= 11:
        return solve_clique_route(adj, n, ub)
    return solve_branch_route(adj, n, ub, order)


def solve_graph(n, adj):
    total = 0
    unseen = (1 << n) - 1
    color = [-1] * n
    pos = [-1] * n
    while unseen:
        start = (unseen & -unseen).bit_length() - 1
        comp = []
        stack = [start]
        unseen &= ~(1 << start)
        color[start] = 0
        bipartite = True
        while stack:
            v = stack.pop()
            comp.append(v)
            m = adj[v]
            while m:
                lsb = m & -m
                w = lsb.bit_length() - 1
                m ^= lsb
                if color[w] < 0:
                    color[w] = color[v] ^ 1
                    unseen &= ~(1 << w)
                    stack.append(w)
                elif color[w] == color[v]:
                    bipartite = False
        cn = len(comp)
        if cn == 1:
            continue
        if cn == n:
            total += solve_component(adj, n, color, bipartite)
            break
        for i, v in enumerate(comp):
            pos[v] = i
        local_adj = [0] * cn
        local_color = [0] * cn
        for i, v in enumerate(comp):
            local_color[i] = color[v]
            m = adj[v]
            mapped = 0
            while m:
                lsb = m & -m
                mapped |= 1 << pos[lsb.bit_length() - 1]
                m ^= lsb
            local_adj[i] = mapped
        for v in comp:
            pos[v] = -1
        total += solve_component(local_adj, cn, local_color, bipartite)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    if os.path.isdir("/input"):
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
        if names:
            name = names[0]
            with open(os.path.join("/input", name), "rb") as fh:
                data = fh.read()
            result = solve(data)
            os.makedirs("/output", exist_ok=True)
            with open(os.path.join("/output", name[:-3] + ".out"), "wb") as fh:
                fh.write(result)
            return
    data = sys.stdin.buffer.read()
    sys.stdout.buffer.write(solve(data))


if __name__ == "__main__":
    main()
