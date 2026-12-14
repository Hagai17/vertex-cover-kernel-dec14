"""Exact minimum vertex cover for a batch of undirected graphs (N <= 40).

Reads the batch from the single file in /input (<id>.in) and writes one
integer per graph to /output/<id>.out.  Falls back to stdin/stdout when
/input is absent (local sample check).

Method: tau(G) = N - alpha(G), so we compute a maximum independent set.
Per connected component, a branch-and-bound over vertex bitmasks:
  * reduction: a vertex of degree <= 1 can always be taken into the
    independent set together with dropping its neighbour;
  * branch on a maximum-degree vertex: take it (drop it and its
    neighbours) or drop it;
  * bound: a greedy clique cover of the remaining graph bounds the
    independent set still reachable (one vertex per clique at most);
  * incumbent: greedy independent set in increasing-degree order.
"""
import os
import sys

sys.setrecursionlimit(10000)

BITS = [1 << i for i in range(40)]


def alpha_component(adj, mask):
    # Greedy incumbent: increasing degree order.
    verts = []
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        verts.append(((adj[v] & mask).bit_count(), v))
    verts.sort()
    taken = 0
    iset = 0
    for _d, v in verts:
        if not (taken >> v) & 1:
            iset |= 1 << v
            taken |= (1 << v) | adj[v]
    # 1-swap local search on the greedy incumbent: swap in a vertex that
    # touches exactly one incumbent vertex, refill greedily, keep if larger.
    improved = True
    while improved:
        improved = False
        m = mask & ~iset
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb = adj[v] & iset
            if nb and nb & (nb - 1) == 0:
                cand = (iset & ~nb) | (1 << v)
                blocked = 0
                c = cand
                while c:
                    l = c & -c
                    blocked |= adj[l.bit_length() - 1]
                    c ^= l
                for _d, u in verts:
                    if (mask >> u) & 1 and not (cand >> u) & 1 and not (blocked >> u) & 1:
                        cand |= 1 << u
                        blocked |= adj[u]
                if cand.bit_count() > iset.bit_count():
                    iset = cand
                    improved = True
                    break
    best = [iset.bit_count()]

    def rec(mask, cur):
        while True:
            m = mask
            bv = -1
            bd = -1
            bnb = 0
            low_lsb = 0
            low_nb = 0
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    low_lsb = lsb
                    low_nb = nb
                    break
                if d > bd:
                    bd = d
                    bv = v
                    bnb = nb
            if low_lsb:
                cur += 1
                mask &= ~(low_lsb | low_nb)
                if not mask:
                    if cur > best[0]:
                        best[0] = cur
                    return
                continue
            break
        if not mask:
            if cur > best[0]:
                best[0] = cur
            return
        # Greedy clique-cover bound, with early exit past the limit.
        limit = best[0] - cur
        cnt = 0
        r = mask
        while r:
            cnt += 1
            if cnt > limit:
                break
            lsb = r & -r
            v = lsb.bit_length() - 1
            cand = r & adj[v]
            r ^= lsb
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                r ^= lsb
                cand &= adj[v]
        if cnt <= limit:
            return
        rec(mask & ~((1 << bv) | bnb), cur + 1)
        rec(mask & ~(1 << bv), cur)

    rec(mask, 0)
    return best[0]


def min_vertex_cover(adj, n):
    mask = (1 << n) - 1
    alpha = 0
    rest = mask
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nb = 0
            f = frontier
            while f:
                l = f & -f
                f ^= l
                nb |= adj[l.bit_length() - 1]
            frontier = nb & rest & ~comp
            comp |= frontier
        rest &= ~comp
        alpha += alpha_component(adj, comp)
    return n - alpha


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    i = 1
    out = []
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        bits = BITS
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        out.append(str(min_vertex_cover(adj, n)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = [x for x in os.listdir("/input") if x.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
