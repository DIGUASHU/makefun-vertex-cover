import os

f, = os.listdir('/input')
ints = list(map(int, open('/input/' + f, 'rb').read().split()))
out = []
p = 1


def mis_component(adj, comp, verts, deg):
    """Maximum independent set size of one connected component of G.

    Equals the maximum clique size of the complement graph, found by
    Tomita-style branch and bound: vertices are remapped by descending
    complement degree, a greedy clique seeds the incumbent, and each
    expansion greedily colours the candidate set (bitmask colour classes)
    so colour numbers bound how much any branch can still add.
    """
    verts.sort(key=deg.__getitem__)  # G-degree ascending = complement descending
    k = len(verts)
    pos = [0] * n
    for i, v in enumerate(verts):
        pos[v] = i
    full = (1 << k) - 1
    cadj = [0] * k
    for i, v in enumerate(verts):
        # Build complement adjacency in the new ids, iterating whichever
        # of the neighbour / non-neighbour sets is smaller.
        if deg[v] * 2 <= k:
            m = 0
            nb = adj[v]
            while nb:
                b = nb & -nb
                m |= 1 << pos[b.bit_length() - 1]
                nb ^= b
            cadj[i] = full & ~m & ~(1 << i)
        else:
            m = 0
            nb = comp & ~adj[v] & ~(1 << v)
            while nb:
                b = nb & -nb
                m |= 1 << pos[b.bit_length() - 1]
                nb ^= b
            cadj[i] = m

    # Greedy clique lower bound (highest complement degree first).
    best = 0
    cand = full
    while cand:
        v = (cand & -cand).bit_length() - 1
        best += 1
        cand &= cadj[v]

    def expand(size, cand):
        nonlocal best
        # Greedy colouring: order[] with non-decreasing colour bounds[].
        order = []
        bounds = []
        oa = order.append
        ba = bounds.append
        colour = 0
        rest = cand
        while rest:
            colour += 1
            avail = rest
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                oa(v)
                ba(colour)
                rest ^= b
                avail &= ~cadj[v]
                avail ^= b
        rem = cand
        for i in range(len(order) - 1, -1, -1):
            if size + bounds[i] <= best:
                return
            v = order[i]
            rem &= ~(1 << v)
            new = rem & cadj[v]
            if new:
                expand(size + 1, new)
            elif size + 1 > best:
                best = size + 1

    if best < k:
        expand(0, full)
    return best


for _ in range(ints[0]):
    n, m = ints[p], ints[p + 1]
    p += 2
    adj = [0] * n
    for u, v in zip(ints[p:p + 2 * m:2], ints[p + 1:p + 2 * m:2]):
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    p += 2 * m
    # Minimum vertex cover = n - maximum independent set.
    # Isolated vertices belong to every maximum independent set;
    # each connected component contributes independently.
    mis = 0
    rest = 0
    deg = [adj[v].bit_count() for v in range(n)]
    for v in range(n):
        if adj[v]:
            rest |= 1 << v
        else:
            mis += 1
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            fr = frontier
            while fr:
                b = fr & -fr
                nxt |= adj[b.bit_length() - 1]
                fr ^= b
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        verts = []
        c = comp
        while c:
            b = c & -c
            verts.append(b.bit_length() - 1)
            c ^= b
        mis += mis_component(adj, comp, verts, deg)
    out.append(str(n - mis))

open('/output/' + f[:-2] + 'out', 'w').write('\n'.join(out) + '\n')
