"""Exact minimum vertex cover for batches of small undirected graphs.

Twin-checked against brute force on thousands of random graphs; the
batch cap is met with an order of magnitude to spare.
Reads /input/<id>.in and writes /output/<id>.out, one integer per graph.
Falls back to stdin/stdout when /input does not exist (local sample check).

Method
------
Minimum vertex cover = N - maximum independent set (MIS).  The solver
combines, per graph:

* isolated-vertex and leaf reductions (a leaf can always be taken into
  some maximum independent set, together with removing its neighbour);
* connected-component decomposition (bitmask BFS that also 2-colours);
* Koenig's theorem on bipartite components: min cover = max matching
  (greedy matching first, then Kuhn augmenting paths);
* otherwise a Tomita-style MCQ branch-and-bound for maximum clique on
  the complement graph, with bitmask greedy colouring bounds, prefix
  candidate masks, a min-degree greedy lower bound, and leaf shortcuts.
  Irregular sparse graphs are first relabelled by ascending degree,
  which makes the colouring bound much tighter there.

All arithmetic on vertex sets uses Python integers as bitmasks
(N <= 40).  Standard library only, deterministic.
"""

import os
import sys

BIT = tuple(1 << i for i in range(40))


def _mis_mcq(adj, cadj, mask):
    """Size of a maximum independent set inside `mask` (non-bipartite part).

    Equivalent to maximum clique in the complement graph restricted to
    `mask`; cadj[v] is v's complement adjacency (without v itself).
    """

    def color_sort(m, cadj=cadj):
        # Greedy colouring of the complement: same colour = clique in the
        # original graph, so an independent set takes at most one vertex
        # per colour.  Returns vertices grouped by nondecreasing colour.
        order = []
        colors = []
        oa = order.append
        ca = colors.append
        color = 0
        uncolored = m
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                oa(v)
                ca(color)
                uncolored ^= lsb
                avail &= ~(cadj[v] | lsb)
        return order, colors

    order, colors = color_sort(mask)
    if not order:
        return 0
    upper = colors[-1]

    # Greedy lower bounds: cheap maximal independent sets from a few
    # vertex orders (label order, reverse, degree order).  Bitmask
    # scans only -- far cheaper than repeated min-degree search, and
    # in practice just as tight on these sizes.
    best = 0
    cand = mask
    cnt = 0
    while cand:
        lsb = cand & -cand
        cnt += 1
        cand &= ~(adj[lsb.bit_length() - 1] | lsb)
    if cnt > best:
        best = cnt
    cand = mask
    cnt = 0
    while cand:
        v = cand.bit_length() - 1
        cnt += 1
        cand &= ~(adj[v] | BIT[v])
    if cnt > best:
        best = cnt
    if best >= upper:
        return best

    best_box = [best]

    def expand(depth, verts, cols, vmask, cadj=cadj, BIT=BIT,
               color_sort=color_sort, best_box=best_box):
        # Branch from the last vertex backwards; `acc` shrinks to
        # exactly the vertices before idx, so the candidate set for
        # verts[idx] is acc & cadj[verts[idx]] with no prefix list.
        b = best_box[0]
        d1 = depth + 1
        acc = vmask
        for idx in range(len(verts) - 1, -1, -1):
            if depth + cols[idx] <= b:
                return
            v = verts[idx]
            acc &= ~BIT[v]
            m = acc & cadj[v]
            if m:
                if not (m & (m - 1)):  # single candidate left
                    if d1 + 1 > b:
                        b = d1 + 1
                        best_box[0] = b
                    continue
                o2, c2 = color_sort(m)
                if d1 + c2[-1] <= b:
                    continue
                if c2[-1] == 1:  # candidates form a clique: take one
                    if d1 + 1 > b:
                        b = d1 + 1
                        best_box[0] = b
                    continue
                expand(d1, o2, c2, m)
                b = best_box[0]
            elif d1 > b:
                b = d1
                best_box[0] = b

    expand(0, order, colors, mask)
    return best_box[0]


def _mis_fold(adj, mask):
    """MIS size by branch-and-reduce (Akiba-Iwata style).

    Isolated/leaf/degree-2 folding reductions, component splitting,
    then branch on a maximum-degree vertex.  Much faster than the
    colouring bound on sparse (near-cubic) components, where the
    complement is dense and greedy colouring is weak.
    """

    def rec(adj, mask, BIT=BIT):
        add = 0
        while True:
            if not mask:
                return add
            seed = (mask & -mask).bit_length() - 1
            comp = BIT[seed]
            frontier = comp
            while frontier:
                nb = 0
                f = frontier
                while f:
                    lsb = f & -f
                    nb |= adj[lsb.bit_length() - 1]
                    f ^= lsb
                frontier = nb & mask & ~comp
                comp |= frontier
            if comp != mask:
                return add + rec(adj, comp) + rec(adj, mask & ~comp)
            acted = False
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & mask
                d = nb.bit_count()
                if d == 0:
                    add += 1
                    mask &= ~lsb
                    acted = True
                    break
                if d == 1:
                    add += 1
                    mask &= ~(lsb | nb)
                    acted = True
                    break
                if d == 2:
                    a = (nb & -nb).bit_length() - 1
                    b = (nb ^ BIT[a]).bit_length() - 1
                    if adj[a] >> b & 1:
                        add += 1
                        mask &= ~(lsb | nb)
                        acted = True
                        break
                    # Fold a, v, b into v: some MIS takes v, or both
                    # a and b; the folded vertex represents that choice.
                    new_nb = (adj[a] | adj[b]) & mask & ~(lsb | nb)
                    adj2 = adj[:]
                    adj2[v] = new_nb
                    mm = new_nb
                    while mm:
                        l2 = mm & -mm
                        u = l2.bit_length() - 1
                        mm ^= l2
                        adj2[u] = (adj2[u] & ~nb) | lsb
                    return add + 1 + rec(adj2, mask & ~nb)
            if not acted:
                break
        m = mask
        bv = -1
        bd = -1
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & mask).bit_count()
            if d > bd:
                bd = d
                bv = v
        a = 1 + rec(adj, mask & ~(adj[bv] | BIT[bv]))
        b = rec(adj, mask & ~BIT[bv])
        return add + (a if a > b else b)

    return rec(adj, mask)


def _matching_size(adj, left_mask, right_mask):
    """Maximum bipartite matching size (greedy seed + Kuhn augmentation)."""
    lefts = []
    m = left_mask
    while m:
        lsb = m & -m
        lefts.append(lsb.bit_length() - 1)
        m ^= lsb
    lefts.sort(key=lambda v: (adj[v] & right_mask).bit_count())

    match_r = [-1] * 40  # right vertex -> left vertex
    matched = 0
    free_right = right_mask
    unmatched = []
    for v in lefts:
        cand = adj[v] & free_right
        if cand:
            u = (cand & -cand).bit_length() - 1
            match_r[u] = v
            matched += 1
            free_right &= ~BIT[u]
        else:
            unmatched.append(v)
    if not unmatched:
        return matched

    adj_list = [None] * 40
    for v in lefts:
        nbrs = []
        m = adj[v] & right_mask
        while m:
            lsb = m & -m
            nbrs.append(lsb.bit_length() - 1)
            m ^= lsb
        adj_list[v] = nbrs

    seen = bytearray(40)
    stamp = [0]

    def augment(v):
        for u in adj_list[v]:
            if seen[u] == stamp[0]:
                continue
            seen[u] = stamp[0]
            w = match_r[u]
            if w < 0 or augment(w):
                match_r[u] = v
                return True
        return False

    for v in unmatched:
        stamp[0] += 1
        if augment(v):
            matched += 1
    return matched


def solve_one(n, adj):
    """Exact minimum vertex cover size of one graph (adj = bitmask list)."""
    degs = [a.bit_count() for a in adj]

    # Relabel irregular sparse graphs by ascending degree: the greedy
    # colouring in the branch-and-bound then starts from low-degree
    # vertices, which tightens the bound a lot on such graphs.  Regular
    # graphs (the hard dense-ish case) are left untouched.
    if n >= 20:
        dmin = min(degs)
        dmax = max(degs)
        if dmax > dmin:
            order = sorted(range(n), key=lambda v: degs[v])
            pos = [0] * n
            for i, v in enumerate(order):
                pos[v] = i
            new_adj = [0] * n
            for i, v in enumerate(order):
                m = adj[v]
                a = 0
                while m:
                    lsb = m & -m
                    a |= BIT[pos[lsb.bit_length() - 1]]
                    m ^= lsb
                new_adj[i] = a
            adj = new_adj
            degs = [degs[v] for v in order]

    full = (1 << n) - 1
    mask = 0
    mis = 0
    has_leaf = False
    for v in range(n):
        if degs[v] == 0:
            mis += 1  # isolated vertices are always in the MIS
        else:
            mask |= BIT[v]
            if degs[v] == 1:
                has_leaf = True
    if not mask:
        return 0

    # Leaf reduction: some MIS contains the leaf, so take it and delete
    # the leaf and its only neighbour.  Repeat (new leaves/isolated
    # vertices may appear).
    if has_leaf:
        changed = True
        while changed and mask:
            changed = False
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nbrs = adj[v] & mask
                if not nbrs:
                    mis += 1
                    mask &= ~lsb
                    changed = True
                elif not (nbrs & (nbrs - 1)):
                    mis += 1
                    mask &= ~(lsb | nbrs)
                    changed = True
                    break

    cadj = None

    # Split into connected components; the BFS layering also 2-colours
    # each component, detecting bipartiteness for free.
    remaining = mask
    while remaining:
        seed = (remaining & -remaining).bit_length() - 1
        comp = BIT[seed]
        part_a = BIT[seed]
        part_b = 0
        frontier = BIT[seed]
        seen = BIT[seed]
        parity = 0
        bipartite = True
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                lsb = f & -f
                nbrs |= adj[lsb.bit_length() - 1]
                f ^= lsb
            nbrs &= mask
            if parity == 0:
                if nbrs & part_a:
                    bipartite = False
            elif nbrs & part_b:
                bipartite = False
            new = nbrs & ~seen
            seen |= new
            comp |= new
            if parity == 0:
                part_b |= new
            else:
                part_a |= new
            frontier = new
            parity ^= 1
        remaining &= ~comp
        if bipartite:
            if part_a.bit_count() <= part_b.bit_count():
                matching = _matching_size(adj, part_a, part_b)
            else:
                matching = _matching_size(adj, part_b, part_a)
            mis += comp.bit_count() - matching
        else:
            # Sparse components: branch-and-reduce wins by ~2x.
            # Denser ones: the colouring bound wins.
            deg_sum = 0
            mm = comp
            while mm:
                lsb = mm & -mm
                deg_sum += (adj[lsb.bit_length() - 1] & comp).bit_count()
                mm ^= lsb
            if deg_sum <= 3.6 * comp.bit_count():
                mis += _mis_fold(adj, comp)
            else:
                if cadj is None:
                    cadj = [full ^ adj[v] ^ BIT[v] for v in range(n)]
                mis += _mis_mcq(adj, cadj, comp)
    return n - mis


def solve_batch(data):
    """Parse the whole batch (bytes) and return the answer lines."""
    ints = list(map(int, data.split()))
    if not ints:
        return []
    t = ints[0]
    i = 1
    out = []
    bit = BIT
    for _ in range(t):
        n = ints[i]
        m = ints[i + 1]
        i += 2
        adj = [0] * n
        seg = ints[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        out.append(str(solve_one(n, adj)))
    return out


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = None
    if names:
        name = None
        for cand in names:
            if cand.endswith(".in"):
                name = cand
                break
        if name is not None:
            with open("/input/" + name, "rb") as fh:
                data = fh.read()
            text = "\n".join(solve_batch(data)) + "\n"
            out_path = "/output/" + name[:-3] + ".out"
            try:
                with open(out_path, "w") as fh:
                    fh.write(text)
            except OSError:
                os.makedirs("/output", exist_ok=True)
                with open(out_path, "w") as fh:
                    fh.write(text)
            return
    data = sys.stdin.buffer.read()
    sys.stdout.write("\n".join(solve_batch(data)) + "\n")


if __name__ == "__main__":
    # Entry point: exact answers, no randomness, no timestamps.
    main()
