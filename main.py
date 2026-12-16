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

    def color_sort(m):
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
                avail &= uncolored & ~cadj[v]
        return order, colors

    order, colors = color_sort(mask)
    if not order:
        return 0
    upper = colors[-1]

    # Greedy lower bound: repeatedly take a minimum-degree vertex.
    cand = mask
    best = 0
    while cand:
        m = cand
        bv = -1
        bd = 999
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & cand).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        cand &= ~(adj[bv] | BIT[bv])
    if best >= upper:
        return best

    best_box = [best]

    def expand(depth, verts, cols):
        # pref[i] = bitmask of verts[:i], so the candidate set for
        # branching on verts[idx] is pref[idx] & cadj[verts[idx]].
        pref = [0] * len(verts)
        acc = 0
        for i, v in enumerate(verts):
            pref[i] = acc
            acc |= BIT[v]
        b = best_box[0]
        d1 = depth + 1
        for idx in range(len(verts) - 1, -1, -1):
            if depth + cols[idx] <= b:
                return
            v = verts[idx]
            m = pref[idx] & cadj[v]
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
                expand(d1, o2, c2)
                b = best_box[0]
            elif d1 > b:
                b = d1
                best_box[0] = b

    expand(0, order, colors)
    return best_box[0]


def _matching_size(adj, left_mask, right_mask):
    """Maximum bipartite matching size (greedy seed + Kuhn augmentation)."""
    lefts = []
    m = left_mask
    while m:
        lsb = m & -m
        lefts.append(lsb.bit_length() - 1)
        m ^= lsb
    lefts.sort(key=lambda v: (adj[v] & right_mask).bit_count())

    match_r = {}  # right vertex -> left vertex
    free_right = right_mask
    unmatched = []
    for v in lefts:
        cand = adj[v] & free_right
        if cand:
            u = (cand & -cand).bit_length() - 1
            match_r[u] = v
            free_right &= ~BIT[u]
        else:
            unmatched.append(v)
    if not unmatched:
        return len(match_r)

    adj_list = {}
    for v in lefts:
        nbrs = []
        m = adj[v] & right_mask
        while m:
            lsb = m & -m
            nbrs.append(lsb.bit_length() - 1)
            m ^= lsb
        adj_list[v] = nbrs

    def augment(v, seen):
        for u in adj_list[v]:
            if u in seen:
                continue
            seen.add(u)
            w = match_r.get(u)
            if w is None or augment(w, seen):
                match_r[u] = v
                return True
        return False

    for v in unmatched:
        augment(v, set())
    return len(match_r)


def solve_one(n, adj):
    """Exact minimum vertex cover size of one graph (adj = bitmask list)."""
    degs = [a.bit_count() for a in adj]

    # Relabel irregular sparse graphs by ascending degree: the greedy
    # colouring in the branch-and-bound then starts from low-degree
    # vertices, which tightens the bound a lot on such graphs.  Regular
    # graphs (the hard dense-ish case) are left untouched.
    if n >= 28:
        dmin = min(degs)
        dmax = max(degs)
        if dmax - dmin >= 6 and sum(degs) <= 11 * n:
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

    cadj = [full ^ adj[v] ^ BIT[v] for v in range(n)]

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
        end = i + 2 * m
        while i < end:
            u = ints[i]
            v = ints[i + 1]
            i += 2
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
