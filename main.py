"""Minimum vertex cover, exact and fast, for batches of graphs (N <= 40).

Minimum vertex cover = N - (maximum independent set), so both solvers
below compute a maximum independent set (MIS) over bitmask adjacency.

Pipeline per graph:
  * isolated vertices are dropped (never in a cover),
  * the graph is split into connected components (solved separately),
  * degree <= 1 vertices are taken into the independent set at once
    (a leaf, or an isolated vertex of the remaining core, is always in
    some maximum independent set, together with removing its neighbour),
  * the remaining core is renumbered by increasing degree, then solved by
      - sparse core (average degree < 4): branch and bound that keeps
        taking degree <= 1 vertices and otherwise branches on a
        maximum-degree vertex (in the set / out of the set), or
      - denser core: a maximum-clique branch and bound (BBMC style) on
        the complement graph, bounded by a greedy colouring of the
        candidates; an independent set here is a clique there.
    Very dense cores skip the renumbering (the clique search is already
    trivial there and renumbering would cost more than it saves).

Input/output follow the bounty kit: read the only file in
MAKEFUN_INPUT_DIR (fallback /input), write <id>.out in
MAKEFUN_OUTPUT_DIR (fallback /output), one integer per line.
"""

import os

BITS = [1 << i for i in range(64)]


def mis_branch(adj, cand):
    """MIS size in `cand` by degree<=1 reduction + max-degree branching."""
    # adj/BITS bound as defaults: local lookups in the hot recursion.
    def search(cand, adj=adj, BITS=BITS):
        taken = 0
        while cand:
            scan = cand
            branch_v = -1
            branch_d = -1
            leaf = -1
            while scan:
                lsb = scan & -scan
                v = lsb.bit_length() - 1
                scan ^= lsb
                d = (adj[v] & cand).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d > branch_d:
                    branch_d = d
                    branch_v = v
            if leaf >= 0:
                taken += 1
                cand &= ~(BITS[leaf] | adj[leaf])
                continue
            bit = BITS[branch_v]
            inside = 1 + search(cand & ~(bit | adj[branch_v]))
            outside = search(cand & ~bit)
            return taken + (inside if inside >= outside else outside)
        return taken

    return search(cand)


def mis_clique(adj, cand0):
    """MIS size in `cand0` as a max clique in the complement (BBMC)."""
    comp = [0] * 64
    scan = cand0
    while scan:
        lsb = scan & -scan
        v = lsb.bit_length() - 1
        scan ^= lsb
        comp[v] = cand0 & ~adj[v] & ~lsb

    # Greedy independent set (vertices are degree-ascending after the
    # renumbering in solve_one, so plain bit order is a good heuristic)
    # gives the initial lower bound.
    best = 0
    cand = cand0
    while cand:
        lsb = cand & -cand
        v = lsb.bit_length() - 1
        best += 1
        cand &= ~(lsb | adj[v])
    best = [best]

    def expand(cand, depth, comp=comp, best=best, BITS=BITS):
        # Greedy colouring of the complement: each colour class is a
        # clique of the original graph, so an independent set takes at
        # most one vertex per colour and the colour number bounds it.
        verts = []
        colors = []
        remaining = cand
        color = 0
        while remaining:
            color += 1
            avail = remaining
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                colors.append(color)
                remaining &= ~lsb
                avail &= ~(lsb | comp[v])
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best[0]:
                return
            v = verts[i]
            new_cand = cand & comp[v]
            if new_cand:
                expand(new_cand, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            cand &= ~BITS[v]

    expand(cand0, 0)
    return best[0]


def solve_one(n, adj):
    """Size of a minimum vertex cover of one graph."""
    if n == 0:
        return 0
    cand = 0
    min_deg = n
    for v in range(n):
        if adj[v]:
            cand |= BITS[v]
            d = adj[v].bit_count()
            if d < min_deg:
                min_deg = d
    if not cand:
        return 0
    # Dense and certainly connected (min degree >= n/2), no leaves:
    # go straight to the clique search on the original labels.
    if min_deg >= 2 and 2 * min_deg >= n and cand.bit_count() == n:
        return n - mis_clique(adj, cand)

    answer = 0
    while cand:
        # One connected component, by bitmask frontier expansion.
        seed = cand & -cand
        component = seed
        frontier = seed
        while frontier:
            neighbours = 0
            scan = frontier
            while scan:
                lsb = scan & -scan
                neighbours |= adj[lsb.bit_length() - 1]
                scan ^= lsb
            frontier = neighbours & cand & ~component
            component |= frontier
        cand &= ~component
        size = component.bit_count()

        # Take every degree <= 1 vertex of the core into the MIS.
        core = component
        taken = 0
        while core:
            scan = core
            leaf = -1
            while scan:
                lsb = scan & -scan
                v = lsb.bit_length() - 1
                scan ^= lsb
                if (adj[v] & core).bit_count() <= 1:
                    leaf = v
                    break
            if leaf < 0:
                break
            taken += 1
            core &= ~(BITS[leaf] | adj[leaf])

        if not core:
            mis = taken
        else:
            verts = []
            degs = []
            deg_sum = 0
            scan = core
            while scan:
                lsb = scan & -scan
                v = lsb.bit_length() - 1
                scan ^= lsb
                d = (adj[v] & core).bit_count()
                verts.append(v)
                degs.append(d)
                deg_sum += d
            core_size = len(verts)
            avg_deg = deg_sum / core_size
            if avg_deg > 14:
                mis = taken + mis_clique(adj, core)
            else:
                # Renumber the core by increasing degree: the colouring
                # and greedy passes then meet low-degree vertices first.
                order = [v for _, v in sorted(zip(degs, verts))]
                pos = {old: i for i, old in enumerate(order)}
                new_adj = [0] * core_size
                for i, old in enumerate(order):
                    nbrs = adj[old] & core
                    mask = 0
                    while nbrs:
                        lsb = nbrs & -nbrs
                        mask |= BITS[pos[lsb.bit_length() - 1]]
                        nbrs ^= lsb
                    new_adj[i] = mask
                full = (1 << core_size) - 1
                if avg_deg < 4:
                    mis = taken + mis_branch(new_adj, full)
                else:
                    mis = taken + mis_clique(new_adj, full)
        answer += size - mis
    return answer


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = os.listdir(in_dir)
    name = names[0]
    if len(names) > 1:
        for candidate in names:
            if candidate.endswith(".in"):
                name = candidate
                break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()

    # Every number in the input is at most 1560 (the largest M), so for
    # large inputs a prebuilt token->int dict beats int() per token.
    if len(data) > 20000:
        table = {str(i).encode(): i for i in range(1561)}
        try:
            ints = list(map(table.__getitem__, data.split()))
        except KeyError:
            ints = list(map(int, data.split()))
    else:
        ints = list(map(int, data.split()))

    answers = []
    idx = 1
    for _ in range(ints[0]):
        n = ints[idx]
        m = ints[idx + 1]
        idx += 2
        adj = [0] * n
        seg = ints[idx:idx + 2 * m]
        idx += 2 * m
        it = iter(seg)
        for u, v in zip(it, it):
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        answers.append(str(solve_one(n, adj)))

    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    text = "\n".join(answers) + "\n"
    try:
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    except FileNotFoundError:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
