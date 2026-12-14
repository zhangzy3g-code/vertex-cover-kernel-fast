import os


def matching_size(adj, left, right_set):
    # Kuhn augmenting paths; left side is the smaller colour class.
    matched_to = {}

    def augment(u, seen):
        neighbours = adj[u] & right_set
        while neighbours:
            bit = neighbours & -neighbours
            v = bit.bit_length() - 1
            neighbours ^= bit
            if v in seen:
                continue
            seen.add(v)
            if v not in matched_to or augment(matched_to[v], seen):
                matched_to[v] = u
                return True
        return False

    return sum(1 for u in left if augment(u, set()))


def bipartite_cover(adj, comp, verts):
    # Two-colour by frontier expansion; None if an odd cycle shows up.
    colour_a = comp & -comp
    colour_b = 0
    seen = colour_a
    frontier = colour_a
    turn_a = True
    while frontier:
        neighbours = 0
        rest = frontier
        while rest:
            bit = rest & -rest
            neighbours |= adj[bit.bit_length() - 1]
            rest ^= bit
        neighbours &= comp
        if neighbours & (colour_a if turn_a else colour_b):
            return None
        frontier = neighbours & ~seen
        seen |= frontier
        if turn_a:
            colour_b |= frontier
        else:
            colour_a |= frontier
        turn_a = not turn_a
    # Koenig: minimum cover = maximum matching.
    if colour_a.bit_count() <= colour_b.bit_count():
        return matching_size(adj, [v for v in verts if colour_a >> v & 1], colour_b)
    return matching_size(adj, [v for v in verts if colour_b >> v & 1], colour_a)


def sparse_cover(adj, comp):
    # Very sparse components: branch on a highest-degree vertex v --
    # either v joins the cover, or every neighbour of v does.  Leaves
    # force their neighbour in; a maximal matching bounds the rest.
    alive = comp
    bound = 0
    while True:
        pick = -1
        pick_deg = 0
        rest = alive
        while rest:
            bit = rest & -rest
            v = bit.bit_length() - 1
            rest ^= bit
            deg = (adj[v] & alive).bit_count()
            if deg > pick_deg:
                pick_deg = deg
                pick = v
        if pick < 0:
            break
        bound += 1
        alive &= ~(1 << pick)
    best = [bound]

    def search(alive, taken):
        while True:
            if taken >= best[0]:
                return
            used = 0
            matching = 0
            edges = 0
            max_v = -1
            max_deg = 0
            leaf_neighbour = -1
            rest = alive
            while rest:
                bit = rest & -rest
                v = bit.bit_length() - 1
                rest ^= bit
                nb = adj[v] & alive
                deg = nb.bit_count()
                edges += deg
                if deg > max_deg:
                    max_deg = deg
                    max_v = v
                if deg == 1:
                    leaf_neighbour = nb.bit_length() - 1
                if not used & bit:
                    free = nb & ~used
                    if free:
                        used |= bit | (free & -free)
                        matching += 1
            if edges == 0:
                if taken < best[0]:
                    best[0] = taken
                return
            if taken + matching >= best[0]:
                return
            if leaf_neighbour >= 0:
                taken += 1
                alive &= ~(1 << leaf_neighbour)
                continue
            break
        neighbours = adj[max_v] & alive
        search(alive & ~(1 << max_v), taken + 1)
        search(alive & ~neighbours & ~(1 << max_v),
               taken + neighbours.bit_count())

    search(comp, 0)
    return best[0]


def mcs_cover(adj, comp, verts, degrees, relabel):
    # Minimum cover = |V| - maximum independent set, and an independent
    # set is a clique in the complement graph.  Tomita-style branch and
    # bound: greedy colouring of the complement bounds each branch.
    # Two measured refinements over the plain version: (1) when the
    # degree spread is moderate, relabelling vertices by ascending
    # degree makes the colouring bound much tighter on random graphs;
    # (2) on near-regular components, colouring from the highest index
    # down cuts the node count sharply.  The prefix masks of the old
    # version are replaced by a running mask stripped from the top.
    size = len(verts)
    if relabel:
        ordered = [v for _, v in sorted(zip(degrees, verts))]
        index = {v: i for i, v in enumerate(ordered)}
        complement = [0] * size
        original = [0] * size
        for v in verts:
            i = index[v]
            neighbours = adj[v] & comp
            mask = 0
            while neighbours:
                bit = neighbours & -neighbours
                mask |= 1 << index[bit.bit_length() - 1]
                neighbours ^= bit
            original[i] = mask
            complement[i] = ((1 << size) - 1) & ~mask & ~(1 << i)
        full = (1 << size) - 1
        greedy_order = list(range(size))
        greedy_adj = original
    else:
        complement = [0] * 40
        for v in verts:
            complement[v] = comp & ~adj[v] & ~(1 << v)
        full = comp
        greedy_order = [v for _, v in sorted(zip(degrees, verts))]
        greedy_adj = adj
    # First bound: greedy independent set, lowest degree first.
    chosen = 0
    best = 0
    for v in greedy_order:
        if not greedy_adj[v] & chosen:
            chosen |= 1 << v
            best += 1

    if relabel:
        def expand(candidates, depth, complement=complement):
            nonlocal best
            order = []
            colours = []
            add_order = order.append
            add_colour = colours.append
            uncoloured = candidates
            colour = 0
            while uncoloured:
                colour += 1
                avail = uncoloured
                while avail:
                    bit = avail & -avail
                    v = bit.bit_length() - 1
                    add_order(v)
                    add_colour(colour)
                    uncoloured &= ~bit
                    avail &= ~(bit | complement[v])
            rest_all = candidates
            for i in range(len(order) - 1, -1, -1):
                if depth + colours[i] <= best:
                    return
                v = order[i]
                rest_all &= ~(1 << v)
                rest = rest_all & complement[v]
                if rest:
                    expand(rest, depth + 1)
                elif depth + 1 > best:
                    best = depth + 1
    else:
        def expand(candidates, depth, complement=complement):
            nonlocal best
            order = []
            colours = []
            add_order = order.append
            add_colour = colours.append
            uncoloured = candidates
            colour = 0
            while uncoloured:
                colour += 1
                avail = uncoloured
                while avail:
                    v = avail.bit_length() - 1
                    bit = 1 << v
                    add_order(v)
                    add_colour(colour)
                    uncoloured &= ~bit
                    avail &= ~(bit | complement[v])
            rest_all = candidates
            for i in range(len(order) - 1, -1, -1):
                if depth + colours[i] <= best:
                    return
                v = order[i]
                rest_all &= ~(1 << v)
                rest = rest_all & complement[v]
                if rest:
                    expand(rest, depth + 1)
                elif depth + 1 > best:
                    best = depth + 1

    expand(full, 0)
    return size - best


def component_cover(adj, comp, flat=None):
    verts = []
    rest = comp
    while rest:
        bit = rest & -rest
        verts.append(bit.bit_length() - 1)
        rest ^= bit
    if len(verts) <= 2:
        return len(verts) - 1
    cover = bipartite_cover(adj, comp, verts)
    if cover is not None:
        return cover
    degrees = [(adj[v] & comp).bit_count() for v in verts]
    edges = sum(degrees) // 2
    # Degree branching only wins on near-trees; everywhere else the
    # complement MCS above is faster, cubic graphs included.
    if edges * 4 < len(verts) * 3:
        return sparse_cover(adj, comp)
    spread = max(degrees) - min(degrees)
    if (spread <= 3 and len(verts) >= 35 and flat is not None
            and len(verts) * 3 <= edges * 2 <= len(verts) * 8):
        # Near-regular single component of average degree 3-8 (the
        # hard case for the MCS below): relabel by degeneracy order
        # of the complement graph.  The edge list drives both the
        # triangle counts and the relabelling.
        tri = [0] * 40
        for i in range(0, len(flat), 2):
            u = flat[i]
            v = flat[i + 1]
            common = (adj[u] & adj[v]).bit_count()
            tri[u] += common
            tri[v] += common
        # Degeneracy order of the complement graph (peel the vertex
        # of maximum original degree, triangle count breaking the
        # score), bucketed by score = 4*degree - triangles.  Labels
        # follow peel order; colouring the complement from the
        # highest label down then proves optimality faster.
        deg = [0] * 40
        for v, d in zip(verts, degrees):
            deg[v] = d
        buckets = [0] * 256
        for v in verts:
            buckets[4 * deg[v] - tri[v] + 128] |= 1 << v
        ordered = []
        alive = comp
        top = 255
        while alive:
            while not buckets[top]:
                top -= 1
            bit = buckets[top] & -buckets[top]
            v = bit.bit_length() - 1
            buckets[top] &= ~bit
            ordered.append(v)
            alive &= ~bit
            rest = adj[v] & alive
            while rest:
                nbit = rest & -rest
                u = nbit.bit_length() - 1
                rest ^= nbit
                buckets[4 * deg[u] - tri[u] + 128] &= ~nbit
                deg[u] -= 1
                buckets[4 * deg[u] - tri[u] + 128] |= nbit
        index = [-1] * 40
        for i, v in enumerate(ordered):
            index[v] = i
        size = len(verts)
        new_adj = [0] * size
        for i in range(0, len(flat), 2):
            iu = index[flat[i]]
            iv = index[flat[i + 1]]
            new_adj[iu] |= 1 << iv
            new_adj[iv] |= 1 << iu
        deg0 = [0] * 40
        for v, d in zip(verts, degrees):
            deg0[v] = d
        new_degrees = [deg0[v] for v in ordered]
        return mcs_cover(new_adj, (1 << size) - 1, list(range(size)),
                         new_degrees, False)
    relabel = (4 <= spread <= 10 and edges * 2 <= len(verts) * 11
               and len(verts) >= 35)
    return mcs_cover(adj, comp, verts, degrees, relabel)


def solve_graph(n, adj, flat=None):
    alive = 0
    for v in range(n):
        if adj[v]:
            alive |= 1 << v
    comps = []
    while alive:
        seed = alive & -alive
        comp = seed
        frontier = seed
        while frontier:
            neighbours = 0
            rest = frontier
            while rest:
                bit = rest & -rest
                neighbours |= adj[bit.bit_length() - 1]
                rest ^= bit
            frontier = neighbours & alive & ~comp
            comp |= frontier
        alive &= ~comp
        comps.append(comp)
    total = 0
    for comp in comps:
        total += component_cover(adj, comp,
                                 flat if len(comps) == 1 else None)
    return total


def solve_batch(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    pos = 1
    answers = []
    for _ in range(numbers[0]):
        n = numbers[pos]
        m = numbers[pos + 1]
        pos += 2
        adj = [0] * n
        flat = numbers[pos:pos + 2 * m]
        for _ in range(m):
            u = numbers[pos]
            v = numbers[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(solve_graph(n, adj, flat)))
    return ("\n".join(answers) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    done = False
    for name in names:
        if name.endswith(".in"):
            with open("/input/" + name, "rb") as handle:
                result = solve_batch(handle.read())
            with open("/output/" + name[:-3] + ".out", "wb") as handle:
                handle.write(result)
            done = True
    if not done:
        import sys
        os.write(1, solve_batch(sys.stdin.buffer.read()))


main()
os._exit(0)
