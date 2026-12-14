import os


def matching_cover(adj, left, right_set):
    # König: minimum vertex cover of a bipartite graph = maximum matching.
    match_to = {}

    def augment(u, seen):
        nb = adj[u] & right_set
        while nb:
            bit = nb & -nb
            v = bit.bit_length() - 1
            nb ^= bit
            if v in seen:
                continue
            seen.add(v)
            if v not in match_to or augment(match_to[v], seen):
                match_to[v] = u
                return True
        return False

    total = 0
    for u in left:
        if augment(u, set()):
            total += 1
    return total


def clique_cover(adj, verts, full):
    # Minimum cover = |V| - maximum independent set, and an independent
    # set here is a clique in the complement graph.  Tomita-style
    # branch and bound with greedy colouring bounds on the complement.
    comp = {}
    for v in verts:
        comp[v] = full & ~adj[v] & ~(1 << v)
    # Greedy independent set (lowest degree first) as the first bound.
    chosen = 0
    best = 0
    for v in sorted(verts, key=lambda x: (adj[x] & full).bit_count()):
        if not adj[v] & chosen:
            chosen |= 1 << v
            best += 1
    best_box = [best]

    def expand(candidates, depth):
        # Colour-sort candidates in the complement graph.
        order = []
        colors = []
        uncolored = candidates
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                bit = avail & -avail
                v = bit.bit_length() - 1
                order.append(v)
                colors.append(color)
                uncolored &= ~bit
                avail &= ~bit
                avail &= ~comp[v]
        prefix = [0]
        for u in order:
            prefix.append(prefix[-1] | 1 << u)
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best_box[0]:
                return
            v = order[i]
            rest = prefix[i] & comp[v]
            if rest:
                expand(rest, depth + 1)
            elif depth + 1 > best_box[0]:
                best_box[0] = depth + 1

    expand(full, 0)
    return len(verts) - best_box[0]


def branch_cover(adj, full):
    # Sparse graphs: branch on a maximum-degree vertex v -- either v is
    # in the cover, or all of its neighbours are.  Leaf reduction plus a
    # maximal-matching lower bound prune the search.
    # Greedy maximum-degree cover as the first upper bound.
    alive = full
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
    best_box = [bound]

    def search(alive, taken):
        while True:
            if taken >= best_box[0]:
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
                if taken < best_box[0]:
                    best_box[0] = taken
                return
            if taken + matching >= best_box[0]:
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

    search(full, 0)
    return best_box[0]


def component_cover(adj, comp):
    verts = []
    rest = comp
    while rest:
        bit = rest & -rest
        verts.append(bit.bit_length() - 1)
        rest ^= bit
    size = len(verts)
    if size <= 2:
        return size - 1
    # Bipartite colouring by bitmask frontier expansion.
    color_a = 0
    color_b = 0
    frontier = comp & -comp
    color_a |= frontier
    seen = frontier
    bipartite = True
    turn_a = True
    while frontier and bipartite:
        neighbours = 0
        rest = frontier
        while rest:
            bit = rest & -rest
            neighbours |= adj[bit.bit_length() - 1]
            rest ^= bit
        neighbours &= comp
        if neighbours & (color_a if turn_a else color_b):
            bipartite = False
            break
        frontier = neighbours & ~seen
        seen |= frontier
        if turn_a:
            color_b |= frontier
        else:
            color_a |= frontier
        turn_a = not turn_a
    if bipartite:
        if color_a.bit_count() <= color_b.bit_count():
            left = [v for v in verts if color_a >> v & 1]
            return matching_cover(adj, left, color_b)
        left = [v for v in verts if color_b >> v & 1]
        return matching_cover(adj, left, color_a)
    edges = sum((adj[v] & comp).bit_count() for v in verts) // 2
    if edges * 2 <= size * 5:
        return branch_cover(adj, comp)
    return clique_cover(adj, verts, comp)


def solve_graph(n, adj):
    alive = 0
    for v in range(n):
        if adj[v]:
            alive |= 1 << v
    total = 0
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
        total += component_cover(adj, comp)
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
        for _ in range(m):
            u = numbers[pos]
            v = numbers[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(solve_graph(n, adj)))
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
