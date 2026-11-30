"""Lower bounds on the exterior common neighbors of pairs of selected leaves."""

from itertools import combinations


def conflicts(edges, neighbors):
    result = []
    for edge in edges:
        a, b = edge
        edge_mask = (1 << a) | (1 << b)
        row = 0
        for i, other in enumerate(edges):
            x, y = other
            other_mask = (1 << x) | (1 << y)
            if other != edge and (edge_mask & other_mask
                    or any(neighbors[v] & other_mask == other_mask for v in edge)
                    or any(neighbors[v] & edge_mask == edge_mask for v in other)):
                row |= 1 << i
        result.append(row)
    return result


def assignments(domains, incompatible, inside_labels, fresh_count):
    fresh = ((1 << fresh_count) - 1) << inside_labels
    live = [known | (fresh if free else 0) for known, free in domains]

    def assign(todo, used):
        if not todo:
            return True
        i = min(todo, key=lambda j: (live[j].bit_count(), -incompatible[j].bit_count()))
        others = [j for j in todo if j != i]
        unopened = live[i] & fresh & ~used
        labels = (live[i] ^ unopened) | (unopened & -unopened)
        while labels:
            bit = labels & -labels
            labels ^= bit
            blocked = [j for j in others if incompatible[i] >> j & 1 and live[j] & bit]
            for j in blocked:
                live[j] ^= bit
            if assign(others, used | bit):
                return True
            for j in blocked:
                live[j] ^= bit
        return False

    return assign(list(range(len(domains))), 0)


def pair_bounds(red_graph, order):
    size = len(red_graph)
    center = size
    known = range(size + 1)
    full = (1 << len(known)) - 1
    red = [adj | (1 << center) for adj in red_graph] + [(1 << size) - 1]
    blue = [full ^ adj ^ (1 << v) for v, adj in enumerate(red)]
    colors = (blue, red)
    fixed = {}
    for x in range(0, size, 2):
        fixed[x, x + 1] = center
        fixed[x, center] = x + 1
        fixed[x + 1, center] = x

    def allowed_block(x, y, z, color):
        pts = tuple(sorted((x, y, z)))
        for edge in combinations(pts, 2):
            u, v = edge
            if not (colors[color][u] >> v & 1) or (edge in fixed and fixed[edge] not in pts):
                return False
        wanted = (1 << x) | (1 << y) | (1 << z)
        return all(adj & wanted != wanted for adj in colors[color])

    answers = [{}, {}]
    for edge in combinations(range(size), 2):
        a, b = edge
        own = red[a] >> b & 1
        for other in (0, 1):
            queried = own ^ other
            opposite = 1 - queried
            common = [v for v in known if colors[queried][a] & colors[queried][b] & (1 << v)]
            blockers = [v for v in known if colors[opposite][a] & colors[opposite][b] & (1 << v)]
            labels = [a, b, *common]
            tasks = [e for e in combinations(blockers, 2) if colors[opposite][e[0]] >> e[1] & 1]
            domains = [(sum(1 << i for i, z in enumerate(labels) if allowed_block(*e, z, opposite)),
                        e not in fixed) for e in tasks]
            incompatible = conflicts(tasks, colors[opposite])
            upper = (order - size - 1) if other else (10 - len(common))
            lower = next((n for n in range(upper + 1)
                          if assignments(domains, incompatible, len(labels), n)), upper + 1)
            answers[other][edge] = lower, upper
    return answers
