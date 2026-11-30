"""Bound extensions of the 24 classified seventeen-block neighborhoods."""

from itertools import combinations, product

from seven_pair_catalog import EDGES, MATES, POINTS, named_catalog, pair, template_edges


def red_signatures(red, packing):
    used_pairs = {edge for triple in packing for edge in combinations(triple, 2)}
    free_blue_pairs = set(EDGES) - red - used_pairs
    signatures = []
    for side_choices in product((-1, 0, 1), repeat=7):
        contacts = {2 * i + choice for i, choice in enumerate(side_choices) if choice >= 0}
        if any(not contacts.intersection(triple) for triple in packing):
            continue
        options = []
        for u, v in sorted(free_blue_pairs):
            if u in contacts or v in contacts:
                continue
            if all(w in contacts or pair(w, u) in red or pair(w, v) in red
                   for w in POINTS if w not in (u, v)):
                options.append((u, v))
        signatures.append((contacts, options))
    return signatures


def matchings(options):
    for size in range(len(options) + 1):
        for edges in combinations(options, size):
            if len({v for edge in edges for v in edge}) == 2 * size:
                yield set(edges)


def maximum_extension(signatures):
    options = [(red, list(matchings(edges))) for red, edges in signatures]
    best = 0
    for i, (first, first_matchings) in enumerate(options):
        for second, second_matchings in options[i:]:
            if first & second:
                continue
            for edges_a in first_matchings:
                for edges_b in second_matchings:
                    if not edges_a & edges_b:
                        best = max(best, len(edges_a) + len(edges_b))
    return best


def main():
    count = signatures_total = largest_extension = 0
    for mask, records in named_catalog().items():
        base_edges = template_edges(mask)
        for word, packing, _ in records:
            red = MATES | {edge for i, edge in enumerate(base_edges) if not word >> i & 1}
            signatures = red_signatures(red, packing)
            if len(signatures) != 33 or any(len(edges) > 2 for _, edges in signatures):
                raise ValueError(f"Unexpected extra-leaf options for sign {mask}, word {word}")
            best = maximum_extension(signatures)
            if best > 2:
                raise ValueError(f"More than two extensions for sign {mask}, word {word}")
            largest_extension = max(largest_extension, best)
            signatures_total += len(signatures)
            count += 1
    if (count, signatures_total, largest_extension) != (24, 792, 2):
        raise ValueError("Unexpected extension totals")
    print("24 equality diagrams, 792 extra-leaf signatures, at most 2 additional blue blocks")


if __name__ == "__main__":
    main()
