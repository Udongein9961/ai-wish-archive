"""Project actual pairs of exterior points on blocks through a fixed internal point."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement


class MateTransport:
    def __init__(self, adj, autos, vertex_reps, declare, landmarks=None):
        self.adj = adj
        self.autos = autos
        self.reps = vertex_reps
        self.declare = declare
        self.landmarks = landmarks
        self.orbit_sizes = Counter(vertex_reps.values())
        self.seen = defaultdict(set)
        universe = (1 << len(adj)) - 1
        self.observers = {(x, c): (adj[x] if c else universe ^ adj[x] ^ (1 << x))
                          for x in set(vertex_reps.values()) for c in (0, 1)}

    def endpoints(self, red):
        images = [sum(1 << g[v] for v in range(len(g)) if red >> v & 1)
                  for g in self.autos]
        labels = []
        for v in range(len(self.adj)):
            x = self.reps[v]
            c = red >> v & 1
            observers = self.observers[x, c]
            counts = Counter((image if c else ~image) & observers
                             for g, image in zip(self.autos, images) if g[v] == x)
            if self.landmarks:
                tag=self.landmarks.tag(red)<<len(self.adj)
                counts=Counter({sig|tag:k for sig,k in counts.items()})
            entries = []
            for signature, count in sorted(counts.items()):
                key = ("exteriorMate", x, c, signature)
                if signature not in self.seen[x, c]:
                    self.seen[x, c].add(signature)
                    self.declare(key, 0, 0)
                entries.append((key, count))
            labels.append(tuple(entries))
        return labels

    def add_pairs(self, add):
        for (x, c), signatures in self.seen.items():
            for a, b in combinations_with_replacement(sorted(signatures), 2):
                if not (a & b & self.observers[x,c]):
                    row = Counter({("exteriorMate", x, c, a): -len(self.autos)})
                    row["exteriorMate", x, c, b] -= len(self.autos)
                    if self.landmarks:
                        self.landmarks.edge(row,c,a>>len(self.adj),b>>len(self.adj),self.orbit_sizes[x])
                    add(row)
