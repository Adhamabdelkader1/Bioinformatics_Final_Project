"""De Bruijn graph where every distinct k-mer is a directed edge.

Nodes are (k-1)-mers: k-mer  X = x1..xk  is an edge  prefix(X)=x1..x(k-1) -> suffix(X)=x2..xk.
Edge weight = k-mer multiplicity. A *unitig* is a maximal non-branching path
(all interior nodes have in-degree 1 and out-degree 1).
"""
from collections import defaultdict
from dataclasses import dataclass


@dataclass
class Unitig:
    kmers: list          # edges in path order
    start: str           # first node ((k-1)-mer)
    end: str             # last node

    def __len__(self):
        return len(self.kmers)

    def sequence(self):
        return self.kmers[0] + "".join(km[-1] for km in self.kmers[1:])


class DeBruijnGraph:
    def __init__(self, kmer_counts, k):
        self.k = k
        self.counts = dict(kmer_counts)
        self._out = defaultdict(list)
        self._in = defaultdict(list)
        for km in self.counts:
            if len(km) != k:
                raise ValueError("all k-mers must have length k")
            self._out[km[:-1]].append(km)
            self._in[km[1:]].append(km)

    # ----- basic structure -----
    def nodes(self):
        return set(self._out) | set(self._in)

    def n_edges(self):
        return len(self.counts)

    def outdeg(self, node):
        return len(self._out.get(node, ()))

    def indeg(self, node):
        return len(self._in.get(node, ()))

    def out_edges(self, node):
        return self._out.get(node, [])

    def in_edges(self, node):
        return self._in.get(node, [])

    def _is_simple(self, node):
        return self.indeg(node) == 1 and self.outdeg(node) == 1

    # ----- unitigs -----
    def unitigs(self):
        """All maximal non-branching paths (each edge belongs to exactly one)."""
        used, result = set(), []
        for km in sorted(self.counts):               # sorted -> deterministic output
            if km in used or self._is_simple(km[:-1]):
                continue                             # interior edges are reached from a path start
            result.append(self._walk(km, used))
        for km in sorted(self.counts):               # leftover edges lie on isolated simple cycles
            if km not in used:
                result.append(self._walk(km, used))
        return result

    def _walk(self, first, used):
        path = [first]
        used.add(first)
        node = first[1:]
        while self._is_simple(node):
            nxt = self._out[node][0]
            if nxt in used:
                break
            path.append(nxt)
            used.add(nxt)
            node = nxt[1:]
        return Unitig(path, first[:-1], node)

    def mean_count(self, unitig):
        return sum(self.counts[km] for km in unitig.kmers) / len(unitig.kmers)

    # ----- structures caused by errors -----
    def find_tips(self, max_len):
        """Dead-end unitigs of at most max_len edges that hang off the graph.

        forward tip : starts at a branching node, ends at a sink      (error near a read end)
        backward tip: starts at a source, ends at a merging node      (error near a read start)
        Returns list of (unitig, kind, sibling_edges).
        """
        tips = []
        for u in self.unitigs():
            if len(u) > max_len:
                continue
            if self.outdeg(u.start) >= 2 and self.outdeg(u.end) == 0:
                sib = [e for e in self.out_edges(u.start) if e != u.kmers[0]]
                tips.append((u, "forward", sib))
            elif self.indeg(u.start) == 0 and self.indeg(u.end) >= 2:
                sib = [e for e in self.in_edges(u.end) if e != u.kmers[-1]]
                tips.append((u, "backward", sib))
        return tips

    def best_alternative_path(self, unitig, max_steps):
        """Highest-coverage path from unitig.start to unitig.end that avoids `unitig`.

        Greedy walk: leave `start` by the best-supported other edge, then always
        follow the best-supported out-edge, for at most max_steps edges.
        Returns the list of k-mers, or None if the end node is not reached.
        """
        others = [e for e in self.out_edges(unitig.start) if e != unitig.kmers[0]]
        if not others:
            return None
        edge = max(others, key=lambda e: (self.counts[e], e))
        path, node = [edge], edge[1:]
        while node != unitig.end and len(path) < max_steps:
            outs = self.out_edges(node)
            if not outs:
                return None
            edge = max(outs, key=lambda e: (self.counts[e], e))
            path.append(edge)
            node = edge[1:]
        return path if node == unitig.end else None

    def find_bubbles(self, max_len):
        """Bubble branches: short unitigs that leave a branching node, re-join at a
        merging node, and have a competing path between the same two nodes.

        A substitution error in the middle of a read creates exactly this: an
        error path of k edges parallel to the true path.
        Returns list of (unitig, alternative_path_kmers).
        """
        result = []
        for u in self.unitigs():
            if len(u) <= max_len and self.outdeg(u.start) >= 2 and self.indeg(u.end) >= 2:
                alt = self.best_alternative_path(u, max_len + 1)
                if alt is not None:
                    result.append((u, alt))
        return result

    # ----- summaries -----
    def summary(self, tip_len=None):
        nodes = self.nodes()
        branching = sum(1 for n in nodes if self.indeg(n) > 1 or self.outdeg(n) > 1)
        sources = sum(1 for n in nodes if self.indeg(n) == 0)
        sinks = sum(1 for n in nodes if self.outdeg(n) == 0)
        ut = self.unitigs()
        tl = tip_len if tip_len is not None else 2 * self.k
        return {
            "nodes": len(nodes),
            "edges": self.n_edges(),
            "branching_nodes": branching,
            "sources": sources,
            "sinks": sinks,
            "unitigs": len(ut),
            "tips": len(self.find_tips(tl)),
            "bubble_branches": len(self.find_bubbles(tl)),
            "components": self.n_components(),
        }

    def n_components(self):
        """Weakly connected components (union-find over nodes)."""
        parent = {}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for km in self.counts:
            a, b = km[:-1], km[1:]
            parent.setdefault(a, a)
            parent.setdefault(b, b)
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
        return len({find(x) for x in parent})
