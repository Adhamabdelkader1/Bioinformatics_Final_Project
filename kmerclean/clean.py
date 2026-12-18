"""Transparent graph-cleaning rules and named pipelines.

Every rule only *selects k-mers to remove*; nothing is hidden. `run_pipeline`
returns the cleaned multiplicity table plus a log saying which k-mers each step
removed, so the evaluation code can state exactly which true edges were lost.

Rules
  threshold : remove k-mers with multiplicity < t   (t may be "auto")
  tips      : clip dead-end paths <= tip_len edges whose coverage is clearly lower
              than the competing branch (mean < tip_ratio * best sibling)
  bubbles   : pop a short branch that has a competing path between the same two
              nodes if its mean coverage < bubble_ratio * the competitor's coverage
  structure : tips + bubbles repeated until nothing changes (max_iter)
  extend    : conservative rescue. A threshold also deletes genuine k-mers where
              coverage ramps up at sequence ends or dips in the middle. From every
              dead end of the cleaned graph, re-add a previously removed k-mer only
              if it is the unambiguous continuation (best candidate has at least
              `ext_ratio` times the multiplicity of the runner-up), for at most
              `max_ext` steps. Ambiguous cases are left alone.
"""
from collections import defaultdict

from .graph import DeBruijnGraph
from .kmers import auto_threshold, count_histogram


def threshold_removals(counts, t):
    return {km for km, c in counts.items() if c < t}


def tip_removals(graph, max_len, ratio):
    remove = set()
    for u, _kind, siblings in graph.find_tips(max_len):
        if not siblings:
            continue
        best = max(graph.counts[e] for e in siblings)
        if ratio is None or graph.mean_count(u) < ratio * best:
            remove.update(u.kmers)
    return remove


def bubble_removals(graph, max_len, ratio):
    """Pop the weaker branch of every bubble.

    A branch is removed if its mean multiplicity is < ratio * the mean
    multiplicity of its best competing path. With ratio=None the branch is
    removed whenever it is the worse one (ties broken by sequence order, so two
    equally covered alleles are never both deleted).
    """
    remove = set()
    for u, alt in graph.find_bubbles(max_len):
        mine = graph.mean_count(u)
        theirs = sum(graph.counts[e] for e in alt) / len(alt)
        if ratio is None:
            worse = (mine, u.sequence()) < (theirs, "".join(e[-1] for e in alt))
        else:
            worse = mine < ratio * theirs
        if worse:
            remove.update(u.kmers)
    return remove


def extension_additions(pool, cur, k, max_ext, ratio):
    """k-mers from `pool` (original table) to re-add to `cur` by unambiguous extension."""
    pool_out, pool_in = defaultdict(list), defaultdict(list)
    for km in pool:
        if km not in cur:
            pool_out[km[:-1]].append(km)
            pool_in[km[1:]].append(km)
    g = DeBruijnGraph(cur, k)
    graph_nodes = g.nodes()
    add = {}

    def pick(cands):
        cands = [c for c in cands if c not in add]
        if not cands:
            return None
        cands.sort(key=lambda c: (-pool[c], c))
        if len(cands) > 1 and pool[cands[0]] < ratio * pool[cands[1]]:
            return None
        return cands[0]

    for node in sorted(g.nodes()):
        if g.outdeg(node) == 0:                      # dead end: extend forward
            cur_node = node
            for _ in range(max_ext):
                km = pick(pool_out.get(cur_node, []))
                if km is None:
                    break
                add[km] = pool[km]
                cur_node = km[1:]
                if cur_node in graph_nodes:
                    break                            # re-joined the graph: gap filled
        if g.indeg(node) == 0:                       # dead start: extend backward
            cur_node = node
            for _ in range(max_ext):
                km = pick(pool_in.get(cur_node, []))
                if km is None:
                    break
                add[km] = pool[km]
                cur_node = km[:-1]
                if cur_node in graph_nodes:
                    break
    return add


def run_pipeline(counts, k, steps, max_iter=10):
    """Apply `steps` in order; return (cleaned_counts, log).

    steps: list of (name, params) with name in
           {"threshold","tips","bubbles","structure","extend"}.
    log:   list of dicts {"step", "removed" (set), "added" (set, only `extend`), "detail"}.
    """
    cur = dict(counts)
    log = []
    for name, params in steps:
        params = dict(params or {})
        tip_len = params.get("tip_len", 2 * k)
        bub_len = params.get("bubble_len", 2 * k)
        tip_ratio = params.get("tip_ratio", 0.5)
        bub_ratio = params.get("bubble_ratio", 0.5)
        removed_total, detail = set(), {}

        if name == "threshold":
            t = params.get("t", 2)
            if t == "auto":
                t = auto_threshold(count_histogram(cur))
            removed_total = threshold_removals(cur, t)
            detail["t"] = t
            for km in removed_total:
                del cur[km]
        elif name in ("tips", "bubbles", "structure"):
            iters = 0
            while iters < max_iter:
                iters += 1
                changed = False
                if name in ("tips", "structure"):
                    g = DeBruijnGraph(cur, k)
                    r = tip_removals(g, tip_len, tip_ratio)
                    if r:
                        changed = True
                        removed_total |= r
                        for km in r:
                            del cur[km]
                if name in ("bubbles", "structure"):
                    g = DeBruijnGraph(cur, k)
                    r = bubble_removals(g, bub_len, bub_ratio)
                    if r:
                        changed = True
                        removed_total |= r
                        for km in r:
                            del cur[km]
                if not changed:
                    break
            detail["iterations"] = iters
        elif name == "extend":
            added = extension_additions(counts, cur, k, params.get("max_ext", 4 * k),
                                        params.get("ext_ratio", 2.0))
            cur.update(added)
            detail["added"] = len(added)
            log.append({"step": name, "removed": set(), "added": set(added), "detail": detail})
            continue
        else:
            raise ValueError(f"unknown step: {name}")
        log.append({"step": name, "removed": removed_total, "added": set(), "detail": detail})
    return cur, log


# Named pipelines used in the experiments (all rules are explicit and documented).
PIPELINES = {
    "none":    [],
    "thr2":    [("threshold", {"t": 2})],
    "thr5":    [("threshold", {"t": 5})],
    "auto":    [("threshold", {"t": "auto"})],
    "tb":      [("structure", {})],
    "auto_tb": [("threshold", {"t": "auto"}), ("structure", {})],
    "full":    [("threshold", {"t": "auto"}), ("structure", {}), ("extend", {})],
}
