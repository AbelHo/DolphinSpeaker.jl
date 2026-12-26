"""Exact feasible class counts for time-disjoint fragments and one-use marks.

First construct feasible subsets inside each family. Then combine families sharing marks.
Every plan is downward-closed, so supersets safely dominate subsets. Finally convolve
the nondominated class-count frontiers of independent components.
"""

from collections import defaultdict
import numpy as np

from graph import REF, KIND, counts

MINIMUM = (793, 228)


def maximal(states):
    """Retain inclusion-maximal reference sets, with one explicit schedule each."""
    if len(states) < 2:
        return states
    answer = {}
    for key in sorted(states, key=lambda k: (-len(k), tuple(sorted(k)))):
        if not any(key <= v for v in answer):
            answer[key] = states[key]
    return answer


def per_parent(entries):
    # Entries are (start, end, reference, index). An assignment may reuse a parent
    # later in the call, but never at two overlapping times, even on different bands.
    allrefs = {s[2] for s in entries}
    if len(allrefs) == 1:
        a, b, r, k = entries[0]
        return {frozenset([r]): {r: k}}
    finish = {frozenset(): (-1, {})}
    for a, b, r, k in sorted(entries):
        for use, (last, plan) in list(finish.items()):
            if a < last or r in use:
                continue
            new = use | {r}
            if new not in finish or b < finish[new][0]:
                finish[new] = (b, plan | {r: k})
        if len(finish) > 1 and frozenset(allrefs) in finish:
            break
    return maximal({k: v[1] for k, v in finish.items()})


def frontier(rows):
    """Descending chirp count, keeping each new highest trill count."""
    best = -1
    out = {}
    for key in sorted(rows, reverse=True):
        if key[1] > best:
            out[key] = rows[key]
            best = key[1]
    return out


def components(parents):
    """Join parents through shared references, including singleton possibilities."""
    options = {}
    index = defaultdict(list)
    for p, rows in parents.items():
        options[p] = per_parent(rows)
        for ref in sorted({e[2] for e in rows}):
            index[ref].append(p)
    remaining = set(options)
    # Iterating in fixed incoming order avoids quadratic min(remaining) and gives stable witnesses.
    for first in options:
        if first not in remaining:
            continue
        remaining.remove(first)
        stack = [first]
        group = []
        while stack:
            p = stack.pop()
            group.append(p)
            for r in sorted({e[2] for e in parents[p]}):
                for j in index[r]:
                    if j in remaining:
                        remaining.remove(j)
                        stack.append(j)
        states = {frozenset(): {}}
        for p in sorted(group):
            # Retain the first witness on any shared reference and discard its duplicate.
            combined = {}
            for pset, proposal in options[p].items():
                for seen, plan in states.items():
                    combined.setdefault(pset | seen, proposal | plan)
            states = maximal(combined)
        yield states


def solution(blocks, kind=KIND):
    fixed = {}
    variable = []
    possible = set()
    for options in blocks:
        outputs = {}
        for refs, plan in options.items():
            trills = sum(int(kind[r]) for r in refs)
            outputs.setdefault((len(refs) - trills, trills), plan)
            possible.update(refs)
        outputs = frontier(outputs)
        if len(outputs) == 1:
            fixed.update(next(iter(outputs.values())))
        else:
            variable.append(outputs)
    trill = sum(int(kind[x]) for x in fixed)
    costs = {(len(fixed) - trill, trill): fixed}
    for group in variable:
        new = {}
        for (c, t), plan in costs.items():
            for (k, v), row in group.items():
                new.setdefault((c + k, t + v), plan | row)
        costs = frontier(new)
    return costs, possible


def optimize(edges, owner, eligible, threshold=0.3, min_centers=0, min_fraction=0, whole=None):
    row = edges["line"]
    valid = (
        eligible[row]
        & (edges["time_iou"] >= threshold)
        & (edges["observed"] >= min_centers)
        & (edges["fraction"] >= min_fraction)
    )
    if whole is not None:
        valid &= whole[edges["piece"]]
    accepted = np.flatnonzero(valid)
    # Stable, observed, high-time-overlap witnesses for unconstrained singletons.
    order = np.lexsort(
        (-edges["band_iou"][accepted], -edges["time_iou"][accepted], -edges["fraction"][accepted])
    )
    parents = defaultdict(list)
    for k in accepted[order]:
        p = int(owner[row[k]])
        assert p >= 0
        parents[p].append((int(edges["start"][k]), int(edges["end"][k]), int(edges["ref"][k]), int(k)))
    costs, available = solution(components(parents))
    assert available == set(edges["ref"][valid])

    def constrained(n):
        return max((t for c, t in costs if c >= n), default=-1)

    any_mask = np.zeros(len(REF), bool)
    any_mask[list(available)] = True
    ac, at = counts(any_mask)
    cgoal, tgoal = MINIMUM
    key = max(costs, key=lambda key: (min(key[0] / cgoal, key[1] / tgoal), sum(key), key[0]))
    best = costs[key]
    chosen = np.full(len(REF), -1, np.int32)
    for ref, k in best.items():
        chosen[ref] = k
    assert counts(chosen >= 0) == list(key)
    info = dict(
        any_chirp=ac,
        any_trill=at,
        chirp_max=max(c for c, t in costs),
        trill_max=max(t for c, t in costs),
        total_max=max(c + t for c, t in costs),
        trill_if_751=constrained(751),
        trill_if_793=constrained(793),
        selected_chirp=key[0],
        selected_trill=key[1],
        gate=int(constrained(793) >= 228),
        edges=int(len(accepted)),
        families_with_edges=len(parents),
    )
    return info, chosen, any_mask, sorted(costs)
