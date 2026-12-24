"""Turn a set of pairwise conflicts into a delivery schedule.

"Stage the edits" is the standard advice and it is useless without a schedule.
The interference graph makes it concrete: guides are vertices, blocking
interactions are edges, and a valid schedule is a proper vertex colouring.
The fewest stages you can get away with is the chromatic number.

Edit sets are small (n is rarely above 20), so we solve it exactly by trying
k = 1, 2, 3, ... with backtracking, and report the method used. For larger
sets we fall back to DSATUR and say so, because a greedy answer is an upper
bound and should not be presented as a minimum.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, Optional

EXACT_LIMIT = 18


@dataclass
class StagingPlan:
    stages: list[list[str]]
    method: str
    exact: bool
    resolved: list[str] = field(default_factory=list)
    remaining: list[str] = field(default_factory=list)
    singletons: list[str] = field(default_factory=list)

    @property
    def n_stages(self) -> int:
        return len(self.stages)

    def stage_of(self, gid: str) -> int:
        for i, s in enumerate(self.stages, start=1):
            if gid in s:
                return i
        return 0

    def to_dict(self) -> dict:
        return {
            "stages": {str(i): s for i, s in enumerate(self.stages, start=1)},
            "n_stages": self.n_stages,
            "method": self.method,
            "minimal": self.exact,
            "conflicts_resolved": self.resolved,
            "conflicts_remaining": self.remaining,
        }


def _adjacency(nodes: list[str],
               edges: Iterable[tuple[str, str]]) -> dict[str, set[str]]:
    adj: dict[str, set[str]] = {n: set() for n in nodes}
    for a, b in edges:
        if a == b or a not in adj or b not in adj:
            continue
        adj[a].add(b)
        adj[b].add(a)
    return adj


def _colour_exact(nodes: list[str], adj: dict[str, set[str]],
                  k: int) -> Optional[dict[str, int]]:
    """Backtracking k-colouring. Most-constrained-first ordering."""
    order = sorted(nodes, key=lambda n: -len(adj[n]))
    assign: dict[str, int] = {}

    def bt(i: int) -> bool:
        if i == len(order):
            return True
        node = order[i]
        used = {assign[m] for m in adj[node] if m in assign}
        # symmetry breaking: never open stage c+1 before stage c is used
        ceiling = min(k, max(assign.values(), default=-1) + 2)
        for colour in range(ceiling):
            if colour in used:
                continue
            assign[node] = colour
            if bt(i + 1):
                return True
            del assign[node]
        return False

    return assign if bt(0) else None


def _dsatur(nodes: list[str], adj: dict[str, set[str]]) -> dict[str, int]:
    assign: dict[str, int] = {}
    remaining = set(nodes)
    while remaining:
        node = max(
            remaining,
            key=lambda n: (len({assign[m] for m in adj[n] if m in assign}),
                           len(adj[n]), n),
        )
        used = {assign[m] for m in adj[node] if m in assign}
        colour = 0
        while colour in used:
            colour += 1
        assign[node] = colour
        remaining.discard(node)
    return assign


def plan(nodes: list[str], edges: list[tuple[str, str]],
         labels: Optional[dict[tuple[str, str], str]] = None) -> StagingPlan:
    nodes = list(dict.fromkeys(nodes))
    adj = _adjacency(nodes, edges)
    isolated = [n for n in nodes if not adj[n]]

    if not any(adj.values()):
        return StagingPlan(
            stages=[nodes], method="no blocking conflicts; one stage suffices",
            exact=True, singletons=isolated,
        )

    if len(nodes) <= EXACT_LIMIT:
        for k in range(1, len(nodes) + 1):
            assign = _colour_exact(nodes, adj, k)
            if assign is not None:
                method = (f"exact minimum vertex colouring by backtracking "
                          f"(n={len(nodes)}, k={k})")
                exact = True
                break
        else:  # pragma: no cover - unreachable, k=n always colours
            assign, method, exact = _dsatur(nodes, adj), "DSATUR fallback", False
    else:
        assign = _dsatur(nodes, adj)
        method = (f"DSATUR greedy colouring (n={len(nodes)} exceeds the exact "
                  f"solver's limit of {EXACT_LIMIT}); stage count is an upper "
                  "bound, not a proven minimum")
        exact = False

    k = max(assign.values()) + 1
    stages: list[list[str]] = [[] for _ in range(k)]
    for node in nodes:
        stages[assign[node]].append(node)
    for s in stages:
        s.sort()

    resolved = []
    remaining = []
    for a, b in edges:
        if a not in assign or b not in assign:
            continue
        label = (labels or {}).get((a, b)) or (labels or {}).get((b, a)) or f"{a}-{b}"
        (resolved if assign[a] != assign[b] else remaining).append(label)

    return StagingPlan(stages=stages, method=method, exact=exact,
                       resolved=sorted(set(resolved)),
                       remaining=sorted(set(remaining)),
                       singletons=isolated)
