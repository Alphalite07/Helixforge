"""CS & Bioinformatics Algorithm Lab: Aho-Corasick Multi-Pattern Automaton & A* / Dijkstra Grid Pathfinding."""

from __future__ import annotations

import heapq
from collections import deque
from typing import Any


def aho_corasick_search(text: str, patterns: list[str], case_sensitive: bool = False) -> dict[str, Any]:
    """Build Aho-Corasick trie + failure links and match all patterns simultaneously in O(n + z)."""
    src = text if case_sensitive else text.upper()
    pats = [p.strip() if case_sensitive else p.strip().upper() for p in patterns if p.strip()]
    if not src or not pats:
        raise ValueError("Provide search text and at least one non-empty pattern.")

    # Node structure: goto dict, fail int, output list[str]
    nodes: list[dict[str, Any]] = [{"goto": {}, "fail": 0, "out": [], "label": "root"}]

    for pat in pats:
        cur = 0
        for ch in pat:
            if ch not in nodes[cur]["goto"]:
                nodes.append({"goto": {}, "fail": 0, "out": [], "label": ch})
                nodes[cur]["goto"][ch] = len(nodes) - 1
            cur = nodes[cur]["goto"][ch]
        nodes[cur]["out"].append(pat)

    # BFS to compute failure links
    q: deque[int] = deque()
    for ch, nxt in nodes[0]["goto"].items():
        nodes[nxt]["fail"] = 0
        q.append(nxt)

    while q:
        r = q.popleft()
        for ch, u in nodes[r]["goto"].items():
            q.append(u)
            f = nodes[r]["fail"]
            while f != 0 and ch not in nodes[f]["goto"]:
                f = nodes[f]["fail"]
            nodes[u]["fail"] = nodes[f]["goto"].get(ch, 0)
            nodes[u]["out"] = nodes[u]["out"] + nodes[nodes[u]["fail"]]["out"]

    # Scan text
    state = 0
    matches: list[dict[str, Any]] = []
    counts: dict[str, int] = {p: 0 for p in pats}

    for i, ch in enumerate(src):
        while state != 0 and ch not in nodes[state]["goto"]:
            state = nodes[state]["fail"]
        state = nodes[state]["goto"].get(ch, 0)
        for pat in nodes[state]["out"]:
            counts[pat] = counts.get(pat, 0) + 1
            matches.append({
                "pattern": pat,
                "start_1based": i - len(pat) + 2,
                "end_1based": i + 1,
            })

    fail_links = [
        {"node": idx, "char": nd["label"], "fail_to": nd["fail"], "outputs": nd["out"]}
        for idx, nd in enumerate(nodes[:40])
    ]

    return {
        "text_length": len(src),
        "num_states": len(nodes),
        "total_matches": len(matches),
        "pattern_counts": counts,
        "matches": matches[:100],
        "automaton_states": fail_links,
    }


def grid_pathfinding(
    size: int = 16,
    walls: list[list[int]] | None = None,
    start: list[int] | None = None,
    goal: list[int] | None = None,
    algorithm: str = "astar",
) -> dict[str, Any]:
    """Compare A* (Manhattan heuristic) vs Dijkstra shortest path on a 2D grid with obstacles."""
    N = max(6, min(size, 28))
    sr, sc = (start[0], start[1]) if start else (1, 1)
    gr, gc = (goal[0], goal[1]) if goal else (N - 2, N - 2)
    wall_set = {(w[0], w[1]) for w in (walls or []) if (w[0], w[1]) not in ((sr, sc), (gr, gc))}

    def h(r: int, c: int) -> float:
        return abs(r - gr) + abs(c - gc) if algorithm == "astar" else 0.0

    pq: list[tuple[float, float, int, int]] = [(h(sr, sc), 0.0, sr, sc)]
    g_score = {(sr, sc): 0.0}
    parent: dict[tuple[int, int], tuple[int, int]] = {}
    visited_order: list[list[int]] = []
    closed: set[tuple[int, int]] = set()

    found = False
    while pq:
        _, g_cur, r, c = heapq.heappop(pq)
        if (r, c) in closed:
            continue
        closed.add((r, c))
        visited_order.append([r, c])
        if (r, c) == (gr, gc):
            found = True
            break
        for dr, dc in ((-1, 0), (1, 0), (0, -1), (0, 1)):
            nr, nc = r + dr, c + dc
            if 0 <= nr < N and 0 <= nc < N and (nr, nc) not in wall_set:
                ng = g_cur + 1.0
                if ng < g_score.get((nr, nc), 1e18):
                    g_score[(nr, nc)] = ng
                    parent[(nr, nc)] = (r, c)
                    heapq.heappush(pq, (ng + h(nr, nc), ng, nr, nc))

    path: list[list[int]] = []
    if found:
        cur = (gr, gc)
        while cur != (sr, sc):
            path.append([cur[0], cur[1]])
            cur = parent[cur]
        path.append([sr, sc])
        path.reverse()

    return {
        "algorithm": "A* (Manhattan Heuristic)" if algorithm == "astar" else "Dijkstra (Uniform Cost)",
        "grid_size": N,
        "start": [sr, sc],
        "goal": [gr, gc],
        "found": found,
        "path_length": max(0, len(path) - 1),
        "nodes_explored": len(visited_order),
        "visited_order": visited_order,
        "path": path,
    }
