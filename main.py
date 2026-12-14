#!/usr/bin/env python3
"""Minimum Vertex Cover: Fast Exact Graph Kernel.

Exact minimum vertex cover for graphs up to 40 vertices, as a
batch. Branch and bound on bitmasks: pick the busiest vertex,
either take it, or leave it and take all of its neighbours.
A greedy maximal matching gives the lower bound that prunes.
"""

import glob
import os
import sys

# int.bit_count is the fast path on Python 3.10+; keep a
# fallback so the solver still runs on older interpreters.
if hasattr(int, "bit_count"):
    def popcount(value):
        return value.bit_count()
else:
    def popcount(value):
        return bin(value).count("1")


def greedy_upper(adj, alive):
    """A quick valid cover, so the search starts with a ceiling."""
    cover = 0
    rest = alive
    while rest:
        # Take the vertex covering the most remaining edges.
        best_v, best_deg = -1, 0
        scan = rest
        while scan:
            low = scan & -scan
            v = low.bit_length() - 1
            scan ^= low
            deg = popcount(adj[v] & rest)
            if deg > best_deg:
                best_v, best_deg = v, deg
        if best_deg == 0:
            break
        cover += 1
        rest &= ~(1 << best_v)
    return cover


def matching_lower(adj, alive):
    """Size of a greedy maximal matching: a floor for any cover."""
    used = 0
    bound = 0
    scan = alive
    while scan:
        low = scan & -scan
        v = low.bit_length() - 1
        scan ^= low
        if used >> v & 1:
            continue
        partners = adj[v] & alive & ~used
        if partners:
            u = (partners & -partners).bit_length() - 1
            used |= (1 << v) | (1 << u)
            bound += 1
    return bound


def minimum_cover(n, edges):
    """Exact optimum via branch and bound over alive bitmasks."""
    adj = [0] * n
    for u, v in edges:
        if u != v:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    full = (1 << n) - 1
    best = [greedy_upper(adj, full)]

    def search(alive, taken):
        if taken >= best[0]:
            return
        if taken + matching_lower(adj, alive) >= best[0]:
            return
        # Busiest remaining vertex is the branch point.
        branch_v, branch_deg = -1, 0
        scan = alive
        while scan:
            low = scan & -scan
            v = low.bit_length() - 1
            scan ^= low
            deg = popcount(adj[v] & alive)
            if deg > branch_deg:
                branch_v, branch_deg = v, deg
        if branch_deg == 0:
            best[0] = taken
            return
        neighbours = adj[branch_v] & alive
        if branch_deg <= 2:
            # Leaving a low-degree vertex is cheap: try it first.
            search(alive & ~(1 << branch_v) & ~neighbours,
                   taken + branch_deg)
            search(alive & ~(1 << branch_v), taken + 1)
        else:
            search(alive & ~(1 << branch_v), taken + 1)
            search(alive & ~(1 << branch_v) & ~neighbours,
                   taken + branch_deg)

    search(full, 0)
    return best[0]


def solve(text):
    """Parse T graphs, each 'N M' then M edge lines."""
    numbers = list(map(int, text.split()))
    if not numbers:
        return ""
    pos = 1
    answers = []
    for _ in range(numbers[0]):
        n, m = numbers[pos], numbers[pos + 1]
        pos += 2
        edges = []
        for _ in range(m):
            edges.append((numbers[pos], numbers[pos + 1]))
            pos += 2
        answers.append(str(minimum_cover(n, edges)))
    return "\n".join(answers) + "\n"


def main():
    """Harness files /input/*.in -> /output/*.out, else stdio."""
    inputs = sorted(glob.glob("/input/*.in"))
    if inputs:
        os.makedirs("/output", exist_ok=True)
        for path in inputs:
            with open(path, encoding="utf-8") as handle:
                result = solve(handle.read())
            name = os.path.basename(path)[:-3] + ".out"
            with open("/output/" + name, "w", encoding="utf-8") as out:
                out.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.read()))


if __name__ == "__main__":
    main()
