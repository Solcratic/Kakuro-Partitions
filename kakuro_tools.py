"""
kakuro_tools.py -- companion to kakuro_explorer.html

Kakuro answers: k distinct digits from 1..N that sum to n.
  * P_k(n) table and the q-binomial check
  * transfer graph T_k(n): answers joined by one move e_i - e_j
  * the level-graph check: T_k(n) edges == pairs sharing an upper cover
    == pairs sharing a lower cover, in L(k, N-k)
  * connectivity and planarity of every T_k(n)  (planarity needs networkx)
  * V, E, F table for k = 3
  * optional pictures of T_k(n), drawn the notebook way (needs matplotlib)
  * the "lemon" M(N): all subsets of {1..N} at once, graded by sum
    (covers: raise one digit by 1, or add a new digit 1), its level sizes,
    and connectivity / planarity of its level graphs

Usage (Windows: open a terminal in this folder):
    python kakuro_tools.py                      # all checks for N = 9, CSV files written
    python kakuro_tools.py --N 10               # same for digits 1..10
    python kakuro_tools.py --draw 3 13          # picture of T_3(13) -> T_3_13_N9.png
    python kakuro_tools.py --draw 4 20          # picture of T_4(20)
    python kakuro_tools.py --lemon              # checks for M(9), the stacked "lemon"
    python kakuro_tools.py --lemon --N 8        # same for M(8)
Optional packages:  pip install networkx matplotlib
"""
from __future__ import annotations

import argparse
import csv
import math
from itertools import combinations

try:
    import networkx as nx
except ImportError:  # planarity test and spring layout need it
    nx = None


# ---------------------------------------------------------------- basics
def k_sets(N: int, k: int, n: int | None = None) -> list[tuple[int, ...]]:
    """All k-subsets of {1..N} in increasing order, optionally with sum n."""
    out = list(combinations(range(1, N + 1), k))
    return out if n is None else [t for t in out if sum(t) == n]


def is_valid(t, N: int) -> bool:
    return all(1 <= x <= N for x in t) and all(t[i] < t[i + 1] for i in range(len(t) - 1))


def m_k(k: int) -> int:
    return k * (k + 1) // 2


def M_k(N: int, k: int) -> int:
    return k * (2 * N + 1 - k) // 2


def phi(t) -> tuple[int, ...]:
    """Subtract the staircase 1..k and list largest first: a partition in the k x (N-k) box."""
    return tuple(x - (i + 1) for i, x in enumerate(t))[::-1]


def ups(t, N):
    """Covers above t: raise one digit by 1."""
    for i in range(len(t)):
        u = list(t)
        u[i] += 1
        if is_valid(u, N):
            yield tuple(u)


def downs(t, N):
    """Covers below t: lower one digit by 1."""
    for i in range(len(t)):
        u = list(t)
        u[i] -= 1
        if is_valid(u, N):
            yield tuple(u)


# ---------------------------------------------------------------- counting
def P_table(N: int) -> list[list[int]]:
    top = N * (N + 1) // 2
    P = [[0] * (top + 1) for _ in range(N + 1)]
    for k in range(N + 1):
        for t in combinations(range(1, N + 1), k):
            P[k][sum(t)] += 1
    return P


def q_binomial(N: int, k: int) -> list[int]:
    """Coefficients of [N choose k]_q, via the q-Pascal rule."""
    from functools import lru_cache

    @lru_cache(None)
    def qb(a, b):
        if b < 0 or b > a:
            return (0,)
        if b == 0 or b == a:
            return (1,)
        # [a,b] = [a-1,b-1] + q^b [a-1,b]
        x, y = list(qb(a - 1, b - 1)), [0] * b + list(qb(a - 1, b))
        L = max(len(x), len(y))
        x += [0] * (L - len(x))
        y += [0] * (L - len(y))
        return tuple(p + q for p, q in zip(x, y))

    return list(qb(N, k))


# ---------------------------------------------------------------- graphs
def transfer_edges(N: int, k: int, n: int):
    """Edges of T_k(n): (A, B, move) with B = A + e_i - e_j, A < B lexicographically."""
    V = k_sets(N, k, n)
    S = set(V)
    E = []
    for a in V:
        for i in range(k):
            for j in range(k):
                if i == j:
                    continue
                b = list(a)
                b[i] += 1
                b[j] -= 1
                b = tuple(b)
                if b in S and a < b:
                    move = tuple(1 if q == i else -1 if q == j else 0 for q in range(k))
                    E.append((a, b, move))
    return V, E


def level_graph_edges(N: int, k: int, n: int, direction: str = "up"):
    """Pairs at sum n that share a cover above (direction='up') or below ('down')."""
    V = k_sets(N, k, n)
    f = ups if direction == "up" else downs
    nb = {t: set(f(t, N)) for t in V}
    return {(a, b) for a, b in combinations(V, 2) if nb[a] & nb[b]}


def components(V, E) -> int:
    parent = {v: v for v in V}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b, *_ in E:
        parent[find(a)] = find(b)
    return len({find(v) for v in V})


def is_planar(V, E):
    if nx is None:
        return None
    G = nx.Graph()
    G.add_nodes_from(V)
    G.add_edges_from((a, b) for a, b, *_ in E)
    return nx.check_planarity(G)[0]


# ---------------------------------------------------------------- report
def run_checks(N: int, write_csv: bool = True) -> None:
    P = P_table(N)
    print(f"=== Digits 1..{N} ===")

    # 1. q-binomial check
    ok = all(
        P[k][m_k(k): M_k(N, k) + 1] == q_binomial(N, k) for k in range(N + 1)
    )
    print(f"P_k(n) row = coefficients of [N choose k]_q for every k: {ok}")

    # 2. level-graph theorem, connectivity, planarity
    rows = []
    mismatch, disconnected, nonplanar = [], [], []
    for k in range(1, N):
        for n in range(m_k(k), M_k(N, k) + 1):
            V, E = transfer_edges(N, k, n)
            Eset = {(a, b) for a, b, _ in E}
            if Eset != level_graph_edges(N, k, n, "up") or Eset != level_graph_edges(N, k, n, "down"):
                mismatch.append((k, n))
            c = components(V, E)
            if c > 1:
                disconnected.append((k, n))
            pl = is_planar(V, E)
            if pl is False:
                nonplanar.append((k, n))
            F = len(E) - len(V) + 1 + c if pl else ""
            rows.append([k, n, n - m_k(k), len(V), len(E), c, "" if pl is None else pl, F])

    print(f"Transfer edges == shared upper cover == shared lower cover: "
          f"{'all match' if not mismatch else 'MISMATCH at ' + str(mismatch)}")
    print(f"Disconnected T_k(n): {disconnected or 'none'}")
    if nx is None:
        print("Planarity: skipped (pip install networkx)")
    else:
        print(f"Non-planar T_k(n): {nonplanar or 'none'}"
              + (f"   (as ranks in L(k,{N}-k): {[(k, n - m_k(k)) for k, n in nonplanar]})" if nonplanar else ""))

    # 3. Sperner bound per k
    print("Largest level per k (Sperner bound):",
          ", ".join(f"k={k}: {max(P[k])}" for k in range(N + 1)))

    # 4. V, E, F for k = 3
    if N >= 3:
        print("T_3(n):  n  V  E  F")
        for r in rows:
            if r[0] == 3:
                print(f"        {r[1]:>2} {r[3]:>2} {r[4]:>2} {r[7]!s:>2}")

    if write_csv:
        with open(f"P_table_N{N}.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["k\\n"] + list(range(len(P[0]))))
            for k, row in enumerate(P):
                w.writerow([k] + row)
        with open(f"transfer_graphs_N{N}.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["k", "n", "rank", "V", "E", "components", "planar", "F"])
            w.writerows(rows)
        print(f"Wrote P_table_N{N}.csv and transfer_graphs_N{N}.csv")


# ---------------------------------------------------------------- the lemon M(N)
def all_sets(N: int):
    for m in range(1 << N):
        yield tuple(d for d in range(1, N + 1) if m >> (d - 1) & 1)


def m_ups(t, N):
    """Covers above t in M(N): raise one digit by 1, or add a new digit 1."""
    s = set(t)
    out = [tuple(sorted(s - {d} | {d + 1})) for d in t if d + 1 <= N and d + 1 not in s]
    if 1 not in s:
        out.append(tuple(sorted(s | {1})))
    return out


def m_downs(t, N):
    """Covers below t in M(N): lower one digit by 1, or delete the digit 1."""
    s = set(t)
    out = []
    for d in t:
        if d == 1:
            out.append(tuple(sorted(s - {1})))
        elif d - 1 not in s:
            out.append(tuple(sorted(s - {d} | {d - 1})))
    return out


def lemon_level_graph(N: int, n: int):
    """Level n of M(N): all subsets with sum n (any k), joined when they share a cover above."""
    V = [t for t in all_sets(N) if sum(t) == n]
    U = {t: set(m_ups(t, N)) for t in V}
    E = [(a, b, None) for a, b in combinations(V, 2) if U[a] & U[b]]
    return V, E


def run_lemon(N: int, write_csv: bool = True) -> None:
    print(f"=== The lemon M({N}): all subsets of 1..{N}, graded by sum ===")
    # level sizes vs prod (1+q^i)
    poly = [1]
    for i in range(1, N + 1):
        new = poly + [0] * i
        for j, c in enumerate(poly):
            new[j + i] += c
        poly = new
    sizes = [0] * (N * (N + 1) // 2 + 1)
    for t in all_sets(N):
        sizes[sum(t)] += 1
    print(f"Level sizes = coefficients of (1+q)(1+q^2)...(1+q^{N}): {sizes == poly}")
    print(f"Level sizes: {sizes}  (largest {max(sizes)})")
    rows, mismatch, disc, nonpl = [], [], [], []
    for n in range(len(sizes)):
        V, E = lemon_level_graph(N, n)
        D = {t: set(m_downs(t, N)) for t in V}
        Ed = {(a, b) for a, b in combinations(V, 2) if D[a] & D[b]}
        if {(a, b) for a, b, _ in E} != Ed:
            mismatch.append(n)
        cross = sum(1 for a, b, _ in E if len(a) != len(b))
        c = components(V, E)
        if c > 1:
            disc.append(n)
        pl = is_planar(V, E)
        if pl is False:
            nonpl.append(n)
        rows.append([n, len(V), len(E), cross, c, "" if pl is None else pl])
    print(f"Sharing a cover above == sharing a cover below: {'all match' if not mismatch else mismatch}")
    print(f"Disconnected level graphs: {disc or 'none'}")
    if nx is not None:
        print(f"Non-planar level graphs (by sum n): {nonpl or 'none'}")
    if write_csv:
        with open(f"lemon_M{N}.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["n", "V", "E", "edges_between_different_k", "components", "planar"])
            w.writerows(rows)
        print(f"Wrote lemon_M{N}.csv")


# ---------------------------------------------------------------- drawing
def draw(N: int, k: int, n: int, show_moves: bool = True, show_lattice: bool = True) -> str:
    import matplotlib.pyplot as plt

    V, E = transfer_edges(N, k, n)
    if not V:
        raise SystemExit(f"No answers: k={k}, n={n} needs {m_k(k)} <= n <= {M_k(N, k)}")

    ang = [math.pi / 2 + 2 * math.pi * i / max(k, 1) for i in range(k)]

    def proj(t):
        return (sum(v * math.cos(a) for v, a in zip(t, ang)),
                sum(v * math.sin(a) for v, a in zip(t, ang)))

    if k == 3:
        pos = {t: proj(t) for t in V}
    elif k <= 2:
        pos = {t: (0.0, -i) for i, t in enumerate(V)}
    else:
        if nx is None:
            raise SystemExit("k >= 4 needs networkx for the layout: pip install networkx")
        G = nx.Graph()
        G.add_nodes_from(V)
        G.add_edges_from((a, b) for a, b, _ in E)
        pos = nx.spring_layout(G, seed=1, pos={t: proj(t) for t in V}, iterations=300)
        s = 1.6 * math.sqrt(len(V))  # spring_layout fits in [-1,1]; spread it for readable labels
        pos = {t: (x * s, y * s) for t, (x, y) in pos.items()}

    xs, ys = [p[0] for p in pos.values()], [p[1] for p in pos.values()]
    span = max(max(xs) - min(xs), max(ys) - min(ys), 1.0)
    pad = 0.6 + 0.12 * span
    box = (min(xs) - pad, max(xs) + pad, min(ys) - pad, max(ys) + pad)
    inside = lambda q: box[0] <= q[0] <= box[1] and box[2] <= q[1] <= box[3]
    fig, ax = plt.subplots(figsize=(max(4, 1.3 * (box[1] - box[0])), max(3, 1.3 * (box[3] - box[2]))))
    if k == 3 and show_lattice:  # the grey triangular lattice of all triples summing to n, near the graph
        pts = [(a, b, n - a - b) for a in range(1, N + 1) for b in range(1, N + 1)
               if 1 <= n - a - b <= N and inside(proj((a, b, n - a - b)))]
        S = set(pts)
        for t in pts:
            for i, j in [(0, 1), (1, 2), (0, 2)]:
                u = list(t); u[i] += 1; u[j] -= 1
                if tuple(u) in S:
                    (x1, y1), (x2, y2) = proj(t), proj(u)
                    ax.plot([x1, x2], [y1, y2], color="0.88", lw=0.8, zorder=0)
        ax.scatter(*zip(*[proj(t) for t in pts]), s=6, color="0.75", zorder=1)
    for a, b, mv in E:
        (x1, y1), (x2, y2) = pos[a], pos[b]
        ax.plot([x1, x2], [y1, y2], color="#185FA5", lw=2, zorder=2)
        if show_moves:
            ax.text((x1 + x2) / 2, (y1 + y2) / 2, str(mv).replace(" ", ""), fontsize=7,
                    ha="center", va="center", color="0.35", zorder=3,
                    bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))
    for t in V:
        x, y = pos[t]
        ax.text(x, y, "(" + ",".join(map(str, t)) + ")", ha="center", va="center", fontsize=9, zorder=4,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#185FA5", lw=1.4))
    c = components(V, E)
    pl = is_planar(V, E)
    title = f"T_{k}({n}), digits 1..{N}:  V={len(V)}, E={len(E)}"
    if pl:
        title += f", F={len(E) - len(V) + 1 + c}"
    elif pl is False:
        title += ", not planar"
    ax.set_title(title)
    ax.set_xlim(box[0], box[1])
    ax.set_ylim(box[2], box[3])
    ax.set_aspect("equal")
    ax.axis("off")
    out = f"T_{k}_{n}_N{N}.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(f"Saved {out}")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Kakuro partitions: tables, checks and pictures.")
    ap.add_argument("--N", type=int, default=9, help="largest digit (default 9)")
    ap.add_argument("--draw", nargs=2, type=int, metavar=("K", "n"), help="draw T_K(n) to a PNG")
    ap.add_argument("--no-moves", action="store_true", help="hide move labels on edges")
    ap.add_argument("--no-csv", action="store_true", help="don't write CSV files")
    ap.add_argument("--lemon", action="store_true", help="checks for M(N), all k stacked")
    args = ap.parse_args()
    if args.lemon:
        run_lemon(args.N, write_csv=not args.no_csv)
    elif args.draw:
        draw(args.N, args.draw[0], args.draw[1], show_moves=not args.no_moves)
    else:
        run_checks(args.N, write_csv=not args.no_csv)
