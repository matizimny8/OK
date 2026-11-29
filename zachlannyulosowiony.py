import multiprocessing as mp
import os, random, signal, subprocess, sys
from collections import deque
from typing import Dict, List, Set, Tuple

GENG_BIN, SITO_CMD = "nauty-geng", ["./sito5", "10000"]
BATCH_SIZE, GENG_CHUNK = 24000, 25000
RCL_SAMPLES, STAGNATION_LIMIT = 25, 80

_LIB: Dict[int, Dict[int, List[str]]] = {}
_RECIPES: List[Tuple[int, int, int, int, int]] = []
_WEIGHTS: List[float] = []


def _init_worker(lib, recipes, weights) -> None:
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    global _LIB, _RECIPES, _WEIGHTS
    _LIB, _RECIPES, _WEIGHTS = lib, recipes, weights


def g6_to_adj(g6: str) -> Tuple[int, List[List[int]]]:
    n = ord(g6[0]) - 63
    bits = "".join(format(ord(ch) - 63, "06b") for ch in g6[1:])
    adj = [[0] * n for _ in range(n)]
    idx = 0
    for i in range(1, n):
        for j in range(i):
            if bits[idx] == "1":
                adj[i][j] = adj[j][i] = 1
            idx += 1
    return n, adj


def adj_to_g6(n: int, adj: List[List[int]]) -> str:
    bits = [str(adj[i][j]) for i in range(1, n) for j in range(i)]
    bits.extend(["0"] * ((6 - len(bits) % 6) % 6))
    bit_str = "".join(bits)
    return chr(n + 63) + "".join(
        chr(int(bit_str[i : i + 6], 2) + 63) for i in range(0, len(bit_str), 6)
    )


def complement_g6(g6: str) -> str:
    n, adj = g6_to_adj(g6)
    comp = [[1 - adj[i][j] if i != j else 0 for j in range(n)] for i in range(n)]
    return adj_to_g6(n, comp)


def edge_count(adj: List[List[int]]) -> int:
    return sum(sum(row) for row in adj) // 2


def is_connected(n: int, adj: List[List[int]]) -> bool:
    visited = [False] * n
    visited[0] = True
    q = deque([0])
    count = 1
    while q:
        u = q.popleft()
        for v, connected in enumerate(adj[u]):
            if connected and not visited[v]:
                visited[v] = True
                count += 1
                q.append(v)
    return count == n


def run_sito(g6_list: List[str]) -> List[str]:
    if not g6_list:
        return []
    res = subprocess.run(SITO_CMD, input="\n".join(g6_list) + "\n", text=True, capture_output=True)
    return [line.strip() for line in res.stdout.splitlines() if line.strip()]


def scan_geng(args: List[str]) -> List[str]:
    proc = subprocess.Popen([GENG_BIN] + args, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    hits, chunk = [], []
    if proc.stdout:
        for line in proc.stdout:
            if g6 := line.strip():
                chunk.append(g6)
                if len(chunk) >= GENG_CHUNK:
                    hits.extend(run_sito(chunk))
                    chunk.clear()
    hits.extend(run_sito(chunk))
    proc.terminate()
    proc.wait()
    return hits


def disjoint_union_g6(g1: str, g2: str) -> str:
    n1, a1 = g6_to_adj(g1)
    n2, a2 = g6_to_adj(g2)
    adj = [row + [0] * n2 for row in a1] + [[0] * n1 + row for row in a2]
    return adj_to_g6(n1 + n2, adj)


def build_regular_library(target_n: int, target_k: int) -> Dict[int, Dict[int, List[str]]]:
    """Błyskawicznie buduje katalog regularnych grafów całkowitych (1..target_n-1)."""
    lib: Dict[int, Dict[int, Set[str]]] = {m: {0: {"@"}} if m == 1 else {} for m in range(1, target_n)}
    print(f"[*] Budowanie katalogu regularnych grafów całkowitych (1..{target_n - 1})...")

    # 1. Rozmiary 2..9: geng tylko do połowy stopni + natychmiastowe dopełnienia (0.5 sekundy)
    for m in range(2, min(9, target_n)):
        max_e = m * (m - 1) // 2
        for d in range(0, m // 2 + 1):
            if (m * d) % 2 != 0:
                continue
            k = (m * d) // 2
            for h in scan_geng([f"-d{d}", f"-D{d}", str(m), f"{k}:{k}"]):
                lib[m].setdefault(k, set()).add(h)
                lib[m].setdefault(max_e - k, set()).add(complement_g6(h))

    # 2. Rozmiary 10..(target_n - 1): składane w pamięci z mniejszych (sumy rozłączne + dopełnienia)
    for m in range(9, target_n):
        max_e = m * (m - 1) // 2
        empty_g6 = adj_to_g6(m, [[0] * m for _ in range(m)])
        lib[m].setdefault(0, set()).add(empty_g6)
        lib[m].setdefault(max_e, set()).add(complement_g6(empty_g6))

        for a in range(1, m // 2 + 1):
            b = m - a
            for ka, la in lib[a].items():
                if (2 * ka) % a != 0:
                    continue
                deg_a = (2 * ka) // a
                kb = (b * deg_a) // 2
                if (b * deg_a) % 2 == 0 and kb in lib[b]:
                    for ga in list(la)[:8]:
                        for gb in list(lib[b][kb])[:8]:
                            u_g6 = disjoint_union_g6(ga, gb)
                            lib[m].setdefault(ka + kb, set()).add(u_g6)
                            lib[m].setdefault(max_e - (ka + kb), set()).add(complement_g6(u_g6))

    total_blocks = sum(len(v) for km in lib.values() for v in km.values())
    print(f"[+] Katalog gotowy ({total_blocks} regularnych grafów całkowitych).")
    return {m: {k: list(s) for k, s in km.items() if s} for m, km in lib.items()}


def find_recipes(target_n: int, target_k: int, lib: Dict[int, Dict[int, List[str]]]):
    recipes, weights = [], []
    for n1 in range(1, target_n // 2 + 1):
        n2 = target_n - n1
        for k1 in lib.get(n1, {}):
            for k2 in lib.get(n2, {}):
                kc = target_k - k1 - k2
                if 0 <= kc <= n1 * n2 and kc % n1 == 0 and kc % n2 == 0:
                    recipes.append((n1, k1, n2, k2, kc))
                    weights.append(10.0 if kc == n1 * n2 else 3.0)
    return recipes, weights


def glue_adj(g1: str, g2: str, k_cross: int) -> Tuple[int, int, List[List[int]]]:
    n1, a1 = g6_to_adj(g1)
    n2, a2 = g6_to_adj(g2)
    n = n1 + n2
    adj = [row + [0] * n2 for row in a1] + [[0] * n1 + row for row in a2]
    bd1, bd2 = [0] * n1, [0] * n2
    for _ in range(k_cross):
        u = min(range(n1), key=lambda x: (bd1[x], random.random()))
        vs = [v for v in range(n2) if adj[u][n1 + v] == 0]
        if not vs:
            break
        v = min(vs, key=lambda y: (bd2[y], random.random()))
        adj[u][n1 + v] = adj[n1 + v][u] = 1
        bd1[u] += 1
        bd2[v] += 1
    return n, n1, adj


def symmetry_energy(adj: List[List[int]], groups: List[List[Tuple[int, int]]]) -> float:
    energy = 0.0
    for pairs in groups:
        sa = sa2 = ca = sn = sn2 = cn = 0
        for u, v in pairs:
            c = sum(a * b for a, b in zip(adj[u], adj[v]))
            if adj[u][v] == 1:
                sa += c; sa2 += c * c; ca += 1
            else:
                sn += c; sn2 += c * c; cn += 1
        if ca > 1:
            energy += sa2 - (sa * sa) / ca
        if cn > 1:
            energy += sn2 - (sn * sn) / cn
    return energy


def apply_move(adj: List[List[int]], move: Tuple[int, int, int, int], undo: bool = False) -> None:
    a, b, c, d = move
    old_v, new_v = (1, 0) if undo else (0, 1)
    adj[a][b] = adj[b][a] = old_v
    adj[c][d] = adj[d][c] = old_v
    adj[a][c] = adj[c][a] = new_v
    adj[b][d] = adj[d][b] = new_v


def propose_move(n: int, n1: int, adj: List[List[int]], k_cross: int):
    if random.random() < 0.30 and 0 < k_cross < n1 * (n - n1) and n1 >= 2 and n - n1 >= 2:
        u1, u2 = random.sample(range(n1), 2)
        v1s = [v for v in range(n1, n) if adj[u1][v] == 1 and adj[u2][v] == 0]
        v2s = [v for v in range(n1, n) if adj[u2][v] == 1 and adj[u1][v] == 0]
        if not v1s or not v2s:
            return None
        move = (u1, random.choice(v1s), random.choice(v2s), u2)
    else:
        a, c = random.sample(range(n), 2)
        nb_a = [v for v in range(n) if adj[a][v] == 1]
        nb_c = [v for v in range(n) if adj[c][v] == 1]
        if not nb_a or not nb_c:
            return None
        b, d = random.choice(nb_a), random.choice(nb_c)
        move = (a, b, d, c) if random.random() < 0.5 else (a, b, c, d)

    a, b, c, d = move
    if len({a, b, c, d}) < 4 or adj[a][c] == 1 or adj[b][d] == 1:
        return None
    apply_move(adj, move, undo=False)
    return move


def _worker_task(params: Tuple[int, int]):
    target_n, sub_batch = params
    n1, k1, n2, k2, kc = random.choices(_RECIPES, weights=_WEIGHTS, k=1)[0]
    n, split_n1, adj = glue_adj(random.choice(_LIB[n1][k1]), random.choice(_LIB[n2][k2]), kc)
    degs = [sum(row) for row in adj]

    grp_map: Dict[Tuple[int, int], List[Tuple[int, int]]] = {}
    for u in range(n):
        for v in range(u + 1, n):
            grp_map.setdefault((min(degs[u], degs[v]), max(degs[u], degs[v])), []).append((u, v))
    groups = list(grp_map.values())

    collected = {adj_to_g6(n, adj)}
    best_e = curr_e = symmetry_energy(adj, groups)
    stagnant = attempts = 0

    while len(collected) < sub_batch and attempts < sub_batch * 3:
        attempts += 1
        if stagnant >= STAGNATION_LIMIT:
            for _ in range(4):
                if propose_move(n, split_n1, adj, kc):
                    collected.add(adj_to_g6(n, adj))
            curr_e = symmetry_energy(adj, groups)
            stagnant = 0
            continue

        cands = []
        for _ in range(RCL_SAMPLES):
            if mv := propose_move(n, split_n1, adj, kc):
                collected.add(adj_to_g6(n, adj))
                cands.append((symmetry_energy(adj, groups), mv))
                apply_move(adj, mv, undo=True)
        if not cands:
            stagnant += 1
            continue

        cands.sort(key=lambda x: x[0])
        curr_e, chosen = random.choice(cands[:3])
        apply_move(adj, chosen, undo=False)
        if curr_e < best_e - 1e-6:
            best_e, stagnant = curr_e, 0
        else:
            stagnant += 1

    return list(collected), best_e, (n1, n2), sorted(degs, reverse=True)


def main() -> None:
    target_n = int(sys.argv[1]) if len(sys.argv) >= 3 else 18
    target_k = int(sys.argv[2]) if len(sys.argv) >= 3 else 88

    lib = build_regular_library(target_n, target_k)
    recipes, weights = find_recipes(target_n, target_k, lib)
    if not recipes:
        sys.exit("[-] Brak pasujących par regularnych grafów całkowitych.")

    print(f"[*] Wybrano {len(recipes)} czystych przepisów sklejania. Sprawdzam bezpośrednie złączenia...")
    direct_joins = []
    for n1, k1, n2, k2, kc in recipes:
        if kc == n1 * n2:
            for g1 in lib[n1][k1]:
                for g2 in lib[n2][k2]:
                    n, _, adj = glue_adj(g1, g2, kc)
                    direct_joins.append(adj_to_g6(n, adj))

    for h in run_sito(list(set(direct_joins))):
        _, hadj = g6_to_adj(h)
        if edge_count(hadj) == target_k and is_connected(target_n, hadj):
            print(f"\nSUKCES (iteracja #0 - bezpośrednie złączenie): {h} | stopnie: {sorted((sum(r) for r in hadj), reverse=True)}")
            return

    workers = max(1, os.cpu_count() or 1)
    sub_batch = max(2000, BATCH_SIZE // workers)
    print(f"[*] Uruchamiam {workers} rdzeni CPU dla ścieżek z częściowymi mostami...")

    it = total = 0
    pool = mp.Pool(workers, _init_worker, (lib, recipes, weights))
    try:
        while True:
            it += 1
            results = pool.map(_worker_task, [(target_n, sub_batch)] * workers)
            batch = list({g6 for sub, *_ in results for g6 in sub})
            total += len(batch)

            for h in run_sito(batch):
                _, hadj = g6_to_adj(h)
                if edge_count(hadj) == target_k and is_connected(target_n, hadj):
                    print(f"\nSUKCES (#{it}): {h} | stopnie: {sorted((sum(r) for r in hadj), reverse=True)}")
                    return

            if it % 5 == 0:
                _, be, sp, dg = min(results, key=lambda r: r[1])
                print(f"[Iter {it}] {total:,} grafów | podział {sp[0]}+{sp[1]}| {dg}")
    except KeyboardInterrupt:
        print(f"\n[!] Przerwano po {it} iteracjach ({total:,} grafów).")
    finally:
        pool.terminate()
        pool.join()


if __name__ == "__main__":
    main()