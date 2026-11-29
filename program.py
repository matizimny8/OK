import random
import subprocess
import sys
from collections import deque
from typing import List, Set, Tuple

# --- KONFIGURACJA ---
GENG_BIN = "nauty-geng"
SITO_CMD = ["./sito5", "10000"]
BATCH_SIZE = 20000          # Rozmiar paczki wysyłanej równolegle do sito5
GENG_CHUNK_SIZE = 25000     # Rozmiar pojedynczej paczki czytanej ze strumienia geng
MAX_GENG_PER_SIZE = 400000  # Maksymalna liczba grafów z geng sprawdzana na jeden rozmiar bazy
RCL_SAMPLES = 10            # Liczba sąsiadów ocenianych w każdym kroku ścieżki
STAGNATION_LIMIT = 35       # Po tylu krokach bez poprawy następuje skok po ścieżce

# Szybka tablica zliczania zapalonych bitów (dla masek do 20 bitów)
POPCOUNT_10 = [bin(i).count("1") for i in range(1024)]


def g6_to_bits(g6: str) -> Tuple[int, List[int]]:
    n = ord(g6[0]) - 63
    num_bits = n * (n - 1) // 2
    bits: List[int] = []
    for ch in g6[1:]:
        val = ord(ch) - 63
        for shift in (5, 4, 3, 2, 1, 0):
            bits.append((val >> shift) & 1)
    return n, bits[:num_bits]


def bits_to_g6(n: int, bits: List[int]) -> str:
    pad_len = (6 - len(bits) % 6) % 6
    padded = bits + [0] * pad_len
    chars = [chr(n + 63)]
    for i in range(0, len(padded), 6):
        val = (
            (padded[i] << 5)
            | (padded[i + 1] << 4)
            | (padded[i + 2] << 3)
            | (padded[i + 3] << 2)
            | (padded[i + 4] << 1)
            | padded[i + 5]
        )
        chars.append(chr(val + 63))
    return "".join(chars)


def get_adj(n: int, bits: List[int]) -> List[Set[int]]:
    adj = [set() for _ in range(n)]
    idx = 0
    for i in range(1, n):
        for j in range(i):
            if bits[idx]:
                adj[i].add(j)
                adj[j].add(i)
            idx += 1
    return adj


def adj_to_masks(n: int, adj: List[Set[int]]) -> List[int]:
    masks = [0] * n
    for i in range(n):
        m = 0
        for j in adj[i]:
            m |= 1 << j
        masks[i] = m
    return masks


def masks_to_g6(n: int, masks: List[int]) -> str:
    bits: List[int] = []
    for i in range(1, n):
        mi = masks[i]
        for j in range(i):
            bits.append((mi >> j) & 1)
    return bits_to_g6(n, bits)


def is_connected(n: int, adj: List[Set[int]]) -> bool:
    visited = {0}
    q = deque([0])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in visited:
                visited.add(v)
                q.append(v)
    return len(visited) == n


def run_sito(g6_list: List[str]) -> List[str]:
    if not g6_list:
        return []
    payload = "\n".join(g6_list) + "\n"
    proc = subprocess.run(SITO_CMD, input=payload, text=True, capture_output=True)
    return [line.strip() for line in proc.stdout.splitlines() if line.strip()]


def collect_filtered_base(geng_args: List[str], limit: int) -> Tuple[List[str], List[str]]:
    p_geng = subprocess.Popen(
        [GENG_BIN] + geng_args,
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )

    integral_hits: List[str] = []
    fallback_raw: List[str] = []
    chunk: List[str] = []
    scanned = 0

    if p_geng.stdout:
        for line in p_geng.stdout:
            if scanned >= limit:
                break
            g6 = line.strip()
            if not g6:
                continue
            scanned += 1
            chunk.append(g6)
            if len(fallback_raw) < 200 and random.random() < 0.05:
                fallback_raw.append(g6)

            if len(chunk) >= GENG_CHUNK_SIZE:
                integral_hits.extend(run_sito(chunk))
                chunk.clear()

    if chunk:
        integral_hits.extend(run_sito(chunk))

    p_geng.terminate()
    p_geng.wait()
    return integral_hits, fallback_raw


def build_large_base_pool(target_n: int, target_k: int) -> List[str]:
    """
    Buduje pulę bazową WYŁĄCZNIE z dużych grafów (n = 13..16),
    przepuszczając wyniki geng przez sito5 przed dodaniem do bazy.
    """
    min_base_n = max(13, target_n - 5)
    max_base_n = target_n - 2
    base_sizes = list(range(min_base_n, max_base_n + 1))

    print(f"[*] Budowanie dużej bazy dla rozmiarów n={base_sizes} (filtracja geng -> sito5)...")
    integral_pool: Set[str] = set()
    fallback_pool: List[str] = []

    target_max_edges = target_n * (target_n - 1) // 2
    target_density = target_k / target_max_edges

    for b_n in base_sizes:
        b_max_edges = b_n * (b_n - 1) // 2
        est_k = round(target_density * b_max_edges)
        est_deg = round((2 * est_k) / b_n)

        min_required_base_k = target_k - (target_max_edges - b_max_edges)

        d_min = max(2, est_deg - 2)
        d_max = min(b_n - 1, est_deg + 2)
        k_lo = max(b_n - 1, (b_n * d_min) // 2, min_required_base_k)
        k_hi = min(b_max_edges, (b_n * d_max) // 2, target_k - (target_n - b_n))

        min_deg_for_k_lo = max(1, k_lo - (b_n - 1) * (b_n - 2) // 2)
        d_min = max(d_min, min_deg_for_k_lo)
        if d_min > d_max:
            d_max = min(b_n - 1, d_min)
            k_hi = min(b_max_edges, (b_n * d_max) // 2, target_k - (target_n - b_n))

        if k_lo > k_hi:
            continue

        geng_args = [
            "-c",
            f"-d{d_min}",
            f"-D{d_max}",
            str(b_n),
            f"{k_lo}:{k_hi}",
        ]

        hits, fallback = collect_filtered_base(geng_args, MAX_GENG_PER_SIZE)
        integral_pool.update(hits)
        fallback_pool.extend(fallback)
        print(
            f"    [+] Baza n={b_n} (stopnie {d_min}..{d_max}, k={k_lo}:{k_hi}): "
            f"sito5 przepuściło {len(hits)} grafów całkowitych."
        )

    if integral_pool:
        pool = list(integral_pool)
        print(f"[+] Gotowa baza: {len(pool)} unikalnych dużych grafów całkowitych.")
        return pool

    print("[!] Brak grafów całkowitych w tym wycinku bazy — używam niemal regularnych grafów z geng.")
    return fallback_pool


def expand_large_base_to_target(base_g6: str, target_n: int, target_k: int) -> List[Set[int]]:
    curr_n, bits = g6_to_bits(base_g6)
    adj = get_adj(curr_n, bits)
    curr_k = sum(bits)

    while curr_n < target_n:
        rem_nodes = target_n - curr_n
        rem_edges = target_k - curr_k

        max_future_capacity = (rem_nodes - 1) * curr_n + (rem_nodes - 1) * rem_nodes // 2
        min_deg = max(1, rem_edges - max_future_capacity)
        max_deg = min(curr_n, rem_edges - (rem_nodes - 1))

        if min_deg > max_deg:
            deg = max(1, min(curr_n, rem_edges))
        elif rem_nodes == 1:
            deg = rem_edges
        else:
            expected = rem_edges / rem_nodes
            raw_deg = int(round(random.gauss(expected, 1.0)))
            deg = max(min_deg, min(max_deg, raw_deg))

        degrees = [len(adj[i]) for i in range(curr_n)]
        max_d = max(degrees)
        weights = [(max_d - d + 1) ** 2 for d in degrees]
        nodes = list(range(curr_n))

        chosen: Set[int] = set()
        if random.random() < 0.30:
            template = random.randrange(curr_n)
            t_neighbors = list(adj[template])
            if len(t_neighbors) <= deg:
                chosen.update(t_neighbors)
            else:
                chosen.update(random.sample(t_neighbors, deg))

        while len(chosen) < deg:
            chosen.add(random.choices(nodes, weights=weights, k=1)[0])

        new_u = curr_n
        adj.append(set())
        for v in chosen:
            adj[new_u].add(v)
            adj[v].add(new_u)

        curr_n += 1
        curr_k += len(chosen)

    return adj


def get_biregular_sequences(n: int, k: int) -> List[List[int]]:
    """
    Zwraca dopuszczalne biregularne ciągi stopni (n1 wierzchołków stopnia d1, n2 stopnia d2),
    spełniające n1*d1 + n2*d2 = 2k oraz warunki realizowalności grafu prostego.
    """
    two_k = 2 * k
    sequences: List[List[int]] = []
    for n1 in range(2, n - 1):
        n2 = n - n1
        for d1 in range(2, n):
            rem = two_k - n1 * d1
            if rem <= 0 or rem % n2 != 0:
                continue
            d2 = rem // n2
            if not (2 <= d2 < d1):
                continue
            # Minimalna liczba krawędzi między klastrami musi się mieścić w pojemności obu stron
            min_cross = max(0, n1 * d1 - n1 * (n1 - 1), n2 * d2 - n2 * (n2 - 1))
            if min_cross <= n1 * n2 and min_cross <= n2 * d2 and min_cross <= n1 * d1:
                sequences.append([d1] * n1 + [d2] * n2)
    return sequences


def greedy_match_degree_sequence(n: int, adj: List[Set[int]], target_degs: List[int], max_steps: int = 250) -> None:
    """
    Zachłannie przepina krawędzie przy stałym k, aby dopasować stopnie wierzchołków
    do zadanej sekwencji (zarówno niemal regularnej, jak i biregularnej).
    """
    for _ in range(max_steps):
        over = [i for i in range(n) if len(adj[i]) > target_degs[i]]
        under = [i for i in range(n) if len(adj[i]) < target_degs[i]]
        if not over or not under:
            break

        moved = False
        random.shuffle(over)
        random.shuffle(under)
        for u in over[:5]:
            for v in under[:5]:
                candidates_w = [w for w in adj[u] if w != v and w not in adj[v]]
                if candidates_w:
                    w = random.choice(candidates_w)
                    adj[u].remove(w)
                    adj[w].remove(u)
                    adj[v].add(w)
                    adj[w].add(v)
                    moved = True
                    break
            if moved:
                break
        if not moved:
            break


def symmetry_energy_masks(n: int, masks: List[int]) -> float:
    """
    Szybka ocena symetrii strukturalnej na maskach bitowych:
    mierzy rozrzut liczby wspólnych sąsiadów dla par połączonych (lambda)
    oraz par niepołączonych (mu). Im niższa wartość, tym bliżej grafu silnie regularnego / całkowitego.
    """
    sum_a = 0
    sum_a2 = 0
    cnt_a = 0

    sum_n = 0
    sum_n2 = 0
    cnt_n = 0

    for u in range(n):
        mu = masks[u]
        for v in range(u + 1, n):
            common = mu & masks[v]
            c = POPCOUNT_10[common & 1023] + POPCOUNT_10[common >> 10]
            if (mu >> v) & 1:
                sum_a += c
                sum_a2 += c * c
                cnt_a += 1
            else:
                sum_n += c
                sum_n2 += c * c
                cnt_n += 1

    var_a = (sum_a2 - (sum_a * sum_a) / cnt_a) if cnt_a else 0.0
    var_n = (sum_n2 - (sum_n * sum_n) / cnt_n) if cnt_n else 0.0
    return var_a + var_n


def random_2opt_step(n: int, masks: List[int]) -> Tuple[int, int, int, int] | None:
    """
    Wykonuje jeden losowy ruch 2-opt zachowujący stopnie bezpośrednio na maskach bitowych.
    Zwraca krotkę (a, b, c, d) oznaczającą zamianę krawędzi (a,b),(c,d) -> (a,c),(b,d).
    """
    a = random.randrange(n)
    c = random.randrange(n)
    if a == c or not masks[a] or not masks[c]:
        return None

    neighbors_a = [v for v in range(n) if (masks[a] >> v) & 1]
    neighbors_c = [v for v in range(n) if (masks[c] >> v) & 1]
    b = random.choice(neighbors_a)
    d = random.choice(neighbors_c)

    if len({a, b, c, d}) < 4:
        return None
    if random.random() < 0.5:
        c, d = d, c

    if not ((masks[a] >> c) & 1) and not ((masks[b] >> d) & 1):
        masks[a] ^= (1 << b) | (1 << c)
        masks[b] ^= (1 << a) | (1 << d)
        masks[c] ^= (1 << d) | (1 << a)
        masks[d] ^= (1 << c) | (1 << b)
        return (a, b, c, d)
    return None


def apply_or_undo_2opt(masks: List[int], move: Tuple[int, int, int, int]) -> None:
    """XOR dla tych samych bitów aplikuje lub cofa przełączenie 2-opt."""
    a, b, c, d = move
    masks[a] ^= (1 << b) | (1 << c)
    masks[b] ^= (1 << a) | (1 << d)
    masks[c] ^= (1 << d) | (1 << a)
    masks[d] ^= (1 << c) | (1 << b)


def walk_grasp_path(n: int, adj: List[Set[int]], batch_size: int) -> Tuple[List[str], float]:
    """
    Przechodzi po ciągłej ścieżce kandydatów zamiast cofać się do punktu startowego:
    - W każdym kroku ścieżki ocenia RCL_SAMPLES sąsiadów 2-opt (wszystkie trafiają do paczki).
    - Wybiera losowo jeden z 3 najlepszych ruchów (GRASP RCL) i przesuwa stan na stałe do przodu.
    - Przy utknięciu w minimum lokalnym wykonuje skok o 4 ruchy do przodu i idzie dalej.
    """
    masks = adj_to_masks(n, adj)
    collected: Set[str] = {masks_to_g6(n, masks)}
    curr_energy = symmetry_energy_masks(n, masks)
    best_energy = curr_energy
    stagnant_steps = 0

    max_attempts = batch_size * 3
    attempts = 0

    while len(collected) < batch_size and attempts < max_attempts:
        attempts += 1

        # Skok po ścieżce (perturbation), gdy utknęliśmy w lokalnym dołku
        if stagnant_steps >= STAGNATION_LIMIT:
            for _ in range(4):
                kick_move = random_2opt_step(n, masks)
                if kick_move is not None:
                    collected.add(masks_to_g6(n, masks))
            curr_energy = symmetry_energy_masks(n, masks)
            stagnant_steps = 0
            continue

        # Próbkujemy sąsiedztwo bieżącego punktu na ścieżce
        candidates: List[Tuple[float, Tuple[int, int, int, int]]] = []
        for _ in range(RCL_SAMPLES):
            move = random_2opt_step(n, masks)
            if move is None:
                continue
            g6 = masks_to_g6(n, masks)
            collected.add(g6)
            e = symmetry_energy_masks(n, masks)
            candidates.append((e, move))
            # Cofamy tylko sondowanie RCL, aby ocenić pozostałych sąsiadów z tego samego punktu
            apply_or_undo_2opt(masks, move)

        if not candidates:
            stagnant_steps += 1
            continue

        # Wybieramy losowo jeden z 3 najlepszych ruchów i IDZIEMY DALEJ PO ŚCIEŻCE
        candidates.sort(key=lambda item: item[0])
        chosen_e, chosen_move = random.choice(candidates[:3])
        apply_or_undo_2opt(masks, chosen_move)
        curr_energy = chosen_e

        if curr_energy < best_energy - 1e-6:
            best_energy = curr_energy
            stagnant_steps = 0
        else:
            stagnant_steps += 1

    return list(collected), best_energy


def print_result(g6: str, target_n: int, target_k: int, degs: List[int], mode: str, iteration: int) -> None:
    print("\n" + "=" * 66)
    print(f"SUKCES w iteracji #{iteration} (tryb: {mode})!")
    print(f"Spójny graf całkowity (n={target_n}, k={target_k}):")
    print(f"Format graph6: {g6}")
    print(f"Ciąg stopni:   {sorted(degs, reverse=True)}")
    print("=" * 66)


def main() -> None:
    if len(sys.argv) >= 3:
        target_n = int(sys.argv[1])
        target_k = int(sys.argv[2])
    else:
        target_n = 18
        target_k = 88

    if not (15 <= target_n < 20):
        print(f"[-] Błąd: dla dużych baz wymagane 15 <= n < 20 (podano n={target_n}).", file=sys.stderr)
        sys.exit(1)

    base_pool = build_large_base_pool(target_n, target_k)
    if not base_pool:
        print("[-] Nie udało się zbudować puli bazowej. Sprawdź ścieżki do nauty-geng i sito5.", file=sys.stderr)
        sys.exit(1)

    # Przygotowujemy docelowe profile stopni: niemal regularny oraz biregularne (dla złączeń)
    base_d = (2 * target_k) // target_n
    rem_d = (2 * target_k) % target_n
    regular_seq = [base_d + 1] * rem_d + [base_d] * (target_n - rem_d)
    biregular_seqs = get_biregular_sequences(target_n, target_k)

    iteration = 0
    total_checked = 0
    try:
        while True:
            iteration += 1
            seed_g6 = random.choice(base_pool)
            adj = expand_large_base_to_target(seed_g6, target_n, target_k)

            # Naprzemiennie budujemy profil regularny i biregularny (jeśli istnieje dla zadanego n, k)
            if biregular_seqs and iteration % 2 == 0:
                mode = "biregular"
                target_seq = random.choice(biregular_seqs)
            else:
                mode = "regular"
                target_seq = regular_seq

            # Sortujemy wierzchołki malejąco po aktualnym stopniu, aby dopasować do target_seq
            order = sorted(range(target_n), key=lambda i: len(adj[i]), reverse=True)
            assigned_targets = [0] * target_n
            for idx, node in enumerate(order):
                assigned_targets[node] = target_seq[idx]

            greedy_match_degree_sequence(target_n, adj, assigned_targets)
            degs = [len(adj[i]) for i in range(target_n)]

            # Idziemy po ścieżce kandydatów zamiast cofać się do punktu startowego
            batch, best_energy = walk_grasp_path(target_n, adj, BATCH_SIZE)
            total_checked += len(batch)
            hits = run_sito(batch)

            for h in hits:
                _, h_bits = g6_to_bits(h)
                h_adj = get_adj(target_n, h_bits)
                if sum(h_bits) == target_k and is_connected(target_n, h_adj):
                    h_degs = [len(h_adj[i]) for i in range(target_n)]
                    print_result(h, target_n, target_k, h_degs, mode, iteration)
                    return

            if iteration % 5 == 0:
                print(
                    f"[Iteracja {iteration}] Sprawdzono {total_checked:,} grafów | "
                    f"tryb: {mode} | min. energia symetrii: {best_energy:.1f} | "
                    f"stopnie: {sorted(degs, reverse=True)}"
                )
    except KeyboardInterrupt:
        print(f"\n[!] Przerwano ręcznie po {iteration} iteracjach ({total_checked:,} grafów).")
        sys.exit(0)


if __name__ == "__main__":
    main()