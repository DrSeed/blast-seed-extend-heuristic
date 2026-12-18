"""Seed-and-extend local alignment: the heuristic that made BLAST possible.

Full Smith-Waterman fills an m x n dynamic-programming matrix. BLAST instead
looks for short exact matches (seeds), then extends only those, touching a tiny
fraction of the matrix. This module implements both so you can measure what the
shortcut costs you.
"""
import numpy as np


def smith_waterman_scalar(a, b, match=2, mismatch=-3, gap=-5):
    """The textbook recurrence, written out plainly. Correct but slow; used in
    the self-test to prove the fast version below agrees with it."""
    m, n = len(a), len(b)
    prev = [0] * (n + 1)
    best = 0
    for i in range(1, m + 1):
        cur = [0] * (n + 1)
        ai = a[i - 1]
        for j in range(1, n + 1):
            diag = prev[j - 1] + (match if ai == b[j - 1] else mismatch)
            cur[j] = max(0, diag, prev[j] + gap, cur[j - 1] + gap)
            best = max(best, cur[j])
        prev = cur
    return int(best), m * n


def smith_waterman(a, b, match=2, mismatch=-3, gap=-5):
    """Full local alignment, one NumPy row at a time. Returns (best_score,
    cells_filled). Scores default to BLASTN's (+2/-3, gap -5) so both methods
    are on the same scale.

    The only awkward part is the left-gap term, cur[j] = cur[j-1] + gap, which
    looks sequential. With a linear gap penalty it is not: write
    base[j] for max(0, diagonal, up), then

        cur[j] = max(base[j], gap*j + max_{j' < j} (base[j'] - gap*j'))

    and the inner maximum is a running maximum, so np.maximum.accumulate does
    the whole row at once.
    """
    m, n = len(a), len(b)
    bb = np.frombuffer(b.encode(), dtype=np.uint8)
    jgap = gap * np.arange(n + 1, dtype=np.int64)
    prev = np.zeros(n + 1, dtype=np.int64)
    best = 0
    for i in range(1, m + 1):
        sub = np.where(bb == ord(a[i - 1]), match, mismatch)
        base = np.zeros(n + 1, dtype=np.int64)
        np.maximum(prev[:-1] + sub, prev[1:] + gap, out=base[1:])
        np.maximum(base, 0, out=base)
        run = np.maximum.accumulate(base - jgap)
        cur = np.maximum(base[1:], jgap[1:] + run[:-1])
        prev[1:] = cur
        prev[0] = 0
        best = max(best, int(cur.max()))
    return int(best), m * n


def kmer_index(seq, k):
    """Map every k-mer of seq to the sorted list of positions where it starts."""
    idx = {}
    for i in range(len(seq) - k + 1):
        idx.setdefault(seq[i:i + k], []).append(i)
    return idx


def find_seeds(query, index, k):
    """Exact k-mer hits as (query_pos, target_pos), in a fixed order."""
    seeds = []
    for qi in range(len(query) - k + 1):
        for ti in index.get(query[qi:qi + k], ()):
            seeds.append((qi, ti))
    return seeds


def ungapped_extend(query, target, qi, ti, k, match=2, mismatch=-3, xdrop=20):
    """Extend one seed in both directions, stopping when the score falls xdrop
    below the best seen (BLAST's X-drop rule). Returns the HSP score."""
    score = k * match  # the seed itself is an exact match
    best = score
    # Rightwards from the end of the seed.
    s, q, t = score, qi + k, ti + k
    while q < len(query) and t < len(target):
        s += match if query[q] == target[t] else mismatch
        if s > best:
            best = s
        if s < best - xdrop:
            break
        q += 1
        t += 1
    # Leftwards from the start of the seed.
    s, q, t = best, qi - 1, ti - 1
    while q >= 0 and t >= 0:
        s += match if query[q] == target[t] else mismatch
        if s > best:
            best = s
        if s < best - xdrop:
            break
        q -= 1
        t -= 1
    return int(best)


def seed_and_extend(query, target, k=11, two_hit=False, window=40, xdrop=20):
    """BLAST-style search. Returns (best_hsp_score, cells_examined, n_seeds).

    cells_examined counts the diagonal cells the extensions actually touched,
    which is the honest comparison against Smith-Waterman's m x n.
    """
    index = kmer_index(target, k)
    seeds = find_seeds(query, index, k)
    if two_hit:
        seeds = _two_hit_filter(seeds, window)
    best, cells = 0, 0
    for qi, ti in seeds:
        score = ungapped_extend(query, target, qi, ti, k, xdrop=xdrop)
        # An extension walks at most this far before X-drop stops it.
        cells += min(len(query) - qi, len(target) - ti) + min(qi, ti)
        if score > best:
            best = score
    return best, cells, len(seeds)


def _two_hit_filter(seeds, window):
    """Keep only seeds with a second seed nearby on the same diagonal, as
    BLAST 2.0 does. Cheap, and it removes most isolated chance matches."""
    by_diag = {}
    for qi, ti in seeds:
        by_diag.setdefault(ti - qi, []).append(qi)
    kept = []
    for diag in sorted(by_diag):
        pos = sorted(by_diag[diag])
        for a, b in zip(pos, pos[1:]):
            if b - a <= window:
                kept.append((a, a + diag))
    return kept


def simulate_homolog(rng, seq, identity):
    """Mutate seq to roughly the requested percent identity (substitutions only)."""
    bases = np.array(list("ACGT"))
    arr = np.array(list(seq))
    hit = rng.random(len(arr)) > identity
    arr[hit] = rng.choice(bases, size=int(hit.sum()))
    return "".join(arr)


def random_seq(rng, n):
    return "".join(rng.choice(list("ACGT"), size=n))
