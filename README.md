# BLAST Seed-and-Extend Heuristic

> Smith-Waterman is guaranteed to find the best local alignment. Nobody uses it, because BLAST finds the same answer after touching 3% of the matrix.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated homologues by `demo.py`: how often seed-and-extend recovers a homologue as it diverges, how its best HSP score compares with the optimal Smith-Waterman score, and how little of the dynamic-programming matrix it actually touches.

## Why This Exists

Every sequence search you run is a trade between sensitivity and arithmetic. Smith-Waterman fills every cell of an m x n matrix and is provably optimal. BLAST looks for short exact matches first and only extends those. "BLAST is faster" is where most explanations stop, which leaves the real question unanswered: *faster by how much, and what does it miss?* This repo implements both on the same scoring scheme (+2/-3, gap -5, BLASTN's defaults) and measures it.

## How It Works

| Function | What it does |
|----------|--------------|
| `smith_waterman_scalar` | The textbook recurrence, written out plainly |
| `smith_waterman` | The same recurrence a NumPy row at a time; the left-gap term is a running maximum, not a sequential loop |
| `kmer_index` / `find_seeds` | Exact k-mer hits between query and target |
| `ungapped_extend` | Extends one seed both ways, stopping when the score drops `xdrop` below its best (BLAST's X-drop rule) |
| `_two_hit_filter` | BLAST 2.0's two-hit rule: only extend seeds with a neighbour on the same diagonal |
| `seed_and_extend` | Seeds, filters, extends, and counts the cells it touched |

The demo first asserts that the fast Smith-Waterman gives identical scores to the plain one on 20 random pairs, so none of the comparison rests on a clever optimisation being correct by assumption.

## Results

300 bp queries against 2 kb targets, 12 replicates per identity level. A homologue counts as "found" when the best HSP recovers at least half the optimal local score.

| Seed length k | Homologues found at 65% identity | at 70% | at 75%+ | DP cells touched |
|---------------|----------------------------------|--------|---------|------------------|
| 8  | 100% | 100% | 100% | 5.4% |
| 11 | 92%  | 92%  | 100% | 3.5% |
| 14 | 58%  | 83%  | 100% | 2.7% |

When a homologue is found at all, the heuristic is essentially optimal: the mean score ratio is 0.99-1.00 above 75% identity. The failures are not partial — they are total. Look at the middle panel: scores sit on the diagonal or on the floor at zero. A missed homologue produces no seed, so there is nothing to extend and nothing to score.

The default k = 11 buys a 28-fold reduction in work for a loss that only appears below about 75% identity.

## When NOT to Use This

- **Short queries.** A 30 bp query has 20 chances to contain an 11-mer match. Sensitivity collapses; drop k or use full Smith-Waterman, which is cheap at that size anyway.
- **Remote homology.** Below roughly 30% protein identity, no fixed-length exact seed survives. That is what PSI-BLAST profiles and HMMER's profile HMMs exist for.
- **Anything needing a guaranteed optimum.** Benchmarking an aligner, scoring a known pair, or any claim of the form "the best alignment is": use Smith-Waterman.
- **Production searching.** Use real BLAST+, DIAMOND or MMseqs2. This is a teaching implementation; it has no E-values, no low-complexity masking and no database.

## The Uncomfortable Truth

Seed-and-extend does not degrade gracefully. There is no warning band where it returns a slightly worse alignment — it returns the alignment or it returns nothing, and "nothing" looks exactly like "no homologue exists". Every BLAST result you have ever read is a statement about sequences that happened to share an exact 11-mer with your query. That is usually the same set as the true homologues. At 65% identity with k = 14, it is 58% of them.

## Further Reading

- Smith T. F. & Waterman M. S. "Identification of common molecular subsequences." Journal of Molecular Biology (1981).
- Altschul S. F., Gish W., Miller W., Myers E. W. & Lipman D. J. "Basic local alignment search tool." Journal of Molecular Biology (1990).
- Altschul S. F. et al. "Gapped BLAST and PSI-BLAST: a new generation of protein database search programs." Nucleic Acids Research (1997).
- Pearson W. R. "Searching protein sequence libraries: comparison of the sensitivity and selectivity of the Smith-Waterman and FASTA algorithms." Genomics (1991).
