"""Compare full Smith-Waterman against BLAST-style seed-and-extend on
simulated homologues of decreasing identity. Writes figures/demo.png and
results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from seed_extend import (random_seq, simulate_homolog, smith_waterman,
                         smith_waterman_scalar, seed_and_extend)

SEED = 7
IDENTITIES = [0.95, 0.90, 0.85, 0.80, 0.75, 0.70, 0.65]
KS = [8, 11, 14]
N_REPS = 12
QLEN = 300
TLEN = 2000


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    # Prove the fast row-at-a-time Smith-Waterman matches the plain recurrence
    # before trusting any of the numbers below.
    for _ in range(20):
        x, y = random_seq(rng, 40), random_seq(rng, 60)
        assert smith_waterman(x, y)[0] == smith_waterman_scalar(x, y)[0]
    print("self-test: vectorised Smith-Waterman == textbook recurrence")

    rows = []
    for identity in IDENTITIES:
        for rep in range(N_REPS):
            target = random_seq(rng, TLEN)
            start = int(rng.integers(0, TLEN - QLEN))
            query = simulate_homolog(rng, target[start:start + QLEN], identity)
            sw_score, sw_cells = smith_waterman(query, target)
            for k in KS:
                hsp, cells, n_seeds = seed_and_extend(query, target, k=k)
                rows.append(dict(identity=identity, rep=rep, k=k,
                                 sw_score=sw_score, sw_cells=sw_cells,
                                 blast_score=hsp, blast_cells=cells,
                                 n_seeds=n_seeds))
    df = pd.DataFrame(rows)

    # A hit counts as "found" if the heuristic recovers a meaningful share of
    # the optimal local alignment score.
    df["found"] = df["blast_score"] >= 0.5 * df["sw_score"]
    df["score_ratio"] = df["blast_score"] / df["sw_score"]
    df["work_ratio"] = df["blast_cells"] / df["sw_cells"]

    summary = (df.groupby(["k", "identity"], as_index=False)
                 .agg(sensitivity=("found", "mean"),
                      mean_score_ratio=("score_ratio", "mean"),
                      mean_seeds=("n_seeds", "mean"),
                      work_ratio=("work_ratio", "mean"))
                 .sort_values(["k", "identity"]))
    summary.to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

    ax = axes[0]
    for k in KS:
        sub = summary[summary.k == k].sort_values("identity")
        ax.plot(sub.identity * 100, sub.sensitivity * 100, "o-", label=f"k = {k}")
    ax.set_xlabel("True identity of the homologue (%)")
    ax.set_ylabel("Homologues found (%)")
    ax.set_title("Longer seeds miss diverged homologues")
    ax.set_ylim(-5, 105)
    ax.legend()
    ax.grid(alpha=0.3)

    ax = axes[1]
    for k in KS:
        sub = df[df.k == k]
        ax.scatter(sub.sw_score, sub.blast_score, s=12, alpha=0.6, label=f"k = {k}")
    lim = [0, df.sw_score.max() * 1.05]
    ax.plot(lim, lim, "k--", lw=1, label="equal score")
    ax.set_xlabel("Smith-Waterman score (optimal)")
    ax.set_ylabel("Best seed-and-extend HSP score")
    ax.set_title("Heuristic score vs optimal score")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[2]
    work = summary.groupby("k", as_index=False).work_ratio.mean().sort_values("k")
    ax.bar([str(k) for k in work.k], work.work_ratio * 100,
           color=["#4C72B0", "#DD8452", "#55A868"])
    ax.set_xlabel("Seed length k")
    ax.set_ylabel("DP cells touched (% of Smith-Waterman)")
    ax.set_title("What the shortcut saves")
    for x, v in enumerate(work.work_ratio * 100):
        ax.text(x, v, f"{v:.1f}%", ha="center", va="bottom", fontsize=9)
    ax.grid(alpha=0.3, axis="y")

    fig.suptitle("Seed-and-extend: 95-97% less work, at a cost in sensitivity",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print()
    for k in KS:
        sub = summary[summary.k == k]
        print(f"k={k}: mean work {sub.work_ratio.mean()*100:.2f}% of SW, "
              f"sensitivity at 70% identity "
              f"{float(sub[sub.identity == 0.70].sensitivity.iloc[0])*100:.0f}%")


if __name__ == "__main__":
    main()
