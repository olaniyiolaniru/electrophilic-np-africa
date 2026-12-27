"""Test the shared core and the collection-specific tails against null models, so that both
halves of the structure carry a number rather than an impression.

Two questions are separable and each has a null that answers it.

Are the tails real, or would two samples of one chemistry look like this? The pooled site
counts of both collections define one environment-frequency distribution. Drawing each arm
independently from that single distribution, at its own observed depth, gives the vocabulary
overlap expected if the two collections were samples of the same chemistry. The observed
overlap is compared with that distribution.

Is the shared part the frequent part, or an arbitrary intersection? A set of environments the
size of the observed shared set, drawn at random from a collection's own vocabulary without
regard to frequency, carries a share of that collection's reacting sites that depends only on
how many labels it holds. The observed shared set is compared with that distribution, which
measures how much more site mass the shared environments carry than an equally large arbitrary
subset would.

Run:  python core_null_model.py
Inputs (out/): coconut_r2_all_fragments.tsv, chembl_r2_all_fragments.tsv, vocabulary_overlap.tsv
Outputs (out/): vocabulary_null_model.tsv, vocabulary_core_rank_profile.tsv
Requires: numpy, pandas
"""
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path("out")
DRAWS_POOL, DRAWS_SUBSET, SEED = 200, 2000, 20261124


def main():
    rng = np.random.default_rng(SEED)
    npd = pd.read_csv(OUT / "coconut_r2_all_fragments.tsv", sep="\t")
    syn = pd.read_csv(OUT / "chembl_r2_all_fragments.tsv", sep="\t")
    a = npd.set_index("fragment_smiles").n_sites.astype(np.int64)
    b = syn.set_index("fragment_smiles").n_sites.astype(np.int64)
    union = a.index.union(b.index)
    av, bv = a.reindex(union, fill_value=0).values, b.reindex(union, fill_value=0).values
    shared_mask = (av > 0) & (bv > 0)
    n_a, n_b = int((av > 0).sum()), int((bv > 0).sum())
    shared = int(shared_mask.sum())
    sites_a, sites_b = int(av.sum()), int(bv.sum())
    jaccard = shared / (n_a + n_b - shared)
    share_a = 100 * av[shared_mask].sum() / sites_a
    share_b = 100 * bv[shared_mask].sum() / sites_b
    rows = []

    # one shared chemistry: both arms drawn from the pooled environment-frequency distribution
    p = (av + bv) / (sites_a + sites_b)
    js, sh_a, sh_b, shared_counts = [], [], [], []
    for _ in range(DRAWS_POOL):
        da = rng.multinomial(sites_a, p)
        db = rng.multinomial(sites_b, p)
        m = (da > 0) & (db > 0)
        ka, kb, ks = int((da > 0).sum()), int((db > 0).sum()), int(m.sum())
        shared_counts.append(ks)
        js.append(ks / (ka + kb - ks))
        sh_a.append(100 * da[m].sum() / da.sum())
        sh_b.append(100 * db[m].sum() / db.sum())
    rows.append(dict(
        quantity="Jaccard index of the two vocabularies", observed=round(jaccard, 4),
        null_model=f"both arms drawn from one pooled environment-frequency distribution, "
                   f"{DRAWS_POOL} draws",
        null_mean=round(float(np.mean(js)), 4), null_sd=round(float(np.std(js, ddof=1)), 4),
        null_minimum=round(float(np.min(js)), 4), null_maximum=round(float(np.max(js)), 4),
        observed_over_null=round(jaccard / float(np.mean(js)), 3),
        draws_at_or_below_observed=int(np.sum(np.array(js) <= jaccard))))
    rows.append(dict(
        quantity="shared environments", observed=shared,
        null_model=f"both arms drawn from one pooled environment-frequency distribution, "
                   f"{DRAWS_POOL} draws",
        null_mean=round(float(np.mean(shared_counts)), 1),
        null_sd=round(float(np.std(shared_counts, ddof=1)), 1),
        null_minimum=int(np.min(shared_counts)), null_maximum=int(np.max(shared_counts)),
        observed_over_null=round(shared / float(np.mean(shared_counts)), 3),
        draws_at_or_below_observed=int(np.sum(np.array(shared_counts) <= shared))))

    # the shared set as a frequency-blind subset of each vocabulary
    for label, counts, n_env, observed_share in [
            ("natural-product sites in the shared core, per cent", av, n_a, share_a),
            ("synthetic sites in the shared core, per cent", bv, n_b, share_b)]:
        present = counts[counts > 0]
        total = present.sum()
        draws = np.array([100 * rng.choice(present, size=shared, replace=False).sum() / total
                          for _ in range(DRAWS_SUBSET)])
        rows.append(dict(
            quantity=label, observed=round(float(observed_share), 2),
            null_model=f"{shared} environments drawn at random from the collection's "
                       f"{n_env} without regard to frequency, {DRAWS_SUBSET} draws",
            null_mean=round(float(draws.mean()), 2), null_sd=round(float(draws.std(ddof=1)), 2),
            null_minimum=round(float(draws.min()), 2), null_maximum=round(float(draws.max()), 2),
            observed_over_null=round(float(observed_share / draws.mean()), 2),
            draws_at_or_above_observed=int(np.sum(draws >= observed_share))))

    pd.DataFrame(rows).to_csv(OUT / "vocabulary_null_model.tsv", sep="\t", index=False)

    # where the shared environments sit in each collection's frequency ranking
    profile = []
    for label, counts in [("natural products", av), ("bioactive synthetic", bv)]:
        present = counts > 0
        order = np.argsort(-counts[present])
        ranks = np.empty(present.sum(), dtype=np.int64)
        ranks[order] = np.arange(1, present.sum() + 1)
        is_shared = shared_mask[present]
        for bucket, lo, hi in [("rank 1 to 100", 1, 100), ("rank 101 to 1,000", 101, 1000),
                               ("rank 1,001 to 10,000", 1001, 10000),
                               ("rank 10,001 and beyond", 10001, 10 ** 9)]:
            sel = (ranks >= lo) & (ranks <= hi)
            if not sel.any():
                continue
            profile.append(dict(collection=label, frequency_band=bucket,
                                environments=int(sel.sum()),
                                shared_environments=int((sel & is_shared).sum()),
                                shared_percent=round(100 * float((sel & is_shared).sum() / sel.sum()), 2),
                                sites=int(counts[present][sel].sum())))
    pd.DataFrame(profile).to_csv(OUT / "vocabulary_core_rank_profile.tsv", sep="\t", index=False)

    print(f"observed: {n_a:,} and {n_b:,} environments, {shared:,} shared, "
          f"Jaccard {jaccard:.4f}, shared-core site shares {share_a:.2f}% and {share_b:.2f}%")
    print(pd.DataFrame(rows).to_string(index=False))
    print("written: vocabulary_null_model.tsv, vocabulary_core_rank_profile.tsv")


if __name__ == "__main__":
    main()
