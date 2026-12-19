# Reproducing the insertion benchmark

[AlphaGenome output terms](https://deepmind.google.com/science/alphagenome/output-terms) apply to derived outputs. By using this information you agree to those terms. See [data terms](../DATA_TERMS.md).

Run from the repository root after installing requirements.

    python revision/verify_tables.py
    python revision/Figure_1_Source.py

The first command reconstructs S19 from grouped frequencies, verifies S20 across the fixed loci and recomputes S21 using the strict effects in source_data/core400_complete.tsv. The second draws Figure 1 from the screening counts. The original scripts directory retains earlier figures.

## S19

sampling_counts.csv contains marginal value frequencies and joint stratum frequencies without individual genotypes or catalogue coordinates. Each column counts a separate population. Joint keys give length in bp (inclusive integer endpoints), repeat group, discovery ALT frequency (<0.01, 0.01 to <0.05, ≥0.05) and distance to nearest RefSeq TSS (<10 kb, 10 through 100 kb, >100 kb). VNTR-STR combines VNTR and simple repeats. A–D follow column order. Percentage-point gaps use unrounded proportions. Continuous quartiles use linear interpolation. No new sampling takes place. After reserving 33 GNRS loci, 540 lacked left and 425 lacked right reference flanks of 524,288 bp. The 67 extension loci were separate. The 100 robustness loci came from within the 400 core loci.

## S20

GLOBAL_CORE denotes strict scoring and ENSEMBLE denotes the fitted-member analysis. NO_COMMON_EXON means no shared scorable exonic support for that analysis. Overlap indicators equal one when a locus was available. Analysis-specific exclusions can overlap.

## S21

The exact-zero rule is primary. The earlier tolerance (absolute effect ≤ 1e-8 in either model) was reapplied retrospectively to signs only. All finite pairs contribute to ranks. Each bootstrap draw resamples 318 paired loci and reapplies the exclusion. Intervals use percentiles 2.5 and 97.5 from 10,000 draws, seed 20261011. Concordance is a fraction. Neither threshold defines biological significance.

## Configuration

The human API client 0.10.0 requested the AlphaGenome 1 ALL_FOLDS student, a single distilled model. FOLD_0 through FOLD_3 are teachers trained on different partitions. The remote build fingerprint was unavailable. Borzoi replicate 0 was the primary checkpoint. Replicates 0 through 3 shared test fold 3 and validation fold 4. The member comparisons cannot isolate the contribution of distillation or training partitions. See [AlphaGenome FAQ](https://www.alphagenomedocs.com/faqs.html) and [Borzoi weights](https://github.com/calico/borzoi).
