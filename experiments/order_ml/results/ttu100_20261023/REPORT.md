# Reference-trained order ML on the frozen 100 mixtures

The prespecified specificity union improved F1, with an observed precision tradeoff.

This is the order-only experiment on `experiment/order-ml100-20261023`.
Primary new method: `z_plus_ml_specificity`, fixed before mixture inference.
Existing family/genus outputs and their broad search admissions were not rerun or changed.

| Method | TP | FP | FN | Precision | Recall | F1 | Exact sets /100 | Rescued Z FN | New FP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| z_only | 428 | 4 | 47 | 99.074% | 90.105% | 0.9438 | 65 | 0 | 0 |
| ml_balanced | 421 | 4 | 54 | 99.059% | 88.632% | 0.9356 | 47 | 37 | 4 |
| z_plus_ml_balanced | 465 | 8 | 10 | 98.309% | 97.895% | 0.9810 | 82 | 37 | 4 |
| ml_specificity | 414 | 2 | 61 | 99.519% | 87.158% | 0.9293 | 43 | 33 | 2 |
| z_plus_ml_specificity | 461 | 6 | 14 | 98.715% | 97.053% | 0.9788 | 80 | 33 | 2 |

The union cannot lose existing Z true positives. ML-only rows can remove old calls. A rescue is a sample–order presence event; repeated species from the same order count once. Precision measures correctness of positive calls, whereas recall measures recovery of true orders.

| Subset | Method | Samples | Precision | Recall | F1 | Exact sets |
|---|---|---:|---:|---:|---:|---:|
| genus_development10 | z_only | 10 | 100.000% | 89.362% | 0.9438 | 6 |
| genus_development10 | z_plus_ml_specificity | 10 | 100.000% | 95.745% | 0.9783 | 8 |
| other90 | z_only | 90 | 98.974% | 90.187% | 0.9438 | 59 |
| other90 | z_plus_ml_specificity | 90 | 98.578% | 97.196% | 0.9788 | 72 |
| components3 | z_only | 40 | 96.581% | 97.414% | 0.9700 | 33 |
| components3 | z_plus_ml_specificity | 40 | 95.000% | 98.276% | 0.9661 | 32 |
| components6 | z_only | 40 | 100.000% | 94.231% | 0.9703 | 29 |
| components6 | z_plus_ml_specificity | 40 | 100.000% | 97.596% | 0.9878 | 35 |
| components10 | z_only | 20 | 100.000% | 78.808% | 0.8815 | 3 |
| components10 | z_plus_ml_specificity | 20 | 100.000% | 95.364% | 0.9763 | 13 |

## Reference fitting and held-out checks

Fresh reference-only trees: 50. Whole-order split: 16 fitting, 10 calibration, 10 test, 18 anchor-only orders. Fitting: 32 species, 7740 rows including 1548 nearest-candidate negatives after removing the entire true order. Held-out calibration/test species: 21/21.

| Fixed point | Threshold | Calibration known recall | Calibration absent rejection | Test known recall | Test absent rejection |
|---|---:|---:|---:|---:|---:|
| balanced | 0.75 | 81.0% | 95.2% | 57.1% | 85.7% |
| specificity | 0.82 | 71.4% | 100.0% | 42.9% | 90.5% |

Thresholds use only the reference calibration orders. Both reference and mixture acceptance require at least three distinct genes for the same order. Reference absent rejection is the fraction of species for which no wrong order reaches that quorum. It is not a per-fragment average and is not a guarantee of mixture precision. Reference profiles use seven distance features and a species-weighted standardized logistic verifier; nearest-order selection precedes verification. The model score is a discriminative verifier score, not a calibrated probability of sample presence.

## Computation and provenance

Reference tree building: 0.19 minutes; entire fitting/calibration/test stage: 0.86 minutes. Per-mixture inference/audit wall time: median 3.70s, range 1.99–7.42s; summed sample wall times 0.106 hours. Sample wall times overlap; they must not be added to claim elapsed cohort time. Slurm accounting records queue/start/end times.

Checkpoint SHA256: `33cdcd483df7f29102fb3315648aff51cb87bdd68299a2785c816def5e7ff6ff`. Input tree hashes were checked against the original sealed run and rechecked before/after inference; all raw exon scores reproduce every output set. All 100 outputs were audited and sealed before this evaluation. Literal order labels are Table S1 column G, independently checked with openpyxl and workbook ZIP/XML locally; the workbook was not uploaded. See `PLAN.md`, `PROTOCOL.json`, `MODEL_FROZEN.json`, `PREDICTION_SEAL.json`, `EVALUATION_AUDIT.json`, and `artifacts/` for source, checkpoint, raw results and provenance.

One initial task (index 35) failed because an ID guard normalized both a raw query ID and its `_R_` orientation-prefixed counterpart to the same string. The repair normalizes reference IDs only and retains both distinct raw query leaves. Their support still counts once per gene. Only this failed sample was rerun; the other 99 predictions, checkpoint, thresholds, original inference source and all input trees were preserved. The original failure and repair code are retained in the raw archive and `RECOVERY.json`. No mixture accuracy was evaluated before this repair.

## Interpretation limits

This is a retrospective experiment on a known cohort whose earlier truth had already been inspected. The prior genus-development ten and other ninety are reported separately; neither is a new independent biological cohort. Whole-order holdout tests verifier transfer but shares a reference-only phylogenetic scaffold; source species may be in the reference panel. Filtering unnamed species and collapsing accessions changes the ML anchor library relative to Z; therefore this comparison tests the entire fixed ML path, not an isolated causal effect of logistic regression. A single known/absent reference pseudoquery has fewer opportunities for false quorums than a complex mixed sample, so high reference specificity can fail to transfer. The two thresholds were fixed before mixture scoring; no best-performing mixture threshold is selected here. These results do not establish family/genus accuracy after narrowing their candidate pools.
