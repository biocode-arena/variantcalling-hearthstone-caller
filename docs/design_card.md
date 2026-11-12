# Design card: hearthstone-caller (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.611 | 0.700 |
| clair3 | 0.473 | 0.700 |
| deepvariant | 0.583 | 0.700 |
| gatk | 0.214 | 0.400 |
| freebayes | 0.455 | 0.500 |

bcftools, clair3 and deepvariant explain the largest share of this tool's components alone (0.700).

## Outside the library

RUS is 0.200: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.100; counting them as unexplained gives 0.333.

The reference tools score 0.083 to 0.333 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.200, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| genotype_model | `genotype_model/rule_based_genotyping/allele_fraction_rule/unlisted` | published_in_field | VarScan calls variants from thresholds for coverage, supporting reads, base quality and variant allele frequency (Koboldt et al. 2009); the manual lists minimum coverage, minimum supporting reads, minimum variant allele frequency and a p-value cut-off. | caller.cpp:743-745; caller.cpp:744-744; caller.cpp:788-799; caller.cpp:792-795; caller.cpp:795-795; caller.cpp:798-799 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_and_base_quality | For qualifying paired short-read records with an earlier mate start, evidence in an estimated overlap is suppressed without comparing mate bases or changing the retained mate's quality. | No family/method fits literally: overlapping_mate_reconciliation requires agreement-dependent raising or lowering of retained base quality as well as silencing one observation; coordinate-based suppression alone does not satisfy that method, and no general overlap-suppression method is listed. |
| read_and_base_quality | Missing base-quality values are replaced with a fixed quality before first-pass evidence filtering. | No family/method fits: fixed missing-quality imputation is neither empirical covariate-based recalibration nor alignment-HMM-based quality adjustment. The numerical replacement value is not itself a component. |
| genotype_model | After genotype assignment, QUAL is computed from an aggregate count log-likelihood contrast between a fixed-error null and an alternate fraction of one half, then clipped and rounded; it does not change the genotype or remove calls. | No family/method fits this standalone quality calculation. It is not a Bayesian genotype posterior, a Phred base-quality read-likelihood input, a learned rescorer or a confidence threshold. The genotype_model slot includes determination of quality, but its listed methods do not cover this aggregate score. |

Slots in which the mapping found no component: read_likelihood, phasing, variant_filtering.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 248 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
