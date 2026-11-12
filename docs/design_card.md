# Design card: strandline (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.710 | 0.604 |
| clair3 | 0.602 | 0.521 |
| deepvariant | 0.600 | 0.500 |
| gatk | 0.436 | 0.375 |
| freebayes | 0.481 | 0.354 |

bcftools explains the largest share of this tool's components alone (0.604).

## Outside the library

RUS is 0.146: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 7 unmapped items as explained gives RUS 0.135; counting them as unexplained gives 0.417.

The reference tools score 0.083 to 0.333 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.146, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| phasing | `phasing/read_based_phase_inference/local_read_haplotagging/unlisted` | published_in_field | DeepVariant introduces an approximate method that tags long reads with a haplotype locally, without first calling variants (Kolesnikov et al. 2024). | caller.cpp:423-448; caller.cpp:437-448; caller.cpp:442-448 |
| variant_filtering | `variant_filtering/rule_filters/strand_and_position_bias_tests/unlisted` | published_in_field | The GATK recalibration of DePristo et al. (2011) uses strand bias as an annotation, and the protocol of Van der Auwera et al. (2013) uses annotations such as FS, MQRankSum and ReadPosRankSum; Pinto et al. (2026) describe a samtools strand-bias filter and VarScan2 filters on strand support and read position; the VarScan manual lists a strand filter that ignores variants with more than 90 percent support on one strand. | caller.cpp:931-934; caller.cpp:979-982 |
| representation_and_merging | `representation_and_merging/allele_composition/primitive_decomposition/unlisted` | published_in_field | vcflib vcfallelicprimitives splits a record with several primitive events into single events (Garrison et al. 2022); bcftools norm -a decomposes complex variants, for example MNVs into SNVs (bcftools manual). | caller.cpp:693-739; caller.cpp:725-735 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_and_base_quality | Illumina SNP qualities are capped using a per-read noise estimate from uncommon mismatches in sufficiently covered aligned positions, after the initial quality filter and without rebuilding candidate counts. | No family/method fits literally: empirical_base_quality_recalibration requires covariate-based recalibration with known variant exclusion, whereas alignment_aware_base_quality requires an alignment HMM; neither describes this mismatch-derived cap. |
| read_and_base_quality | Ordinary observations retain one highest-quality observation per read name and discard near-tied conflicting alleles, cluster observations sum same-name alignment costs, and ONT run observations retain the highest-MAPQ record per name. | No family/method fits: the fragment_evidence method specifically reconciles overlapping mates with agreement-based quality increases and disagreement-based decreases, rather than these name-level selection, conflict rejection and cost-aggregation rules. These are not coverage thinning or same-strand dependency coefficients. |
| candidate_discovery | The ONT route enumerates eligible reference homopolymers and proposes length alternatives around the reference length and around supported observed lengths before diploid run-length scoring. | No family/method fits the reference-context and length-neighborhood proposal mechanism; unlike allele_count_and_fraction_threshold, it can propose unobserved length alleles, and it uses neither an activity score nor a learned selector. |
| local_haplotype_construction | Illumina clipped-read rescue uses base-quality-weighted affine alignment to the reference alone and updates accepted alignment spans, events and pileup evidence. | No family/method fits this local reference-only realignment: realignment_to_candidate_haplotypes requires alternate candidate sequences, while repeat_aware_read_realignment requires repeat-dependent gap penalties, absent from this rescue alignment. |
| local_haplotype_construction | Candidate haplotypes are synthesized by applying nonoverlapping proposed edits to reference sequence, using exhaustive subsets for small variant sets and compatible read-signature combinations for larger sets. | No family/method fits: this is neither de Bruijn assembly nor MSA consensus, and read_allele_windows requires literal multi-base sequences observed in reads rather than synthetic edit subsets and combinations that need not occur together in any single read. |
| read_likelihood | Cluster read-to-haplotype likelihoods exponentiate relative minimum alignment costs, combine same-name costs and mix the results with mapping and platform/context error floors. | No family/method fits the core score-derived likelihood: pair_hmm_read_haplotype sums over alignment paths, whereas these costs use a minimum, and base_quality_error_model describes a product of discrete base-observation probabilities. The repeat-dependent error-floor aspect is already mapped under indel_error_model. |
| variant_filtering | Cluster results suppress SNP-only records in specified platform or winning-haplotype cases, replace pre-existing SNP calls when a non-ONT cluster selects an indel, and suppress single-anchor fallback after a successful cluster attempt even if its calls fail output filters. | No family/method fits these call-set arbitration and conditional suppression rules: they are not annotation-value thresholds, model-quality thresholds, bias tests or learned rescoring, and they do not merge alternative alleles into records. |

No absent slots.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 161 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
