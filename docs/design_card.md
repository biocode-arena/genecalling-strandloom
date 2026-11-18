# Design card: StrandLoom (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.390 | 0.319 |
| pyrodigal-meta | 0.543 | 0.458 |
| pyrodigal | 0.635 | 0.597 |
| fraggenescan | 0.190 | 0.139 |
| prodigal | 0.591 | 0.542 |
| phanotate | 0.353 | 0.306 |
| glimmer3 | 0.457 | 0.347 |
| balrog | 0.337 | 0.319 |

pyrodigal explains the largest share of this tool's components alone (0.597).

## Outside the library

RUS is 0.347: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 5 unmapped items as explained gives RUS 0.347; counting them as unexplained gives 0.451.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.347, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| model_training | `model_training/self_training_on_input/heuristic_seed_model/unlisted` | published_in_field | GeneMarkS starts from heuristic Markov models of coding and non-coding regions and GeneMarkS-2 uses only its heuristic models in the first iteration, before the species-specific model exists. | composition.hpp:8-29; composition.hpp:32-45; caller.cpp:127-142 |
| model_training | `model_training/self_training_on_input/cluster_then_retrain/unlisted` | published_in_field | Glimmer-MG groups metagenomic sequences by likely source organism and retrains its models within each cluster, as is done in iterative schemes for whole genomes. | cluster.hpp:11-24; cluster.hpp:99-102; caller.cpp:151-158 |
| translation_initiation | `translation_initiation/upstream_motif_models/learned_motif_matrix_with_spacer/unlisted` | published_in_field | GeneMarkS derives a position weight matrix for the RBS with a Gibbs sampler (the sampler itself is from Lawrence and colleagues, title only checked), GeneMarkS-2 runs GibbsL to get a frequency matrix and a spacer length distribution, Glimmer3 refines an ELPH weight matrix from predicted upstream regions, and MetaGeneAnnotator learns species-specific RBS models (abstract). | starts.hpp:129-150; starts.hpp:76-81 |
| gene_selection | `gene_selection/local_selection/greedy_overlap_resolution/maximum_overlap_greedy` | published_in_field | Glimmer2 resolves overlaps with rules on ORF lengths, scores and the IMM score of the overlap (as quoted in the Glimmer3 paper), and Orphelia selects genes greedily with a maximal overlap of 60 bp. | caller.cpp:171-181; overlap.hpp:108-112; overlap.hpp:140-148 |
| genetic_code_and_errors | `genetic_code_and_errors/translation_table_choice/block_wise_recoding_detection/unlisted` | published_in_field | MgCod finds genomic blocks with distinct stop codon recoding at the same time as it predicts protein-coding regions in phage genomes. | genetic_code.hpp:97-101; genetic_code.hpp:128-142; genetic_code.hpp:171-189; dna.hpp:53-60 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| coding_model | The fitted score takes the better of native and background-shrunk coding emissions, allowing the native score to use fitted high or low synonymous GC-ending preferences. | no family/method fits |
| coding_model | Local triplet composition and stop mass adjust the fitted coding emissions relative to the group background. | no family/method fits |
| coding_model | Observed terminal-codon usage relative to background and a separate open-end score contribute to candidate coding scores. | no family/method fits |
| coding_model | The local prevalence of each strand among prior calls supplies a strand log-odds term for an individual candidate. | no family/method fits |
| coding_model | Inside a primary CDS, overlap recovery scores an alternative frame against a null conditioned on the primary amino-acid classes and relative frame and strand. | no family/method fits |

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6.2-astra, prompt version extraction_v2, 110 anchors checked against the source.
- Mapper: gpt-6.2-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
