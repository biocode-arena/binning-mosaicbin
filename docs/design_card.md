# Design card: mosaicbin (binning-v2)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| MetaBAT2 | 0.245 | 0.214 |
| VAMB | 0.231 | 0.214 |
| SemiBin2 | 0.231 | 0.214 |
| QuickBin | 0.177 | 0.286 |
| CONCOCT | 0.364 | 0.286 |

QuickBin and CONCOCT explain the largest share of this tool's components alone (0.286).

## Outside the library

RUS is 0.286: the slot-weighted share of this tool's components whose method no reference tool uses.

The reference tools score 0.429 to 0.714 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: MetaBAT2 0.429, VAMB 0.625, SemiBin2 0.438, QuickBin 0.714, CONCOCT 0.500. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.143, textbook 0.143, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| distance | `distance/heuristic_distance/weighted_feature_distance/unlisted` | related_in_field | MetaBAT 2 (Kang et al. 2019) joins a tetranucleotide score and an abundance score in a weighted geometric mean with a weight set by the number of samples; the ontology method is a sum with hand-set weights. | bin.py:13-13; bin.py:14-14; bin.py:38-38; bin.py:40-40; bin.py:51-51; bin.py:52-52; bin.py:78-78; bin.py:100-100; bin.py:101-101; bin.py:102-102; bin.py:103-103 |
| clustering_core | `clustering_core/hierarchical_clustering/agglomerative/unlisted` | textbook | Agglomerative hierarchical clustering (standard cluster analysis). | bin.py:40-40; bin.py:41-41; bin.py:46-59; bin.py:47-47; bin.py:51-51; bin.py:52-52; bin.py:54-54; bin.py:55-55; bin.py:56-56 |

## Not measured

No unmapped items.

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v1, 263 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v1.
- Ontology: ontology_v2.yaml, version 2, sha256 5a37c13c698f.
- Reference library: binning_sota_v2 (MetaBAT2, VAMB, SemiBin2, QuickBin, CONCOCT).
- Prior-art file: prior_art_v2.yaml, version 2, status draft.
