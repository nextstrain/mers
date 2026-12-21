We gratefully acknowledge the authors, originating and submitting laboratories of the genetic sequences and metadata shared via NCBI GenBank. This work is made possible by the open sharing of genetic data by research groups from around the world.

Please note that although data generators have generously shared data in an open fashion, that does not mean there should be free license to publish on this data. Data generators should be cited where possible and collaborations should be sought in some circumstances. Please try to avoid scooping someone else's work. Reach out if uncertain.

### Methodology

This build tracks Middle East respiratory syndrome coronavirus (MERS-CoV) full genomes (≥70% coverage of the 30,119 bp reference `NC_019843.3`, `HCoV-EMC/2012`).

#### Interpretive caveats

* **Recombination & non-recombining clusters:** MERS-CoV undergoes frequent recombination within dromedary camel reservoirs, which disrupts deep phylogenetic relationships across multi-year Arabian Peninsula lineages. To avoid showing spurious deep branching order across recombination events, this build partitions the alignment into non-recombining clusters (via recursive long-range 4-gamete and Fitch Consistency Index splitting followed by cross-block divergence-uniformity compatibility merging), infers an independent maximum-likelihood tree per cluster rooted to the ancestral root sequence, dates all clusters jointly under a shared molecular clock, and hides the basal polytomy branches connecting independent clusters (ordered with more recent clusters toward the top). Cluster assignments are available under the **`Non-recombining cluster`** coloring and filter.
* **Host population structure:** Ancestral host states (`Camel` vs. `Human`) and spillover transitions (`Camel → Human` branch labels) are inferred using a fixed-tree 2-deme unidirectional structured coalescent (MASCOT ODEs; [Müller et al., 2018](https://doi.org/10.1093/molbev/msy186)), modeling strictly unidirectional spillover from the dromedary camel reservoir into transient human transmission chains following [Dudas et al. (2018)](https://bedford.io/pdfs/papers/dudas-mers-structure.pdf). Global camel/human effective population sizes and backward spillover rate are jointly fit by maximum likelihood across the non-recombining cluster timetrees, followed by exact inhomogeneous forward-backward marginal posteriors at every node. Along each inferred `Camel → Human` branch, a unary spillover node is placed at the exact continuous-time MAP crossover where *P*(Camel) = 0.5 (equal to the conditional posterior median jump time, with its 95% credible interval) so long terminal human branches display the earlier camel portion and recent human spillover segment accurately. Because this conditions on fixed TreeTime cluster timetrees rather than jointly sampling trees and branch lengths as in full BEAST2 MASCOT, ancestral host assignments and spillover boundaries are robust while raw effective population size parameters reflect TreeTime's branch-length scale.
* **Geographic reconstruction:** Ancestral geographic states (`region`, `country`) are estimated using discrete trait analysis (DTA / mugration in TreeTime). Travel-associated human cases are annotated by their location of acquisition (from GenBank `/note`, `/isolation_source`, and WHO/published outbreak reports), with the country of sampling preserved in `sampling_country`.

### Curated data

We curate sequence data and metadata from NCBI GenBank as the starting point for our analyses. Once automated ingest is live, curated sequences and metadata will be available as flat files at:

* [data.nextstrain.org/files/workflows/mers/sequences.fasta.zst](https://data.nextstrain.org/files/workflows/mers/sequences.fasta.zst)
* [data.nextstrain.org/files/workflows/mers/metadata.tsv.zst](https://data.nextstrain.org/files/workflows/mers/metadata.tsv.zst)

---

Screenshots may be used under a [CC-BY-4.0 license](https://creativecommons.org/licenses/by/4.0/) and attribution to nextstrain.org must be provided.
