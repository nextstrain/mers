We gratefully acknowledge the authors, originating and submitting laboratories of the genetic sequences and metadata shared via NCBI GenBank. This work is made possible by the open sharing of genetic data by research groups from around the world.

Please note that although data generators have generously shared data in an open fashion, that does not mean there should be free license to publish on this data. Data generators should be cited where possible and collaborations should be sought in some circumstances. Please try to avoid scooping someone else's work. Reach out if uncertain.

### Builds and methodology

This repository provides two phylogenetic builds for Middle East respiratory syndrome coronavirus (MERS-CoV), aligned to reference `NC_019843.3` (HCoV-EMC/2012):

* **Full genome** (`nextstrain.org/mers/genome`): Near-complete MERS-CoV genomes (≥70% coverage of the 30.1 kb genome).
* **Spike gene** (`nextstrain.org/mers/spike`): Spike (`S`, 4,062 bp) sequences (≥80% coverage), which incorporate additional partial-genome submissions beyond the full-genome dataset and provide focused resolution of spike evolution and receptor-binding domain substitutions.

#### Interpretive caveats

* **Recombination:** MERS-CoV undergoes frequent recombination within dromedary camel reservoirs. These initial builds infer a single phylogenetic tree per target without explicitly partitioning recombinant blocks; branch lengths and deep topologies should be interpreted with this in mind.
* **Host and geographic reconstruction:** Ancestral host (`Camel` vs. `Human`) and geographic states (`region`, `country`) are currently estimated using discrete trait analysis (DTA / mugration in TreeTime). Because human cases are heavily oversampled relative to camel infections and humans act largely as a transient sink host, DTA can underestimate camel-to-human spillover frequency and misassign deep internal nodes to humans. Future iterations aim to incorporate structured coalescent host modeling following [Dudas et al. (2018)](https://bedford.io/pdfs/papers/dudas-mers-structure.pdf).

### Curated data

We curate sequence data and metadata from NCBI GenBank as the starting point for our analyses. Once automated ingest is live, curated sequences and metadata will be available as flat files at:

* [data.nextstrain.org/files/workflows/mers/sequences.fasta.zst](https://data.nextstrain.org/files/workflows/mers/sequences.fasta.zst)
* [data.nextstrain.org/files/workflows/mers/metadata.tsv.zst](https://data.nextstrain.org/files/workflows/mers/metadata.tsv.zst)

---

Screenshots may be used under a [CC-BY-4.0 license](https://creativecommons.org/licenses/by/4.0/) and attribution to nextstrain.org must be provided.
