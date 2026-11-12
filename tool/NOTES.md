# Binner notes

The extractor streams the FASTA in C++ and counts the 136 reverse-complement-collapsed 4-mers. The Python stage converts these counts to frequencies and scales each frequency by the square root of its length-weighted global mean. It uses each sample's mean depth from the depth table, transformed with `log1p`; absolute depth and the pattern across all samples both affect distance. Depth variance and the BAM manifest are not used. With one sample, the same algorithm uses that single depth dimension and sequence composition; zero-depth contigs are retained and are differentiated by composition where possible.

Contigs of at least 5 kb seed the clustering. A six-dimensional composition projection and the log depths find candidate neighbors in a k-d tree. Candidate links are checked using all 136 composition components and coverage, then processed in order with length-weighted centroids. Both centroids must meet composition and coverage distance limits before their clusters merge, which constrains chaining. A second pass joins coverage-matched cores with similar composition, allowing for local composition variation within a genome. Remaining contigs of at least 1 kb are assigned to a nearby compatible centroid, with a length-dependent tolerance for noisy composition. Unmatched contigs remain separate. Bins under 20 kb are omitted, unless no bin reaches that size; contigs under 1 kb are omitted. There are no marker genes, read-pair or assembly-graph links, and no GPU code. The method can fragment genomes with highly variable depth or composition and cannot reliably distinguish close strains without an informative coverage difference.

Build and test commands run from `work/`:

```sh
binner/build.sh
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams out-final.tsv 8
binner/run.sh ../dev/mini/contigs.fna one.tsv - out-one-final.tsv 8
binner/run.sh sim/contigs.fna sim/depth.tsv - sim-final.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
score_run=runpy.run_path('../score.py')['score_run']
for d,o in [('../dev/mini','out-final.tsv'),('../dev/mini','out-one-final.tsv'),('sim','sim-final.tsv')]:
 s=score_run(Path(d),Path(o),Path(d),None)
 print(o, {k:s[k] for k in ['failed','bins_high','bins_chimeric','n_bins_emitted','missing_pooled_pct','overshoot_pooled_pct','ari_bp']})
PY
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python synthetic_scale.py 100000
```

`one.tsv` was made locally from the first sample's mean and variance columns of the mini depth table. `sim/` was made locally by splitting mini contigs into shorter pieces, carrying their labels and perturbing their coverage slightly; it is a stress check, not an independent benchmark. The synthetic scaling check generated 100,000 feature vectors. These temporary development files are not required to run the tool. No external research sources or software implementations were used.
