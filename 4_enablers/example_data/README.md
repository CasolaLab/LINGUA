# Stage 4 example data

`workdir/` is the stage 4 input of the seven tutorial genes (see [`docs/tutorial/05_stage4_enablers.md`](../../docs/tutorial/05_stage4_enablers.md)),
as `scripts/stage3_to_stage4.py` writes it from the stage 3 example (`3_alignment_extraction/example_data/`), namely the
step 9 alignments, the step 13 stop and step 14 indel tables, the first five columns of step 17 and the candidate
proteins of the seven loci.
`expected/` holds the output of
`LINGUA_OPTIONS=4_enablers/presets/method_options_brassicaceae_20261202.json ONLY=athaliana REMOVE_LIST= bash 4_enablers/run_pipeline.sh <workdir> 2 9`
(IQ-TREE 3.1.4 for step 1b). Its `stage4_final` rows equal, in every column, those of the published catalog (LINGUA
v1.3.0; Zenodo [10.5281/zenodo.24765900](https://doi.org/10.5281/zenodo.24765900)) for these genes, and step 1b rewrites
the seven alignments byte for byte as it did in that run. AT1G18975.1 has its ORF node at N1, so step 7 leaves it out
and `athaliana_conserved_orf_removed.tsv` (step 7c) is empty.
