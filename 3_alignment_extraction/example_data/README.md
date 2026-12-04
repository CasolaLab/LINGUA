# Stage 3 example data

Seven *Arabidopsis thaliana* candidates of the run behind the published catalog (LINGUA v1.3.0, 32,210 lineage-specific
genes; Zenodo [10.5281/zenodo.24765900](https://doi.org/10.5281/zenodo.24765900)), used by the tutorial page
[`docs/tutorial/04_stage3_alignment_extraction.md`](../../docs/tutorial/04_stage3_alignment_extraction.md).

- `Arabidopsis_thaliana_tutorial.bed`, `Arabidopsis_thaliana_tutorial_cds.fna`, `species_tree.nwk` are the BED rows,
  CDS records and tree of the *A. thaliana* stage 3 run of 2026-12-02 that stage 4 of the published catalog read,
  restricted to the seven transcripts (12 exons). Gene-model preparation (`merge_micro_introns.py`,
  `rebuild_genome_orfs.py`) left these seven models unchanged.
- `step1/` holds that run's step 1 MAF extractions of the 12 exons (copied from the run, not regenerated).
- `hal2fasta_calls.jsonl` records the 933 queries that step 8d sent to `hal2fasta` when stage 3 (v1.3.0) was rerun on
  these seven loci with the full HAL file (`23species_test_LINGUA.hal`, 5.2 GB), each with the answer of the real
  `hal2fasta`. `hal2fasta_replay.py` answers the same queries from that record (`HAL=hal2fasta_calls.jsonl
  HAL2FASTA=<absolute path of hal2fasta_replay.py>`) and stops on any query it has not seen.
- `expected/` holds the output of that rerun for the seven loci, namely the step 8c, 8d, 9, 12, 13 and 14 files, the
  `step14_insertions.tsv` and `step17_all_species.tsv` rows. Its step 8d, 9, 12, 13 and 14 files and its step 14
  insertion, step 14 deletion-evidence and step 17 rows are identical to those of the published run, and running the
  example with the replayed queries reproduces them exactly.
