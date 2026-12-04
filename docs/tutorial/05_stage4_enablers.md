# 05 Stage 4, enablers

![Stage 4 workflow](../figures/stage4_workflow.png)

Stage 4 determines, for every candidate, when its open reading frame (ORF) appeared and whether the mutation that opened
it can be placed on the tree. Working on the stage 3 alignment of each candidate, it finds

- the **ORF node**, the oldest ancestor in an unbroken run of ancestors that carry the ORF, namely a reading frame that
  begins at a start codon and runs in the candidate's frame, unbroken by a stop codon or a frameshift, over at least 80%
  of the candidate's CDS;
- the **synteny node**, the oldest ancestor in which at least 40% of the CDS is aligned;
- the **disablers**, frameshifting deletions and insertions and premature stop codons shared by consecutive ancestors,
  which break the ORF in older sequences. Removing a disabler is what opened the ORF, so a disabler seen from the young
  side is an **enabler**.

A candidate is a **DNG** when its enablers sit on the parent and the grandparent of the ORF node and are corroborated by
extant genomes, and a **PDNG** (putative de novo gene) otherwise. Candidates whose ORF also exists in an ancestor
outside the Brassicaceae are removed.

The ancestral sequences come from the Progressive Cactus alignment. For the published catalog, stage 4 first refined
them with IQ-TREE 3 (step 1b): wherever IQ-TREE reconstructs an ancestral base with a posterior probability of at least
0.95, that base replaces the Cactus base, while gaps and the root sequence stay as Cactus placed them. The example runs
the same way.

## The example

`4_enablers/example_data/workdir/` is the stage 4 input of the seven tutorial genes, in the layout stage 4 expects, as
`stage3_to_stage4.py` wrote it from the stage 3 example of [04](04_stage3_alignment_extraction.md).

```
workdir/
  brassicaceae_23species_LINGUA_results/athaliana_stage3_alignments/   the 7 step 9 alignments of stage 3
  stops_dir/Athaliana_DNG_45k_cds_stop_codon_summary.tsv               stage 3 step 13 table of those alignments
  indels_dir/Athaliana_DNG_45k_cds_indels_summary.tsv                  stage 3 step 14 table
  coordinates_alignments_all_species/Athaliana_DNG_45k_cds_all_species_summary.tsv   stage 3 step 17, first 5 columns
  clsgs_45k_1line/Athaliana.faa                                        the 7 candidate proteins
```

Stage 4 finds the alignment folder and the two tables of a species by their content (the alignment and row names start
with the species name, here `Arabidopsis_thaliana_`), so what matters in the names is the file suffixes
(`_stop_codon_summary.tsv`, `_indels_summary.tsv`, `_all_species_summary.tsv`) and the short species prefix that starts
the protein file name (`Athaliana`). Step 2 turns the alignments into the gap-free folder `athaliana_stitched_nogaps`,
the name `4_enablers/data/species.tsv` lists for the species. `logs/stage4_inputs.tsv` shows what stage 4 found for
every species.

## Run

```bash
mkdir -p tutorial_runs
cp -r 4_enablers/example_data/workdir tutorial_runs/stage4
LINGUA_OPTIONS=4_enablers/presets/method_options_brassicaceae_20261202.json ONLY=athaliana REMOVE_LIST= \
  bash 4_enablers/run_pipeline.sh tutorial_runs/stage4 2 9
```

- `LINGUA_OPTIONS` chooses the rules of the published catalog, which are the default rules plus the IQ-TREE ancestral
  bases. IQ-TREE 3 (`iqtree3`) comes with the tutorial environment; set `IQTREE` to use another executable.
- `2 9` runs steps 2 to 9. Step 1 unpacks the older zip archives of stage 3 and is not needed here, but step 1b
  (IQ-TREE) runs whenever step 1 or step 2 runs, so it runs first.
- `ONLY=athaliana` restricts the steps that need each species' proteins (4, 4b, 7c, 7d and 7e) to *A. thaliana*, the
  only species in the example. Without it step 4 stops at the first species with no input.
- `REMOVE_LIST=` (empty) keeps every locus, because stage 2 already removed the ones with domain or TE evidence.

The run takes about ten seconds, most of it IQ-TREE, and ends with `Done (steps 2-9).` Its log reports the IQ-TREE step
as `built 7 alignments; ancestral bases 42,272, replaced (PP >= 0.95) 326, ...`.

## Check that it worked

```bash
D=tutorial_runs/stage4/stage4_final/nodes_summary_by_species
for f in athaliana_nodes_summary_filtered.tsv athaliana_conserved_orf_removed.tsv; do
  cmp "$D/$f" "4_enablers/example_data/expected/$f" && echo "$f OK"
done
cut -f1,2,6,7 $D/athaliana_nodes_summary_filtered.tsv
```

```
geneID        ORF_Node                       Enablers_Nodes  Gene_type
AT1G31835.2   Arabidopsis_thaliana-specific  N6|N9           DNG
AT2G32275.1   Arabidopsis_thaliana-specific  N6|N9           DNG
AT3G30720.1   Arabidopsis_thaliana-specific  NA              PDNG
AT4G24920.2   N9                             N4|N6           PDNG
AT4G39403.1   N9                             N4|N6           PDNG
AT5G39570.2   N6                             N3|N4           DNG
```

The rows are identical, in every column, to those of the published catalog (Zenodo
[10.5281/zenodo.24765900](https://doi.org/10.5281/zenodo.24765900)) for these genes, and the IQ-TREE step rewrites the
seven alignments exactly as it did in that run.

If you ran stage 3 and `stage3_to_stage4.py` on page 04, run stage 4 on that folder as well. The final table is the
same.

```bash
LINGUA_OPTIONS=4_enablers/presets/method_options_brassicaceae_20261202.json ONLY=athaliana REMOVE_LIST= \
  bash 4_enablers/run_pipeline.sh tutorial_runs/stage4_from_stage3 2 9
D=tutorial_runs/stage4_from_stage3/stage4_final/nodes_summary_by_species
cmp $D/athaliana_nodes_summary_filtered.tsv 4_enablers/example_data/expected/athaliana_nodes_summary_filtered.tsv && echo OK
```

## Reading the result gene by gene

The classification is built up over steps 7 to 7i, and each step leaves its table behind, so the fate of a gene can be
followed through the run.

| Gene | What happens |
|---|---|
| *PLDRP1* (AT5G39570.2) | ORF at N6; a 2-bp insertion after coding position 1042 and a premature stop at position 547 place the enablers at N3 and N4, the grandparent and parent of N6; DNG at every step |
| AT1G31835.2 | ORF only in *A. thaliana*; enablers at N9 and N6; DNG at every step |
| *TWISTED1* (AT2G32275.1) | ORF only in *A. thaliana*, because the other species and the ancestors carry a 1-bp insertion after position 67 (page 04); enablers at N9 and N6; DNG at every step |
| *QQS* (AT3G30720.1) | ORF only in *A. thaliana*, but no disabler can be placed; PDNG from step 7 on |
| *POLARIS* (AT4G39403.1), AT4G24920.2 | ORF at N9 with enablers at N6 and N4; DNG up to step 7g (`stage4_rules/`, `stage4_optionB/`), then PDNG at step 7i |
| AT1G18975.1 | ORF also in N1, the ancestor of the Brassicaceae and the Cleomaceae; step 7 leaves it out, because loci with an ORF node at N0 to N3 are not classified |

Indel positions are coding positions of the *A. thaliana* CDS. A deletion is reported at its first missing position
and an insertion as a negative number, -p for bases inserted after position p, so the final table gives `-1042` for the
*PLDRP1* insertion and `-67` for the *TWISTED1* one (`Indels_event_RefPos`).

Step 7i asks whether parsimony on the extant species alone, without the reconstructed ancestors, puts the intact state
at the ORF node for every enabler event. Its log, `athaliana_parsimony_pdng.log`, lists each event with the extant
species that carry it and those whose state is unknown (missing data); the other extant species are aligned there and
lack the event. For *POLARIS*, the indel at position 2 gives `not_intact`, and for AT4G24920.2 the stop at position 1
(a start codon lost) does, so both become PDNGs; for *PLDRP1*, *TWISTED1* and AT1G31835.2 every event gives `intact` and
they stay DNGs.

## Output

| File or folder | What it holds |
|---|---|
| `iqtree_ancestors/` | step 1b, the IQ-TREE runs and `tables/conf_bl_replacements.tsv`, the number of bases replaced, and kept where IQ-TREE disagreed at lower probability, per alignment and ancestor |
| `cdngs_tblastn_results/` | step 4 and 4b, ORF presence in every species and ancestor and the ORF node |
| `synteny_40perc/` | step 5, synteny per species and ancestor and the synteny node |
| `indels_dir/`, `stops_dir/` | the event tables after steps 5a to 6c, with every removed event and why |
| `stage4_rules/`, `stage4_optionB/` | the classification after step 7 and after step 7f |
| `stage4_final/nodes_summary_by_species/<sp>_nodes_summary_filtered.tsv` | **the final classification**, one row per locus (columns below) |
| `stage4_final/.../<sp>_evidence.tsv` | the evidence behind every enabler node (step 7d) |
| `stage4_final/.../<sp>_older_orf_pdng.log`, `<sp>_parsimony_pdng.log` | why step 7h or 7i turned a DNG into a PDNG |
| `brassicaceae_species_totals.tsv`, `brassicaceae_DNGs_by_age.tsv`, `brassicaceae_all_gene_types.tsv` | step 8, counts by species and by node |
| `logs/method_options_used.json` | the rules of this run |

The main columns of the final table are `ORF_Node`, `Synteny_Node`, `Indels_Node` and `Stops_Node` (nodes carrying disablers),
`Enablers_Nodes` (the two enabler nodes, older first), `Gene_type` and `ORF-Enablers_Node_dist` (the number of steps
along the lineage from the ORF node to the younger enabler node, 1 when that node is the parent of the ORF node, as in
every DNG).

## On your own data

- One stage 3 run per reference species, each copied into the same work folder with `scripts/stage3_to_stage4.py`, then
  stage 4 from step 2 with `ONLY` listing those species.
- For another clade, write a new tree configuration with `scripts/make_tree_config.py` and a new `species.tsv`, and point
  `LINGUA_CONFIG`, `TREE` and `SPECIES_TSV` at them (see [07 Your own clade](07_your_own_clade.md)).
- Without `LINGUA_OPTIONS`, stage 4 runs the default rules (`4_enablers/data/method_options.json`), which are those of
  the published catalog except for the IQ-TREE step: the ancestral sequences stay as Cactus reconstructed them. Other
  rule sets are in `4_enablers/presets/`; every option is described in the stage README.

Stage README, [`4_enablers/README.md`](../../4_enablers/README.md).
Next, [06 Births and deaths](06_stage5_birth_death.md).
