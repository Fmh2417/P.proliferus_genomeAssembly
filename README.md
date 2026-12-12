# Analysis scripts for the *Paragonimus proliferus* genome study

Scripts used for the genome assembly, annotation, comparative genomics, and stage-resolved
transcriptomic analyses reported in the manuscript (iScience, ISCIENCE-D-26-11793).

## Before you run

All absolute paths have been replaced with `/path/to/` placeholders. To reproduce the analyses,
replace them with your own paths. Scripts were run on a Linux server with conda environments;
the environment name is given in the first line of most shell scripts (for example
`# conda activate genome_assembly`).

## Directory layout

| Directory | Analysis |
|---|---|
| `1_nextdenove` | NextDenovo assembly (v2.5.2) and BUSCO assessment |
| `2_Pilon` | Illumina-based polishing, four rounds (v1.24) |
| `3_purge_dups` | Purge_Dups (v1.2.6) and BUSCO |
| `4_Yahs` | YaHS Hi-C scaffolding (v1.2.2), juicer conversion, BUSCO |
| `5_Scaffold_filter` | Selection of the 11 pseudo-chromosomes, Hi-C contact map (juicer, HiCExplorer), BUSCO |
| `5_blobtools` | BlobTools contaminant screening |
| `6_BUSCO_comp` | BUSCO comparison across species and summary figure |
| `6_Repeat_2` | RepeatModeler/RepeatMasker (v4.1.7p1), Kimura divergence, repeat landscape, TE distance to TSS |
| `7_RNA_align` | HISAT2 (v2.2.1) alignment of RNA-seq reads |
| `8_Augustus`, `8_Snap`, `8_braker3` | *de novo* gene prediction (BRAKER3 v3.0.8, SNAP) |
| `8_Blast` | Homology evidence: tBLASTn against four *Paragonimus* proteomes and Swiss-Prot, GeneWise refinement |
| `8_Stringtie`, `8_Trinity` | StringTie (v3.0.1) and Trinity (v2.1.1) transcript assembly, Salmon (v0.6.0) quantification, Exonerate, PASA |
| `9_EVM` | EVidenceModeler (v2.1.0) integration, PASA refinement, model filtering |
| `10_PASA` | PASA (v2.5.3) annotation update and format conversion |
| `13_PhastCons` | LASTZ (v1.04.45) alignment, multiz, phastCons conservation scores, conservation-based enrichment |
| `14_GeneAnnotation` | Final annotation (EVM model 7): GFF/GTF construction, eggNOG-mapper, InterPro, NR and Swiss-Prot annotation |
| `15_OrthoFinder` | OrthoFinder (v2.5.5), IQ-TREE, MCMCTree divergence times |
| `16_DiffGenes` | featureCounts and limma-voom differential expression, Mfuzz clustering, PCA |
| `17_CAFE` | CAFE5 (v5.1.0) gene family expansion (7- and 10-species), error model, enrichment, C01A S2-subsite analysis |
| `19_host` | SignalP 6.0, TMHMM, MEROPS annotation, secreted protein intersection, phylogeny of OG0000005 and OG0000009 |
| `20_LTR_geneFamily` | Association between young LTRs and expanded gene families |
| `circleplot` | Genome circle plot (GC content, repeat density) |

## Analysis flow

1. **Assembly** — NextDenovo with PacBio HiFi reads, four rounds of Pilon polishing with Illumina
   reads, Purge_Dups, then YaHS scaffolding with Hi-C data. The 11 largest scaffolds are renamed
   to `Chr1`–`Chr11` (`5_Scaffold_filter/pick_scaffold.sh`).
2. **Quality assessment** — BUSCO (eukaryota_odb12) at each step and BlobTools screening.
3. **Repeat annotation** — RepeatModeler library, RepeatMasker soft-masking, Kimura divergence
   landscape, and distance of young versus old TEs to the nearest TSS.
4. **Gene prediction** — RNA-seq alignment (HISAT2), transcript assembly (StringTie, Trinity +
   Salmon), homology evidence (tBLASTn + GeneWise), *de novo* prediction (BRAKER3, SNAP, AUGUSTUS),
   integration by EVidenceModeler, then PASA refinement.
5. **Functional annotation** — eggNOG-mapper, InterPro, NR, Swiss-Prot, and four *Paragonimus*
   proteomes.
6. **Comparative genomics** — OrthoFinder orthogroups and species tree, MCMCTree divergence times,
   CAFE5 expansion/contraction (with and without the error model), LASTZ + multiz + phastCons
   conservation analysis.
7. **Transcriptomics** — featureCounts, TMM/voom normalization, limma differential expression,
   Mfuzz soft clustering, PCA.
8. **Secreted peptidases** — SignalP, TMHMM, MEROPS, intersection with expanded families
   (OG0000005, OG0000009), and S2-subsite residue analysis.

## Notes

- Scripts whose output is generated automatically by a pipeline are not included: NextDenovo
  per-step job scripts (`*.sh.work/`), multiz `roast.sh`, and the per-chromosome LASTZ scripts
  produced by `generatecode.R` in each `*_split_runcode` directory.
- Some scripts contain commented-out earlier commands kept as a record of the settings tried.
- Scripts in `17_CAFE/Annotation_7_7spe` and `17_CAFE/Annotation_7_10spe` correspond to the
  seven-species (main text) and ten-species (phylogeny) analyses, respectively.
