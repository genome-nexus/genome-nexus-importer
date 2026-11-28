# v1.1 (grch38_ensembl111)

GRCh38 mskcc canonical transcript selection is now driven by [MANE v1.2](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.2/).
A gene with an entry in `isoform_overrides_at_mskcc_grch38.txt` still takes the transcript
listed there; a gene without one takes its MANE transcript (MANE Select, else MANE Plus
Clinical), and falls back to the previous "ensembl longest" selection only when it is not a
MANE gene. Genes are matched on HGNC id rather than symbol throughout, so a gene HGNC has
renamed since the Ensembl release was annotated still resolves.

| Gene | Old transcript | New transcript |
|------|---------------|----------------|
| **IGF1** | ENST00000337514.11 (MANE Select) | ENST00000307046.8 |

IGF1: ENST00000307046.8 is an exact match to the clinical transcript. The MANE transcript has
a different exon 4 sequence with no curated variants, though it does carry a longer 3' UTR
containing one ClinVar pathogenic variant.

1,325 other genes changed because they now take their MANE transcript, and a further ~1,800
changed because gene lookup is now done by Ensembl gene id instead of by symbol (which could
previously resolve to an alternate/patch gene record sharing the same symbol). Agreement
between the generated `ensembl longest` pick and MANE Select rose from 92.9% to 99.8%.

### CDKN2A

CDKN2A's two reading frames are now carried in the data rather than hardcoded in Genome Nexus.
**The default is unchanged: p14ARF.**

| | grch37_ensembl111 | grch38_ensembl111 |
|---|---|---|
| `mskcc_canonical_transcript` (default, p14ARF) | ENST00000579755.1 | ENST00000579755.2 |
| `mskcc_canonical_transcript_additional` (p16INK4A) | ENST00000304494.5 | ENST00000304494.10 |

Both frames are marked canonical during annotation, as before -- what changed is only that the
second one now comes from the data instead of a hardcoded transcript id in
`EnsemblRepositoryImpl`. The default is decided by row order in
`isoform_overrides_at_mskcc_grch3{7,8}.txt` -- the p14 row is first, and carries a note saying so.

A new input file, `common_input/transcript_alias_symbols.txt`, maps extra gene symbols to one
specific transcript of a gene. It generates a `canonical_transcript_alias` column so that a
lookup by any of `CDKN2Ap16`, `CDKN2Ap16INK4A`, `p16INK4A`, `CDKN2Ap14`, `CDKN2Ap14ARF` or
`p14ARF` resolves to the right reading frame while still reporting `CDKN2A` as the hgnc_symbol.
The mapping is source-neutral: an alias names a reading frame, not an isoform override source.

See full GRCh38 mskcc isoform overrides [here](https://github.com/genome-nexus/genome-nexus-importer/blob/master/data/common_input/isoform_overrides_at_mskcc_grch38.txt).

# v1.0
We updated the GRCh37 mskcc isoform for each gene to align better with OncoKB, prioritizing clinically relevant and MANE transcripts ([Morales et al. 2022](https://www.nature.com/articles/s41586-022-04558-8)). We also added subversions for each transcript.

| Gene | Old transcript | New transcript |
|------|---------------|----------------|
| **ATXN7** | ENST00000295900 | ENST00000398590.3 |
| **CCNQ (FAM58A)** | ENST00000576892 | ENST00000406277.2 |
| **CDKN2A** | ENST00000304494 | ENST00000579755.1 |
| **CRLF2** | ENST00000381566 | ENST00000400841.2 |
| **GAB1** | ENST00000262994 | ENST00000262995.4 |
| **KBTBD4** | ENST00000395288 | ENST00000430070.2 |
| **MUTYH** | ENST00000372115 | ENST00000450313.1 |
| **NADK** | ENST00000341426 | ENST00000378625.1 |
| **PAX8** | ENST00000263334 | ENST00000429538.3 |
| **PGBD5** | ENST00000525115 | ENST00000391860.1 |
| **RBM10** | ENST00000329236 | ENST00000377604.3 |

See full GRCh37 mskcc isoform overrides [here](https://github.com/genome-nexus/genome-nexus-importer/blob/master/data/common_input/isoform_overrides_at_mskcc_grch37.txt).