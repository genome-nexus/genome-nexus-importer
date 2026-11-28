#!/usr/bin/env python3
"""Pick one canonical transcript per HGNC gene, for each isoform override source.

Gene resolution is done by *identifier* (Ensembl gene stable id, then HGNC id) before
falling back to symbol matching, because a symbol in the Ensembl data dump can be an
outdated name for a gene that HGNC has since renamed -- and, worse, GRCh38 assigns some
genes both a primary and an alternate/patch gene id that share the same symbol, so a
symbol-based lookup can silently pick the alternate gene's transcript.

For the mskcc column only, a gene that has no MSKCC isoform override but is a MANE gene
takes its MANE transcript (MANE Select, else MANE Plus Clinical). Everything else keeps
the historical "ensembl longest" selection.
"""
import pandas as pd
import numpy as np
import itertools
import argparse

# Recorded in the explanation column so a later MANE release bump is visible in the data.
MANE_SOURCE_SUFFIX = "MANE v1.2"
MANE_SELECT_EXPLANATION = "MANE Select ({})".format(MANE_SOURCE_SUFFIX)
MANE_PLUS_CLINICAL_EXPLANATION = "MANE Plus Clinical ({})".format(MANE_SOURCE_SUFFIX)


def normalize_version_string(x):
    if pd.isna(x):
        return None
    s = str(x).strip()
    if not s or s.lower() in {"nan", "none"}:
        return None
    if s.endswith(".0"):
        s = s[:-2]
    return s if s.isdigit() else None


def split_enst_id(enst):
    # split enst id, e.g. ENST00000123456.7 -> 'ENST00000123456','7'
    if enst is None or (not isinstance(enst, str) and pd.isna(enst)):
        return None, None
    s = str(enst).strip()
    if not s or s.lower() in {"nan", "none"}:
        return None, None
    if "." in s:
        b, v = s.split(".", 1)
        return b, normalize_version_string(v)
    return s, None


def normalize_hgnc_id(x):
    """Both 'HGNC:5464' and '5464' occur across the input files; normalize to 'HGNC:5464'."""
    if x is None or (not isinstance(x, str) and pd.isna(x)):
        return None
    s = str(x).strip()
    if not s or s.lower() in {"nan", "none"}:
        return None
    if s.upper().startswith("HGNC:"):
        return "HGNC:" + s.split(":", 1)[1].strip()
    if s.endswith(".0"):
        s = s[:-2]
    return "HGNC:" + s


def pick_canonical_longest_transcript_from_ensembl_table(ensembl_rows, field):
    """Get canonical transcript id with largest protein length or if there is
    no such thing, pick biggest gene id"""
    return ensembl_rows.sort_values('is_canonical protein_length gene_stable_id'.split(), ascending=False)[field].values[0], "ensembl longest"


def get_ensembl_canonical(ensembl_rows, field):
    if ensembl_rows is None or len(ensembl_rows) == 0:
        return np.nan, np.nan
    elif len(ensembl_rows) == 1:
        # this gene only has one transcript from ensembl_table
        return ensembl_rows[field].values[0], "ensembl only one transcript"
    else:
        # there are multiple transcripts found by gene id / hgnc id / hugo symbol
        # we need to pick the longest transcript in this case
        return pick_canonical_longest_transcript_from_ensembl_table(ensembl_rows, field)


class EnsemblGeneResolver:
    """Resolve an HGNC gene to its rows in the Ensembl transcript dump.

    Lookup order: HGNC's Ensembl gene stable id -> the Ensembl dump's own HGNC id ->
    the gene symbol. Identifier-based lookups come first so that a renamed gene (whose
    current HGNC symbol never appears in the Ensembl dump) still resolves, and so that
    a symbol shared by a primary and an alternate gene id cannot pull in the alternate.
    """

    def __init__(self, transcript_info_df, is_grch37):
        self.is_grch37 = is_grch37
        self.by_gene_stable_id = {k: v for k, v in transcript_info_df.groupby('gene_stable_id', sort=False)}
        self.by_hgnc_id = {k: v for k, v in transcript_info_df.groupby('hgnc_id_normalized', sort=False)}
        self.by_symbol = {k: v for k, v in transcript_info_df.groupby('hgnc_symbol', sort=False)}
        self._cache = {}

    def resolve(self, hgnc_symbol, hgnc_id, ensembl_gene_id):
        key = (hgnc_symbol, hgnc_id, ensembl_gene_id)
        if key in self._cache:
            return self._cache[key]
        rows = self._resolve_uncached(hgnc_symbol, hgnc_id, ensembl_gene_id)
        self._cache[key] = rows
        return rows

    def _resolve_uncached(self, hgnc_symbol, hgnc_id, ensembl_gene_id):
        by_symbol = self.by_symbol.get(hgnc_symbol)

        if isinstance(ensembl_gene_id, str) and ensembl_gene_id:
            rows = self.by_gene_stable_id.get(ensembl_gene_id)
            if rows is not None and not self._is_wrong_build_collision(rows, hgnc_symbol, by_symbol):
                return rows

        if hgnc_id:
            rows = self.by_hgnc_id.get(hgnc_id)
            if rows is not None and not self._is_wrong_build_collision(rows, hgnc_symbol, by_symbol):
                return rows

        return by_symbol

    def _is_wrong_build_collision(self, rows, hgnc_symbol, by_symbol):
        """HGNC only stores GRCh38 gene IDs. For GRCh37 builds, a GRCh38 gene ID may
        coincidentally exist in the GRCh37 BioMart data as a completely different gene,
        causing the wrong transcripts to be selected. Detect this: if the symbol we are
        looking for is absent from the rows returned by the HGNC gene ID, but the symbol
        DOES exist in GRCh37 under a different gene ID, we must fall back to symbol-based
        lookup. We do NOT reject when the symbol is absent from GRCh37 entirely (gene was
        renamed between builds) -- the HGNC gene ID is still the correct gene in that case.
        """
        if not self.is_grch37:
            return False
        if hgnc_symbol in set(rows['hgnc_symbol'].dropna().unique()):
            return False
        return by_symbol is not None and len(by_symbol) > 0


class IsoformOverrides:
    """An isoform override file, looked up by HGNC id when the file carries one.

    Rows whose enst_id is blank are not overrides at all -- they are curation notes for
    genes that have no usable transcript -- so they are kept only as a note to append.
    A gene may legitimately have more than one override row (CDKN2A's p14ARF and
    p16INK4A reading frames); the first row is the primary and the rest are carried in
    the *_additional columns.
    """

    def __init__(self, path, explanation, hgnc_lookup, transcript_info_df):
        self.explanation = explanation
        df = pd.read_csv(path, sep='\t', dtype=object)
        self.has_note = 'note' in df.columns
        self.by_hgnc_id = {}
        self.ambiguous_symbols = []
        self.unresolved_symbols = []
        self.rejected_alias_rows = []

        enst_to_gene = dict(zip(transcript_info_df['transcript_stable_id'], transcript_info_df['gene_stable_id']))

        for _, row in df.iterrows():
            hgnc_id = normalize_hgnc_id(row['hgnc_id']) if 'hgnc_id' in df.columns else None
            gene_name = row.get('gene_name')
            matched_by_alias = False
            if hgnc_id is None:
                # Files without an hgnc_id column must be matched on the symbol, which may
                # be an outdated name. Resolve it against current HGNC before giving up.
                hgnc_id = hgnc_lookup.approved_hgnc_id(gene_name)
                if hgnc_id is None:
                    resolved = hgnc_lookup.resolve_outdated_symbol(gene_name)
                    if resolved == 'ambiguous':
                        self.ambiguous_symbols.append(gene_name)
                        continue
                    if resolved is None:
                        self.unresolved_symbols.append(gene_name)
                        continue
                    hgnc_id = resolved
                    matched_by_alias = True

            base, version = split_enst_id(row.get('enst_id'))

            if matched_by_alias and base is not None:
                # An outdated name can be reused by a different current gene. Only accept
                # the rename if the override transcript really belongs to that gene.
                expected_gene = hgnc_lookup.ensembl_gene_id(hgnc_id)
                actual_gene = enst_to_gene.get(base)
                if expected_gene and actual_gene and expected_gene != actual_gene:
                    self.rejected_alias_rows.append((gene_name, row.get('enst_id'), hgnc_id))
                    continue

            note = row.get('note') if self.has_note else None
            note = note.strip() if isinstance(note, str) and note.strip() else None
            self.by_hgnc_id.setdefault(hgnc_id, []).append({
                'transcript': base,
                'version': version,
                'note': note,
            })

    def get(self, hgnc_id):
        return self.by_hgnc_id.get(hgnc_id)


class HgncLookup:
    def __init__(self, hgnc_df):
        self._symbol_to_id = dict(zip(hgnc_df.index, hgnc_df['hgnc_id']))
        self._id_to_ensembl = dict(zip(hgnc_df['hgnc_id'], hgnc_df['ensembl_gene_id']))
        self._outdated = {}
        for mapping in (hgnc_df['previous_symbols'], hgnc_df['synonyms']):
            for approved_symbol, names in mapping.str.strip('"').str.split("|").dropna().items():
                for name in names:
                    name = name.strip().lower()
                    if name:
                        self._outdated.setdefault(name, set()).add(self._symbol_to_id[approved_symbol])

    def approved_hgnc_id(self, symbol):
        if not isinstance(symbol, str):
            return None
        return self._symbol_to_id.get(symbol)

    def resolve_outdated_symbol(self, symbol):
        """Current HGNC id for an outdated/alias symbol, or 'ambiguous' / None."""
        if not isinstance(symbol, str):
            return None
        candidates = self._outdated.get(symbol.strip().lower())
        if not candidates:
            return None
        if len(candidates) > 1:
            return 'ambiguous'
        return next(iter(candidates))

    def ensembl_gene_id(self, hgnc_id):
        value = self._id_to_ensembl.get(hgnc_id)
        return value if isinstance(value, str) and value else None


class TranscriptAliasSymbols:
    """Extra gene symbols that name one specific transcript of a gene.

    A gene with more than one reading frame (CDKN2A's p14ARF and p16INK4A) is referred to by
    callers under symbols HGNC does not define as separate genes. Each alias maps to one
    transcript of the gene so a lookup by that symbol resolves to the right reading frame
    while still reporting the gene's real HGNC symbol. The mapping is source-neutral: an
    alias names a reading frame, which does not depend on who picked the canonical.
    """

    def __init__(self, path, hgnc_lookup, transcript_info_df):
        self.by_hgnc_id = {}
        self.rejected = []
        if path is None:
            return
        enst_to_gene = dict(zip(transcript_info_df['transcript_stable_id'], transcript_info_df['gene_stable_id']))
        df = pd.read_csv(path, sep='\t', dtype=object)
        for _, row in df.iterrows():
            hgnc_id = normalize_hgnc_id(row.get('hgnc_id')) or hgnc_lookup.approved_hgnc_id(row.get('gene_name'))
            alias = row.get('alias_symbol')
            base, _ = split_enst_id(row.get('enst_id'))
            if not hgnc_id or not isinstance(alias, str) or not alias.strip() or not base:
                self.rejected.append((row.get('gene_name'), row.get('alias_symbol'), row.get('enst_id'), 'incomplete row'))
                continue
            alias = alias.strip()
            # The alias must not be a current approved symbol of a different gene, and the
            # transcript must really belong to the gene the alias is attached to.
            owner = hgnc_lookup.approved_hgnc_id(alias)
            if owner is not None and owner != hgnc_id:
                self.rejected.append((row.get('gene_name'), alias, row.get('enst_id'),
                                      'alias is the approved symbol of ' + owner))
                continue
            expected_gene = hgnc_lookup.ensembl_gene_id(hgnc_id)
            actual_gene = enst_to_gene.get(base)
            if actual_gene is None:
                self.rejected.append((row.get('gene_name'), alias, row.get('enst_id'), 'transcript not in this build'))
                continue
            if expected_gene and actual_gene != expected_gene:
                self.rejected.append((row.get('gene_name'), alias, row.get('enst_id'),
                                      'transcript belongs to ' + actual_gene + ', not ' + expected_gene))
                continue
            self.by_hgnc_id.setdefault(hgnc_id, []).append((alias, base))

    def get(self, hgnc_id):
        return self.by_hgnc_id.get(hgnc_id) or []


class ManeLookup:
    def __init__(self, path):
        self.by_hgnc_id = {}
        self.status_by_gene_transcript = {}
        if path is None:
            return
        df = pd.read_csv(path, sep='\t', dtype=object)
        for _, row in df.iterrows():
            hgnc_id = normalize_hgnc_id(row.get('HGNC_ID'))
            if hgnc_id is None:
                # MANE's LOC* entries have no HGNC id, so they cannot reach this output.
                continue
            base, version = split_enst_id(row.get('Ensembl_nuc'))
            if base is None:
                continue
            status = row.get('MANE_status')
            self.by_hgnc_id.setdefault(hgnc_id, {})[status] = (base, version)
            self.status_by_gene_transcript[(hgnc_id, base)] = status

    def status_for(self, hgnc_id, transcript):
        """'MANE Select' / 'MANE Plus Clinical' if this transcript is a MANE transcript of this
        gene, else None. Used to flag MANE membership on every canonical column, whatever
        selected the transcript."""
        if not hgnc_id or not transcript:
            return None
        return self.status_by_gene_transcript.get((hgnc_id, transcript))

    def get(self, hgnc_id):
        """MANE transcript for a gene: MANE Select if present, else MANE Plus Clinical."""
        statuses = self.by_hgnc_id.get(hgnc_id)
        if not statuses:
            return None, None, None
        if 'MANE Select' in statuses:
            base, version = statuses['MANE Select']
            return base, version, MANE_SELECT_EXPLANATION
        if 'MANE Plus Clinical' in statuses:
            base, version = statuses['MANE Plus Clinical']
            return base, version, MANE_PLUS_CLINICAL_EXPLANATION
        return None, None, None


def append_mane_flag(explanation, hgnc_id, transcript, mane_lookup):
    """Append the gene's MANE status to an explanation when the chosen transcript is that
    gene's MANE transcript. The original explanation stays first, so the column still says
    where the transcript came from. Skipped when the explanation already names the status,
    which is the case when MANE itself was what selected the transcript.
    """
    status = mane_lookup.status_for(hgnc_id, transcript)
    if not status:
        return explanation
    flag = "{} ({})".format(status, MANE_SOURCE_SUFFIX)
    if isinstance(explanation, str) and explanation.strip():
        if flag in explanation:
            return explanation
        return "{}; {}".format(explanation, flag)
    return flag


def find_transcript_version(version_by_transcript, base_enst):
    if not base_enst:
        return np.nan
    return version_by_transcript.get(base_enst, np.nan)


def resolve_override_column(overrides, hgnc_id, ensembl_transcript, ensembl_explanation,
                            version_by_transcript, mane=None):
    """Transcript/version/explanation/extras for one isoform override source.

    Precedence: isoform override -> MANE (mskcc column only) -> ensembl selection.
    """
    additional_transcripts = []
    additional_versions = []
    note = None

    rows = overrides.get(hgnc_id) if hgnc_id else None
    if rows:
        # Rows with a blank enst_id are curation notes, not overrides.
        real = [r for r in rows if r['transcript']]
        note = next((r['note'] for r in rows if r['note']), None)
        if real:
            primary = real[0]
            transcript = primary['transcript']
            version = primary['version'] or find_transcript_version(version_by_transcript, transcript)
            explanation = overrides.explanation
            # A gene can be listed twice with the same transcript; only distinct ones are extra.
            seen = {transcript}
            for extra in real[1:]:
                if extra['transcript'] in seen:
                    continue
                seen.add(extra['transcript'])
                additional_transcripts.append(extra['transcript'])
                additional_versions.append(
                    extra['version'] or find_transcript_version(version_by_transcript, extra['transcript']) or '')
            if additional_transcripts:
                explanation = "{}; additional canonical transcript(s): {}".format(
                    explanation, ", ".join(additional_transcripts))
            if note:
                explanation = "{}; {}".format(explanation, note)
            return transcript, version, explanation, additional_transcripts, additional_versions

    if mane is not None:
        transcript, version, explanation = mane
        if transcript:
            version = version or find_transcript_version(version_by_transcript, transcript)
            if note:
                explanation = "{}; {}".format(explanation, note)
            return transcript, version, explanation, additional_transcripts, additional_versions

    base, version = split_enst_id(ensembl_transcript)
    if not version:
        version = find_transcript_version(version_by_transcript, base)
    explanation = ensembl_explanation
    if note and isinstance(explanation, str):
        explanation = "{}; {}".format(explanation, note)
    elif note:
        explanation = note
    return base, version, explanation, additional_transcripts, additional_versions


OUTPUT_COLUMNS = """
    ensembl_canonical_gene
    ensembl_canonical_transcript
    ensembl_canonical_transcript_version
    ensembl_canonical_transcript_explanation
    genome_nexus_canonical_transcript
    genome_nexus_canonical_transcript_version
    genome_nexus_canonical_transcript_explanation
    uniprot_canonical_transcript
    uniprot_canonical_transcript_version
    uniprot_canonical_transcript_explanation
    mskcc_canonical_transcript
    mskcc_canonical_transcript_version
    mskcc_canonical_transcript_explanation
    mskcc_canonical_transcript_additional
    mskcc_canonical_transcript_additional_version
    canonical_transcript_alias
    """.split()


def get_transcript_id_and_explanation(resolver, hgnc_symbol, hgnc_id, ensembl_gene_id,
                                      version_by_transcript, mskcc, uniprot, custom, mane_lookup,
                                      alias_lookup):
    ensembl_rows = resolver.resolve(hgnc_symbol, hgnc_id, ensembl_gene_id)
    ensembl_canonical_gene, _ = get_ensembl_canonical(ensembl_rows, 'gene_stable_id')
    ensembl_canonical_transcript, ensembl_canonical_transcript_explanation = get_ensembl_canonical(
        ensembl_rows, 'versioned_transcript_id')

    ensembl_transcript_id_base, ensembl_transcript_id_version = split_enst_id(ensembl_canonical_transcript)
    if not ensembl_transcript_id_version:
        ensembl_transcript_id_version = find_transcript_version(version_by_transcript, ensembl_transcript_id_base)
    ensembl_canonical_transcript_explanation = append_mane_flag(
        ensembl_canonical_transcript_explanation, hgnc_id, ensembl_transcript_id_base, mane_lookup)

    gn_transcript, gn_version, gn_explanation, _, _ = resolve_override_column(
        custom, hgnc_id, ensembl_canonical_transcript, ensembl_canonical_transcript_explanation,
        version_by_transcript)
    uniprot_transcript, uniprot_version, uniprot_explanation, _, _ = resolve_override_column(
        uniprot, hgnc_id, ensembl_canonical_transcript, ensembl_canonical_transcript_explanation,
        version_by_transcript)
    mskcc_transcript, mskcc_version, mskcc_explanation, mskcc_extra, mskcc_extra_versions = resolve_override_column(
        mskcc, hgnc_id, ensembl_canonical_transcript, ensembl_canonical_transcript_explanation,
        version_by_transcript, mane=mane_lookup.get(hgnc_id))

    # Flag MANE membership on every column, whichever rule picked the transcript.
    gn_explanation = append_mane_flag(gn_explanation, hgnc_id, gn_transcript, mane_lookup)
    uniprot_explanation = append_mane_flag(uniprot_explanation, hgnc_id, uniprot_transcript, mane_lookup)
    mskcc_explanation = append_mane_flag(mskcc_explanation, hgnc_id, mskcc_transcript, mane_lookup)

    return pd.Series([
        ensembl_canonical_gene,
        ensembl_transcript_id_base,
        ensembl_transcript_id_version,
        ensembl_canonical_transcript_explanation,
        gn_transcript,
        gn_version,
        gn_explanation,
        uniprot_transcript,
        uniprot_version,
        uniprot_explanation,
        mskcc_transcript,
        mskcc_version,
        mskcc_explanation,
        ", ".join(mskcc_extra),
        ", ".join(mskcc_extra_versions),
        ", ".join("{}:{}".format(a, t) for a, t in alias_lookup.get(hgnc_id)),
    ], index=OUTPUT_COLUMNS)


def lowercase_set(x):
    return set({i.lower() for i in x})


def ignore_rna_gene(x):
    return set({i for i in x if not i.startswith('rn') and not i.startswith('mir') and not i.startswith('linc')})


def ignore_certain_genes(x, ignored_genes_file_name):
    with open(ignored_genes_file_name) as ignored_genes_file:
        ignore_genes = [gene.rstrip() for gene in ignored_genes_file]
        return set({i for i in x if i not in ignore_genes})


def main(ensembl_biomart_geneids_transcript_info,
         hgnc_complete_set,
         isoform_overrides_uniprot,
         isoform_overrides_at_mskcc,
         isoform_overrides_genome_nexus,
         ignored_genes_file_name,
         ensembl_biomart_canonical_transcripts_per_hgnc,
         mane_summary=None,
         transcript_alias_symbols=None):
    # input files
    transcript_info_df = pd.read_csv(ensembl_biomart_geneids_transcript_info, sep='\t', dtype={'is_canonical':bool, 'transcript_id_version': object})
    if 'transcript_id_version' in transcript_info_df.columns:
        transcript_info_df['transcript_id_version'] = transcript_info_df['transcript_id_version'].apply(normalize_version_string)
    # Older GRCh38 BioMart exports lack versioned_transcript_id; fall back to transcript_stable_id
    # so the rest of the pipeline can proceed (version numbers will be absent in that case).
    if 'versioned_transcript_id' not in transcript_info_df.columns:
        transcript_info_df['versioned_transcript_id'] = transcript_info_df['transcript_stable_id']
    transcript_info_df = transcript_info_df.drop_duplicates()
    if 'hgnc_id' in transcript_info_df.columns:
        transcript_info_df['hgnc_id_normalized'] = transcript_info_df['hgnc_id'].apply(normalize_hgnc_id)
    else:
        transcript_info_df['hgnc_id_normalized'] = None

    hgnc_df = pd.read_csv(hgnc_complete_set, sep='\t', dtype=object)

    # Check for invalid characters in the 'symbol' column
    if 'symbol' in hgnc_df.columns:
        invalid_mask = hgnc_df['symbol'].str.contains(r'[^a-zA-Z0-9@_\-]', na=False)
        if invalid_mask.any():
            invalid_symbols = hgnc_df.loc[invalid_mask, 'symbol'].unique()
            print("The following genes have invalid characters in their symbols and need further checking:")
            for sym in invalid_symbols:
                print(sym)
            raise ValueError(f"Found {len(invalid_symbols)} invalid symbols.")

    # Convert new column names to old stable column names. If this is not done properly, Genome Nexus and any other
    # downstream applications break
    # TODO: Update Genome Nexus to accept the latest HGNC column names so that remapping is not necessary.
    column_name_mapping = {'name': 'approved_name',
                           'symbol': 'approved_symbol',
                           'prev_symbol': 'previous_symbols',
                           'alias_symbol': 'synonyms',
                           'location': 'chromosome',
                           'entrez_id': 'entrez_gene_id',
                           'ena': 'accession_numbers',
                           'refseq_accession': 'refseq_ids',
                           'uniprot_ids': 'uniprot_id',
                           'ensembl_id': 'ensembl_gene_id'}
    hgnc_df.rename(columns=column_name_mapping, inplace=True)
    hgnc_df = hgnc_df[hgnc_df['approved_name'] != 'entry withdrawn'].copy()
    hugos = hgnc_df['approved_symbol'].unique()
    hgnc_df = hgnc_df.set_index('approved_symbol')
    # assume each row has approved symbol
    assert(len(hugos) == len(hgnc_df))

    hgnc_lookup = HgncLookup(hgnc_df)

    is_grch37 = "grch37" in isoform_overrides_at_mskcc
    uniprot = IsoformOverrides(isoform_overrides_uniprot, "uniprot isoform override", hgnc_lookup, transcript_info_df)
    mskcc = IsoformOverrides(isoform_overrides_at_mskcc, "mskcc isoform override", hgnc_lookup, transcript_info_df)
    custom = IsoformOverrides(isoform_overrides_genome_nexus, "genome nexus isoform override", hgnc_lookup, transcript_info_df)
    for name, overrides in (("uniprot", uniprot), ("mskcc", mskcc), ("genome nexus", custom)):
        if overrides.ambiguous_symbols:
            print(f'------ {name} isoform override rows skipped: outdated symbol maps to more than one current HGNC gene ------')
            print('\n'.join(sorted(set(overrides.ambiguous_symbols))))
        if overrides.unresolved_symbols:
            print(f'------ {name} isoform override rows skipped: symbol not found in HGNC ------')
            print('\n'.join(sorted(set(overrides.unresolved_symbols))))
        if overrides.rejected_alias_rows:
            print(f'------ {name} isoform override rows skipped: outdated symbol resolved to a gene the override transcript does not belong to ------')
            for gene_name, enst, hgnc_id in overrides.rejected_alias_rows:
                print(f'  {gene_name} {enst} -> {hgnc_id}')

    # MANE is GRCh38-only; it is simply absent for GRCh37/mouse builds.
    mane_lookup = ManeLookup(mane_summary)

    alias_lookup = TranscriptAliasSymbols(transcript_alias_symbols, hgnc_lookup, transcript_info_df)
    if alias_lookup.rejected:
        print('------ transcript alias symbols skipped ------')
        for gene_name, alias, enst, reason in alias_lookup.rejected:
            print(f'  {gene_name} {alias} {enst}: {reason}')

    # only test the cancer genes for oddities (these are very important)
    oncokb_file = 'common_input/oncokb_cancer_genes_list.txt'
    oncokb_df = pd.read_csv(oncokb_file, sep='\t')
    cgs = set(oncokb_df['Hugo Symbol'])
    # each cancer gene stable id should have only one associated cancer gene symbol
    assert(transcript_info_df[transcript_info_df.hgnc_symbol.isin(cgs)].groupby('gene_stable_id').hgnc_symbol.nunique().sort_values().nunique() == 1)
    # each transcript stable id always belongs to only one gene stable id
    assert(transcript_info_df.groupby('transcript_stable_id').gene_stable_id.nunique().sort_values().nunique() == 1)

    # create hgnc_symbol to gene id mapping
    # ignore hugo symbols from ensembl data dump (includes prev symbols and synonyms)
    syns = hgnc_df.synonyms.str.strip('"').str.split("|").dropna()
    syns = set(itertools.chain.from_iterable(syns))
    previous_symbols = hgnc_df.previous_symbols.str.strip('"').str.split("|").dropna()
    previous_symbols = set(itertools.chain.from_iterable(previous_symbols))

    # there is overlap between symbols, synonyms and previous symbols
    # therefore use logic in above order when querying
    # assert(len(syns.intersection(previous_symbols)) == 0) #329
    # assert(len(set(hugos).intersection(syns)) == 0) # 495
    # assert(len(set(hugos).intersection(previous_symbols)) == 0) #227

    # Build reverse lookup: old/alias symbol -> current HGNC approved symbol
    prev_to_approved = {}
    for approved_sym, prev_list in hgnc_df.previous_symbols.str.strip('"').str.split("|").dropna().items():
        for ps in prev_list:
            ps = ps.strip()
            if ps:
                prev_to_approved[ps.lower()] = approved_sym
    alias_to_approved = {}
    for approved_sym, alias_list in hgnc_df.synonyms.str.strip('"').str.split("|").dropna().items():
        for s in alias_list:
            s = s.strip()
            if s:
                alias_to_approved[s.lower()] = approved_sym

    # all cancer genes and hugo symbols in ensembl data dump should be
    # contained in hgnc approved symbols and synonyms
    # c12orf9 is only in sanger's cancer gene census and has been withdrawn
    missing_cgs = lowercase_set(set(cgs)) - {'c12orf9'} - lowercase_set(set(hugos).union(syns).union(previous_symbols))
    if missing_cgs:
        print('------ Outdated OncoKB cancer gene symbols (updating to latest HGNC) ------')
        symbol_updates = {}
        for old_sym_lower in sorted(missing_cgs):
            old_sym = next(s for s in cgs if s.lower() == old_sym_lower)
            new_sym = prev_to_approved.get(old_sym_lower) or alias_to_approved.get(old_sym_lower)
            if new_sym:
                print(f'  {old_sym} -> {new_sym}')
                symbol_updates[old_sym] = new_sym
            else:
                print(f'  {old_sym} -> NOT FOUND in HGNC (manual review needed)')
        if symbol_updates:
            oncokb_df['Hugo Symbol'] = oncokb_df['Hugo Symbol'].replace(symbol_updates)
            oncokb_df.to_csv(oncokb_file, sep='\t', index=False)
            print(f'Updated {oncokb_file} with {len(symbol_updates)} symbol change(s)')
            cgs = set(oncokb_df['Hugo Symbol'])
        print('------ End of outdated symbols ------')
    assert(len(lowercase_set(set(cgs)) - set(['c12orf9']) - lowercase_set(set(hugos).union(syns).union(previous_symbols))) == 0)
    no_symbols_in_hgnc = lowercase_set(transcript_info_df.hgnc_symbol.dropna().unique()) - lowercase_set(set(hugos).union(syns).union(previous_symbols))
    new_genes = ignore_certain_genes(ignore_rna_gene(no_symbols_in_hgnc),ignored_genes_file_name)
    if len(new_genes) != 0:
        print('------ New genes need to be added into ignored_genes.txt ------\n' +
        '------ Start of new genes list ------\n' +
        '\n'.join(new_genes) + '\n'
        '------ End of new genes list ------\n')
    assert(len(new_genes) == 0)

    resolver = EnsemblGeneResolver(transcript_info_df, is_grch37)
    version_by_transcript = {}
    for transcript, version in zip(transcript_info_df['transcript_stable_id'], transcript_info_df['transcript_id_version']):
        if version and transcript not in version_by_transcript:
            version_by_transcript[transcript] = version

    hgnc_id_by_symbol = dict(zip(hgnc_df.index, hgnc_df['hgnc_id'].apply(normalize_hgnc_id)))
    ensembl_gene_id_by_symbol = dict(zip(hgnc_df.index, hgnc_df['ensembl_gene_id']))

    one_transcript_per_hugo_symbol = pd.Series(hugos).apply(
        lambda x: get_transcript_id_and_explanation(
            resolver, x, hgnc_id_by_symbol.get(x), ensembl_gene_id_by_symbol.get(x),
            version_by_transcript, mskcc, uniprot, custom, mane_lookup, alias_lookup))
    one_transcript_per_hugo_symbol.index = hugos
    one_transcript_per_hugo_symbol.index.name = 'hgnc_symbol'

    # merge in other hgnc fields
    merged = pd.merge(one_transcript_per_hugo_symbol.reset_index(), hgnc_df.reset_index(), left_on='hgnc_symbol', right_on='approved_symbol')
    del merged['approved_symbol']
    del merged['ensembl_gene_id']

    if is_grch37:
        # Create a mapping from base ENST ID -> RefSeq ID, taken from the mskcc override file
        mapping = {}
        mskcc_df = pd.read_csv(isoform_overrides_at_mskcc, sep='\t', dtype=object)
        if 'refseq_id' in mskcc_df.columns and 'enst_id' in mskcc_df.columns:
            for _, row in mskcc_df.iterrows():
                if pd.notna(row['enst_id']) and pd.notna(row['refseq_id']):
                    mapping[str(row['enst_id']).split('.')[0]] = str(row['refseq_id'])

            # Apply mapping based on the chosen canonical transcript for MSKCC isoform
            refseq_updates = merged['mskcc_canonical_transcript'].map(mapping)
            merged['refseq_ids'] = refseq_updates.combine_first(merged['refseq_ids'])

    # Convert entrez_gene_id to nullable integer to avoid float representation
    if 'entrez_gene_id' in merged.columns:
        merged['entrez_gene_id'] = merged['entrez_gene_id'].astype('Int64')

    # Replace '|' to ', ' to be in the correct format
    merged = merged.astype(str).replace({'\\|': ', '}, regex=True)

    # Replace 'nan', 'None' and '<NA>' strings (from NaN/NA values) with empty string
    merged = merged.replace({'nan': '', '<NA>': '', 'None': ''})

    merged.to_csv(ensembl_biomart_canonical_transcripts_per_hgnc, sep='\t', index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("ensembl_biomart_geneids_transcript_info",
                        help="tmp/ensembl_canonical_data.txt")
    parser.add_argument("hgnc_complete_set",
                        help="common_input/hgnc_complete_set_oct_07_2025.txt")
    parser.add_argument("isoform_overrides_uniprot",
                        help="common_input/isoform_overrides_uniprot.txt")
    parser.add_argument("isoform_overrides_at_mskcc",
                        help="common_input/isoform_overrides_mskcc_grch37.txt or common_input/isoform_overrides_at_mskcc_grch38.txt")
    parser.add_argument("isoform_overrides_genome_nexus",
                        help="common_input/isoform_overrides_genome_nexus_grch37.txt or common_input/isoform_overrides_genome_nexus_grch38.txt")
    parser.add_argument("ignored_genes_file_name",
                        help="common_input/ignored_genes.txt")
    parser.add_argument("ensembl_biomart_canonical_transcripts_per_hgnc",
                        help="tmp/ensembl_biomart_canonical_transcripts_per_hgnc.txt")
    parser.add_argument("--transcript-alias-symbols", default=None,
                        help="common_input/transcript_alias_symbols.txt. Extra gene symbols that name one "
                             "specific transcript of a gene (e.g. CDKN2Ap14 -> ENST00000579755).")
    parser.add_argument("--mane-summary", default=None,
                        help="common_input/MANE.GRCh38.v1.2.summary.txt (GRCh38 only). When given, a gene "
                             "without an mskcc isoform override takes its MANE transcript for the mskcc column.")
    args = parser.parse_args()

    main(args.ensembl_biomart_geneids_transcript_info,
         args.hgnc_complete_set,
         args.isoform_overrides_uniprot,
         args.isoform_overrides_at_mskcc,
         args.isoform_overrides_genome_nexus,
         args.ignored_genes_file_name,
         args.ensembl_biomart_canonical_transcripts_per_hgnc,
         args.mane_summary,
         args.transcript_alias_symbols)
