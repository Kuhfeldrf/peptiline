# PeptiLine user guide

This guide walks through a full PeptiLine analysis: getting a peptidomic export ready,
annotating it, and visualizing it. It works the same on the hosted instance
(<https://peptiline.nws.oregonstate.edu/>) and on a local install
([INSTALL.md](INSTALL.md)). For the meaning of every input column, see README Tables 1 and 2.

The `examples/` folder has small files for every step, so you can try the
whole workflow without your own data.

## Workflow at a glance

```
 search-engine export ──► 1. Data Transformation ──► merged dataset + JSON keys
                                   │
                    ┌──────────────┴──────────────┐
                    ▼                             ▼
          2. Data Analysis              3. Heatmap Visualization
   (bar/pie/correlation plots,       (peptide density/abundance on
    ANOVA, export HTML/PNG/SVG)        the protein sequence, differential track)
```

A dataset prepared in Data Transformation can be sent to either visualization
module with one click, so you never download and re-upload files between steps.

## 1. Data Transformation

**Path:** `/data_transformation/`

### Step 1: Upload

- Upload one or more CSV, TSV, TXT, or XLSX files. Exports from Proteome Discoverer,
  MaxQuant, Skyline, PEAKS, Spectronaut, and PepEx are recognized automatically.
- If you upload several files from the same engine, they are merged on peptide identity, and
  missing values are filled with `NA`.
- Long-format exports (one row per PSM or precursor) are reshaped into a
  peptide-by-sample matrix.
- Modification notation such as `PEP(+57.02)TIDE` is stripped from the sequence used for matching.
  The original string is kept as the Unique Peptide ID.
- *Try it:* `examples/example_peptidomic_data.csv`.

### Step 2: Functional annotation

Pick one:

- **MBPDB search**: exact match, or homology at an identity threshold you set.
  Long searches run in the background with a progress bar. See
  [MBPDB_REPLICA.md](MBPDB_REPLICA.md) for what is searched.
- **Upload an annotation table** with `search_peptide`, `peptide`, and `function`
  columns, from MBPDB or any other source.
  *Try it:* `examples/example_mbpdb_functional_data.csv`.

### Step 3: Samples, replicates, and groups

- **Technical replicates**: choose columns to average.
  *Key:* `examples/example_technical_replicates.json`.
- **Rename columns** to short sample names. *Key:* `examples/example_column_renames.json`.
- **Study groups**: assign samples to groups in the interface or upload a JSON file. Groups
  can be nested. For example, `Bitter` can combine `Moderate` and `Extreme`.
  *Key:* `examples/example_study_variables.json`.

### Step 4: Protein resolution

- Peptides assigned to more than one protein can be **split**, **kept**, or **removed**.
- **Merge/Rename Protein Sources** combines several accessions into one name.
- Protein sequences come from UniProt, or from a FASTA file you upload for variants
  UniProt doesn't distinguish. *Try it:* `examples/example_protein_sequences.fasta`.
- *Key:* `examples/example_protein_mapping_key.json`.

### Step 5: Process and export

Twelve exports are available individually or as one ZIP. They include the merged dataset,
the search results, summed functional data, correlation tables (Pearson or Spearman, raw or
log10), per-group peptide lists, and the reusable keys.

> **Save your keys.** The column-rename, group, and protein-mapping JSON keys are
> a complete record of your manual decisions. Upload them again to reproduce an
> analysis exactly or apply it to a new dataset. Publish them with your paper, as in
> [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

## 2. Data Analysis

**Path:** `/data_analysis/` (or **Open in Data Analysis** from Data Transformation)

- **Plot types:** grouped bar, stacked bar, pie, and correlation scatter matrix.
- **View by** sample, protein, or function. Choose **absolute** or **relative** values, and
  **peptide count** or **abundance**.
- **Error bars:** SEM across biological replicates (grouped bars).
- **Statistics** (grouped bars, absolute values, three or more replicates per group):
  one-way ANOVA with Tukey HSD, or Welch's ANOVA with Games–Howell when
  variances differ. Two groups are shown with a bracket. Three or more groups get
  compact letter displays.
- **Filters:** protein, function, or both. You can also separate functional from
  non-functional peptides.
- **Export:** interactive HTML, or PNG/SVG at 600 dpi rendered on the server.

## 3. Heatmap Visualization

**Path:** `/heatmap/` (or **Open in Heatmap** from Data Transformation)

- Choose a protein. The reference sequence comes from UniProt or from your FASTA file.
- **Orientation:** landscape, portrait, or compact.
- **Tracks:** averaged abundance trace and a per-residue peptide-count density strip.
- **Differential track:** Cohen's *d* or log2 fold change between two groups, or
  between two protein variants within one group. Reference lines mark small, medium,
  and large effects. Requires replicate-level data.
- **Strip start sequence:** removes the signal peptide, using the UniProt annotation or
  a residue count you enter, so positions match the mature protein.
- **Amino-acid lettering:** prints residues on the tiles.
- **Export:** interactive HTML, or PNG/SVG at 600 dpi.

## Data handling on the hosted instance

Uploaded files are stored in a temporary per-session working directory, used
only to run your analysis, and removed during session cleanup. No account is
required. Don't upload data that your data-use agreement doesn't allow
to be processed on a university-hosted server. Run PeptiLine locally instead.

## Getting help

- Common problems: [TROUBLESHOOTING.md](TROUBLESHOOTING.md)
- Bugs and feature requests: <https://github.com/Kuhfeldrf/peptiline/issues>
