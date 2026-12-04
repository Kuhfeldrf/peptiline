# Reproducing the published PeptiLine analyses

This protocol explains how to regenerate the case-study results in

> Kuhfeld, R. F.; Nielsen, S. D.-H.; Dallas, D. C. PeptiLine: An Interactive
> Platform for Customizable Functional Peptidomic Visualization and Analysis.
> *J. Proteome Res.* 2026. <https://doi.org/10.1021/acs.jproteome.5c01102>

from the original deposited data, using the software release archived with the paper.

## 1. Inputs and their identifiers

| Item | Identifier | Where |
|---|---|---|
| Software, exact version used in the paper | Zenodo version DOI [10.5281/zenodo.24539951](https://doi.org/10.5281/zenodo.24539951) (v1.0.0) | Zenodo; also git tag `v1.0.0` |
| Software, latest release | Zenodo concept DOI [10.5281/zenodo.24539950](https://doi.org/10.5281/zenodo.24539950) | Zenodo |
| Aged-Cheddar bitter-peptide dataset | ProteomeXchange **PXD079655** | <https://proteomecentral.proteomexchange.org/> |
| Wound-fluid peptidome dataset | ProteomeXchange **PXD048892** | ProteomeXchange |
| Hibernating-mammal peptide dataset | ProteomeXchange **PXD040033** | ProteomeXchange |
| Functional annotation source | MBPDB snapshot shipped as `mbpdb_replica.sqlite3` | This repository ([MBPDB_REPLICA.md](MBPDB_REPLICA.md)) |
| Supporting Information files (Tables S1–S15, Figures S1–S5) | `static/peptide/publications/kuhfeld_2026/supplementals/` | This repository; also served at <https://peptiline.nws.oregonstate.edu/supplementals/> |

The paper generated no new mass spectrometry data. All three case studies
reanalyze the deposited peptide identification and quantification exports listed above.

## 2. Get the exact software version

You can use the hosted application, which always runs the latest release, or the
archived version:

```bash
git clone https://github.com/Kuhfeldrf/peptiline.git
cd peptiline
git checkout v1.0.0        # or download and unzip the Zenodo v1.0.0 archive
docker build -t peptiline:v1.0.0 .
docker run --rm -p 8000:8000 -e DJANGO_SECRET_KEY=reproduce peptiline:v1.0.0
```

The Docker image pins the operating system base (`python:3.10`), the BLAST+
version from the distribution, and the Python dependencies in `requirements.txt`.
For details and non-Docker installs, see [INSTALL.md](INSTALL.md).

## 3. Reusable decision keys

Each manual decision made in the Data Transformation dashboard (renaming
columns, grouping samples, resolving proteins) can be exported as a JSON
"key" and uploaded again later. The keys used in the paper are published as
Supporting Information. Uploading them gives the same transformed dataset
without repeating any choices by hand.

| Key | Supporting file | Upload it at |
|---|---|---|
| Column-rename key | `Supplemental_Table_4_Column_rename_key.json` (S4) | Data Transformation, column renaming step |
| Study-group definitions | `Supplemental_Table_5_Categorical_variable_definitions.json` (S5) | Data Transformation, group assignment step |
| Protein-mapping key, merged β-casein | `Supplemental_Table_7_Protein_mapping_key.json` (S7) | Data Transformation, protein mapping step |
| Protein-mapping key, β-casein A1/A2 kept separate | `Supplemental_Table_12_Protein_mapping_key_A1_A2_variant.json` (S12) | Data Transformation, protein mapping step |

## 4. Protocol: aged-Cheddar bitterness case study (PXD079655)

1. **Download** the peptide-level export from PXD079655.
2. **Data Transformation**: upload the export. PeptiLine detects the
   search-engine format and maps the sequence, protein, start/end, and
   intensity columns automatically (README Table 1).
3. Upload the **column-rename key** (S4), then the **study-group
   definitions** (S5). These define the Threshold, Low, Moderate, and Extreme
   bitterness groups and the combined Bitter and Non-bitter groups.
4. **Functional annotation**: run the MBPDB search with exact matching,
   or upload `Supplemental_Table_2_MBPDB_SEARCH.tsv` (S2) to reuse the
   published search results directly.
5. **Protein mapping**: upload the protein-mapping key S7. For the A1/A2 variant
   comparison, use S12 instead and upload the β-casein A1/A2 FASTA when asked.
6. **Process and export.** Check your outputs against the published files:

   | Your export | Compare with |
   |---|---|
   | Merged dataset | S1 `Supplemental_Table_1_Merged_dataset.csv` (S13 for the A1/A2 run) |
   | Summed functional data | S3 |
   | Biological-replicate correlations (Pearson, log10) | S6 |
   | Sample-to-sample group correlations (Pearson, log10) | S8 |
   | Protein analysis | S9 |
   | Summed peptide results | S10 |
   | Peptides by sequence | S11 |

7. **Data Analysis**: send the dataset over from Data Transformation. Stacked bar
   plots by function (S2 Fig) and by protein (S3 Fig) use summed abundance with
   the Bitter and Non-bitter groups.
8. **Heatmap Visualization**: send the dataset over and select β-casein. The landscape
   heatmap gives S1 Fig (Fig 2A in the main text). The compact orientation with the A1/A2
   dataset (S13) gives S5 Fig, which is compared with Peptigram's rendering in S4 Fig.

## 5. Protocol: hibernation case study (PXD040033)

Follow steps 1–6 with the PXD040033 export, grouping samples by season within
each tissue (pituitary, hypothalamus). Compare the between-season and within-season
Pearson correlation exports with S14 and S15.

## 6. What "reproduced" means here

- **Tabular exports** (merged dataset, summed tables, correlation matrices)
  are deterministic. With the same input, keys, and software version they
  should match the Supporting Information files exactly, apart from row order.
- **Homology annotation** depends on the MBPDB snapshot. Commit `v1.0.0`'s
  `mbpdb_replica.sqlite3` is the reference. A newer MBPDB snapshot may add
  annotations that weren't available when the paper was written.
- **Figures** are rendered by Plotly and Kaleido. Interactive HTML and
  600-dpi PNG/SVG exports may differ in fonts or anti-aliasing between
  platforms. The plotted values don't change.

## 7. Reporting problems

If a result doesn't reproduce, open an issue at
<https://github.com/Kuhfeldrf/peptiline/issues>. Include the release or commit,
whether you used the hosted or a local instance, and the exported keys.
