# PeptiLine: An Interactive Platform for Customizable Functional Peptidomic Analysis

[![Tests](https://github.com/Kuhfeldrf/peptiline/actions/workflows/tests.yml/badge.svg)](https://github.com/Kuhfeldrf/peptiline/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Django 4.2](https://img.shields.io/badge/django-4.2-092E20.svg)](https://www.djangoproject.com/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24539950.svg)](https://doi.org/10.5281/zenodo.24539950)

PeptiLine turns peptidomic mass spectrometry output into annotated, statistically compared, and sequence-mapped visualizations, without requiring installation, a programming environment, or a local copy of any bioactivity database.

- **Live application:** https://peptiline.nws.oregonstate.edu/ (no account or install required; also reachable at https://mbpdb.nws.oregonstate.edu/peptiline/)
- **Publication:** *Journal of Proteome Research* (ACS), 2026. DOI: [10.1021/acs.jproteome.5c01102](https://doi.org/10.1021/acs.jproteome.5c01102)
- **License:** MIT
- **Archived version:** Zenodo concept DOI [10.5281/zenodo.24539950](https://doi.org/10.5281/zenodo.24539950), which always resolves to the latest release (see [Data and reproducibility](#data-and-reproducibility))

## Table of Contents
- [Overview](#overview)
- [Two ways to use PeptiLine](#two-ways-to-use-peptiline)
- [Modules](#modules)
  - [1. Data Transformation](#1-data-transformation)
  - [2. Data Analysis](#2-data-analysis)
  - [3. Heatmap Visualization](#3-heatmap-visualization)
- [Input data requirements](#input-data-requirements)
- [Installation (local development)](#installation-local-development)
- [MBPDB integration](#mbpdb-integration)
- [Data and reproducibility](#data-and-reproducibility)
- [System and dependency versions](#system-and-dependency-versions)
- [Project structure](#project-structure)
- [Documentation](#documentation)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)
- [License](#license)
- [Authors](#authors)
- [Contributing](#contributing)
- [Legacy notebook implementation](#legacy-notebook-implementation)

## Overview

PeptiLine is a Django web application with three linked dashboards: **Data Transformation**, **Data Analysis**, and **Heatmap Visualization**. A dataset prepared in Data Transformation carries directly into either visualization dashboard, so a full analysis runs as one continuous session rather than three disconnected tools. Background processing (Celery + Redis) handles longer transformations and BLAST searches without blocking the browser.

Functional annotation searches a read-only snapshot of the Milk Bioactive Peptide Database (MBPDB) reference tables that ships with this repository, so it works with no external database setup. Any user-supplied functional annotation table can be used instead (see [MBPDB integration](#mbpdb-integration)).

## Two ways to use PeptiLine

**Hosted (recommended):** https://peptiline.nws.oregonstate.edu/. Full functionality, no installation.

**Local:** clone this repository and run the Django app yourself (see [Installation](#installation-local-development)), or build the same Docker image the hosted service runs. All features work locally, including MBPDB annotation, which searches a snapshot of MBPDB's reference tables committed to this repository (see [MBPDB integration](#mbpdb-integration)).

## Modules

### 1. Data Transformation

Ingests raw or pre-annotated peptidomic data and prepares it for analysis.

- Multi-format upload (CSV, TSV, TXT, XLSX) with automatic column mapping for Proteome Discoverer, MaxQuant, Skyline, PEAKS, Spectronaut, and native PepEx exports; inline modifications (`PEP(+57.02)TIDE`, `PEPTIDE[DN]`, enzymatic flanks) are stripped so sequences stay valid for exact/homology matching.
- Automatic long-format detection for engines that export one row per PSM or precursor (PEAKS, Spectronaut): rows are pivoted to a peptide-by-sample matrix and summed/collapsed within a sample before further processing.
- Multi-dataset import: upload several files of the same format at once; PeptiLine merges them on shared peptide identity, keeps each file's abundance columns, and pads missing peptides with `NA`.
- Functional annotation either by MBPDB search (exact match or a user-set homology threshold) or by uploading a custom function table (see [Table 2](#table-2-functional-annotation-columns)).
- Multi-protein peptide resolution: split, retain, or remove ambiguous multi-protein assignments; a **Merge/Rename Protein Sources** control folds selected accessions, including single proteins, into one canonical name (for example, consolidating separately searched β-casein A1/A2 into one protein).
- Study-variable / group assignment via the UI or a JSON upload, including hierarchical grouping (e.g., a "Bitter" group composed of two finer-grained groups).
- Reusable protein-mapping and column-rename keys: mapping and renaming decisions can be exported as JSON and re-applied to new datasets without repeating the manual steps.
- Twelve export types, including the merged dataset, MBPDB search results, summed functional data, sample-to-sample and biological-replicate correlation tables (Pearson/Spearman, optional log10), per-group peptide lists, and the two reusable keys above.

### 2. Data Analysis

Interactive descriptive and comparative statistics on the transformed dataset.

- Grouped bar, stacked bar, pie, and correlation scatter-matrix plots, viewable by sample, protein, or function, in absolute or relative terms, for peptide count or abundance.
- Replicate-based SEM error bars on grouped bar plots.
- Significance testing on grouped bar plots (absolute values): one-way ANOVA with Tukey HSD by default, or Welch's ANOVA with Games-Howell for heteroscedastic data. Two-group comparisons render as a bracket annotation; three or more groups render as compact letter displays. Requires at least three replicates per group.
- Filtering by protein, bioactive function, or both, with an option to separate functional from non-functional peptides.
- Export as interactive HTML, or as static PNG/SVG rendered server-side at 600 dpi, matching what is shown on screen.

### 3. Heatmap Visualization

Maps peptide density and abundance onto a protein's amino-acid sequence.

- Landscape, portrait, and compact orientations from a single rendering engine, so all three stay behaviorally consistent.
- A differential comparison track overlays a signed effect size, Cohen's *d* or log2 fold change, between two sample groups on one protein or between two protein variants within one group, with small/medium/large effect-size reference thresholds. Requires replicate-level input.
- Optional amino-acid lettering printed directly on each sample's tile, for residue-level comparison across proteins or variants.
- Strip-start-sequence option that trims a protein's N-terminal signal peptide, either from UniProt annotation or a manual residue-count override, so the map reflects the mature protein.
- UniProt lookup for reference sequences, or upload a custom FASTA for protein variants not distinguished in UniProt (for example, β-casein A1 vs. A2).
- Export as interactive HTML, or as static PNG/SVG rendered server-side at 600 dpi.

## Input data requirements

### Table 1. Required columns for peptidomic data

| Data type | Name of created column | Acceptable source columns |
|-----------|------------------------|-------------------|
| Peptide sequence | Sequence, Unique Peptide ID | peptide, sequence, Annotated Sequence, Peptide Sequence |
| Precursor protein ID | Protein | Leading razor protein, UniProt ID, protein, Proteins, Protein, prot_acc, Accession, Master Protein Accessions, Protein ID |
| Peptide start | start | start position, start, Start, pep_res_before, Positions in Master Proteins |
| Peptide end | end | end position, end, End, pep_res_after, Positions in Master Proteins |
| Sample intensity | user selected | user selected |
| Modifications | Unique Peptide ID | Modified Sequence, Modifications, modified_peptide |

Native exports from Proteome Discoverer, MaxQuant, Skyline, PEAKS, and Spectronaut are auto-detected without hand-editing. FragPipe columns are named in the mapping table but not yet verified against a real export; treat FragPipe support as unconfirmed until an export has been tested.

### Table 2. Functional annotation columns

| Required column | Explanation |
|------------------|-------------|
| search_peptide | Matches your peptidomic dataset's sequence exactly; the key linking functional and peptidomic data. |
| peptide | The database sequence matched, which may differ slightly under homology matching. |
| function | The bioactivity label used for grouping and annotation. |

### Example files

Eight example files ship with the repository under `examples/`: a peptidomic dataset, a merged/transformed dataset, an MBPDB-format functional annotation table, a protein FASTA, and one example each of the study-variables, column-rename, protein-mapping, and technical-replicate JSON keys. These are illustrative, not case-study data; see [Data and reproducibility](#data-and-reproducibility) for the manuscript's own dataset.

## Installation (local development)

```bash
# Clone the repository
git clone https://github.com/kuhfeldrf/peptiline.git
cd peptiline

# Create and activate a virtual environment
python3 -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate

# Install dependencies
pip install --upgrade pip
pip install -r requirements.txt

# Apply migrations and run
python manage.py migrate
python manage.py runserver
```

`bash dev.sh` runs the same steps with development defaults. Background tasks (BLAST searches, large exports) need a running Celery worker and Redis broker, and homology annotation needs NCBI BLAST+. See [docs/INSTALL.md](docs/INSTALL.md) for the full local and Docker setup, environment variables, and running the test suite.

**Docker:** `docker build -t peptiline . && docker run -p 8000:8000 -e DJANGO_SECRET_KEY=change-me peptiline` runs the same image as the hosted service.

## MBPDB integration

MBPDB annotation runs against `mbpdb_replica.sqlite3`, a committed, read-only snapshot of MBPDB's protein, peptide, function, and reference tables. Exact matching uses a database lookup. Homology matching uses NCBI BLAST+ (`blastp-short`) against the same snapshot. Maintainers refresh the snapshot from MBPDB with `python manage.py loadreplica <mbpdb-db.sqlite3>`. Details are in [docs/MBPDB_REPLICA.md](docs/MBPDB_REPLICA.md).

**Other annotation sources:**
1. Download search results from MBPDB's own web interface as TSV and upload them.
2. Upload your own functional annotation table (see [Table 2](#table-2-functional-annotation-columns)), for example from another bioactivity database.
3. Use the bundled `examples/example_mbpdb_functional_data.csv` to try the workflow.

## Data and reproducibility

The manuscript's case studies (bitterness in aged Cheddar cheese, and seasonal peptide changes in hibernating mammals) used PeptiLine to generate the main-text figures and Supporting Information Figures S1-S5 and Tables S1-S15. The manuscript generated no new mass spectrometry data; it reanalyzes three previously deposited ProteomeXchange datasets: **PXD079655** (aged-Cheddar bitter peptides), **PXD048892** (wound fluid peptidome), and **PXD040033** (hibernating-mammal peptides). The exact application version used to generate the manuscript's figures is archived on Zenodo under the version DOI [10.5281/zenodo.24539951](https://doi.org/10.5281/zenodo.24539951); the concept DOI [10.5281/zenodo.24539950](https://doi.org/10.5281/zenodo.24539950) always resolves to the latest release.

Supporting tables and figures (S1-S15 tables, S1-S5 figures) are served at
[`/supplementals/`](https://peptiline.nws.oregonstate.edu/supplementals/), backed by
`static/peptide/publications/kuhfeld_2026/supplementals/` in this repository. The published
JSON decision keys (column renames, study groups, protein mapping) can be uploaded again to regenerate
the case-study datasets without manual steps. The step-by-step protocol is in
[docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md).

## System and dependency versions

- **Python:** 3.10+
- **Framework:** Django 4.2
- **Background processing:** Celery, Redis
- **Plotting/export:** Plotly, Kaleido (server-side static export, bundled headless Chromium, no system Chrome dependency), Pillow
- **Statistics:** SciPy, statsmodels
- **Data handling:** pandas, NumPy
- **Sequence search:** NCBI BLAST+ (`blastp`), required only for the MBPDB-search code path
- **OS:** Linux, macOS, or Windows via Docker; the hosted deployment runs on Ubuntu Linux

Dependencies are listed in `requirements.txt`. The `Dockerfile` defines the complete runtime environment of each release.

## Project structure

```
peptiline/
├── peptiline/              # Django project config (settings, urls, wsgi, celery)
├── data_transformation/    # Module 1: upload, mapping, annotation, export
├── data_analysis/          # Module 2: descriptive statistics and plots
├── heatmap_viz/             # Module 3: sequence-mapped heatmaps
├── mbpdb_replica/           # Read-only copy of MBPDB's search tables (see docs/MBPDB_REPLICA.md)
├── utils/                  # Shared helpers (UniProt client, static export)
├── templates/, static/      # Django templates and static assets
├── examples/                # Sample input files
├── tests/                  # pytest suite
├── docs/                   # USER_GUIDE, INSTALL, REPRODUCIBILITY, TROUBLESHOOTING, MBPDB_REPLICA
├── legacy_v1/               # Archived pre-Django notebook implementation -- see legacy_v1/README.md
├── Dockerfile, nginx.conf, start.sh   # Container image / deployment
├── manage.py, requirements.txt
├── LICENSE, CITATION.cff, .zenodo.json
└── README.md                # This file
```

## Documentation

- **Feature and workflow guide:** [docs/USER_GUIDE.md](docs/USER_GUIDE.md)
- **Local install and deployment:** [docs/INSTALL.md](docs/INSTALL.md)
- **Case-study reproduction protocol:** [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md)
- **MBPDB reference data:** [docs/MBPDB_REPLICA.md](docs/MBPDB_REPLICA.md)
- **Troubleshooting:** [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md) (or the summary below)

## Troubleshooting

**Timeouts or script errors in the browser.** Refresh the page; this resolves most transient timeout or script-execution issues.

**Memory errors on large datasets.** Close other applications, process data in smaller batches, or use a machine with more RAM for datasets above roughly 10,000 peptides.

**UniProt connection timeouts.** Check your internet connection, or use local files instead: upload a FASTA directly rather than relying on the live UniProt lookup.

**Python version errors.** Confirm `python --version` reports 3.10 or higher, and that the virtual environment is active before reinstalling dependencies.

## Citation

If you use PeptiLine, please cite the article below. GitHub's "Cite this repository" button reads the same metadata from [CITATION.cff](CITATION.cff).

Kuhfeld, R. F.; Nielsen, S. D.-H.; Dallas, D. C. PeptiLine: An Interactive Platform for
Customizable Functional Peptidomic Visualization and Analysis. *J. Proteome Res.* **2026**,
*25* (12), 6973-6988. <https://doi.org/10.1021/acs.jproteome.5c01102>

Article page: <https://pubs.acs.org/doi/10.1021/acs.jproteome.5c01102>

To cite the software itself, use the archived release:

Kuhfeld, R. F.; Nielsen, S. D.-H.; Dallas, D. C. PeptiLine (v1.0.0). Zenodo, 2026. <https://doi.org/10.5281/zenodo.24539951>

```bibtex
@article{kuhfeld2026peptiline,
  author  = {Kuhfeld, Russell F. and Nielsen, S{\o}ren D.-H. and Dallas, David C.},
  title   = {PeptiLine: An Interactive Platform for Customizable Functional Peptidomic Visualization and Analysis},
  journal = {Journal of Proteome Research},
  year    = {2026},
  volume  = {25},
  number  = {12},
  pages   = {6973--6988},
  doi     = {10.1021/acs.jproteome.5c01102},
  url     = {https://doi.org/10.1021/acs.jproteome.5c01102}
}

@software{kuhfeld2026peptiline_zenodo,
  author    = {Kuhfeld, Russell F. and Nielsen, S{\o}ren D.-H. and Dallas, David C.},
  title     = {PeptiLine: An Interactive Platform for Customizable Functional Peptidomic Visualization and Analysis},
  version   = {v1.0.0},
  publisher = {Zenodo},
  year      = {2026},
  doi       = {10.5281/zenodo.24539951},
  url       = {https://doi.org/10.5281/zenodo.24539951}
}
```

## License

MIT License. See [LICENSE](LICENSE).

## Authors

- Russell Kuhfeld (Oregon State University)
- Søren D-H. Nielsen (Arla Foods Ingredients Group P/S)
- David C. Dallas (Oregon State University)

## Contributing

Contributions are welcome:
1. Fork the repository
2. Create a feature branch
3. Open a pull request describing the change

For larger changes, open an issue first to discuss scope. Report bugs and request features in [GitHub Issues](https://github.com/Kuhfeldrf/peptiline/issues). Run `python -m pytest -q` before opening a pull request.

## Legacy notebook implementation

The original Jupyter/ipywidgets notebook implementation (v1, accompanying the initial manuscript submission) that the current Django app was extracted and rewritten from lives in [`legacy_v1/`](legacy_v1/) — see `legacy_v1/README.md`. It is kept for historical reference only, is not maintained, is not part of the Docker build, and is not used by the deployed application; use the top-level `data_transformation/`, `data_analysis/`, and `heatmap_viz/` modules for current development.
