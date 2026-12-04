# Troubleshooting

## Using the application

**The page times out or shows a script error.**
Refresh the page. If the hosted instance hasn't been used for a while, the first
request may take up to a minute while the container starts.

**My columns were not detected.**
Compare your headers with README Table 1. If your search engine isn't in the
list, rename the headers to one of the accepted names, or map them by hand in the
upload step. FragPipe column names are recognized but haven't been checked against a real
FragPipe export yet. Please open an issue and attach a sample export.

**Sequences with modifications don't match MBPDB.**
PeptiLine strips common inline notations (`(+57.02)`, `[DN]`, flanking residues
such as `K.PEPTIDE.R`). If your engine uses another notation, open an issue with
an example row.

**Significance letters or brackets don't appear.**
Tests run only on grouped bar plots with absolute values and at least three
replicates per group. Check that groups are assigned and replicates are not
averaged away.

**The differential heatmap track is unavailable.**
It needs replicate-level columns for both groups being compared.

**Memory errors or very slow processing on large datasets.**
Datasets above roughly 10,000 peptides may exceed the hosted instance's memory.
Process them locally on a machine with more RAM, or split them by protein or sample set.

**UniProt lookups time out.**
UniProt's REST API may be slow or unreachable. Upload a FASTA file with the protein
sequences instead.

## Local installation

**`ValueError: DJANGO_SECRET_KEY environment variable is not set.`**
Run `bash dev.sh`, which sets a development key, or set it yourself:
`export DJANGO_SECRET_KEY=dev-secret-key-not-for-production`.

**HTTP 400 Bad Request when you open the site.**
The host name isn't in `ALLOWED_HOSTS`. Add it with
`DJANGO_ALLOWED_HOSTS=myhost.example.org`.

**Wrong Python version.**
`python --version` must report 3.10 or newer. Activate the virtual environment
before running `pip install -r requirements.txt`.

**BLAST search fails with `FileNotFoundError: 'makeblastdb'` or `'blastp'`.**
Install NCBI BLAST+ (see [INSTALL.md](INSTALL.md)) and check that both commands are on
`PATH`. Exact-match annotation works without BLAST.

**"The MBPDB reference database (mbpdb_replica) is empty".**
`mbpdb_replica.sqlite3` is missing or truncated. Restore it with
`git checkout -- mbpdb_replica.sqlite3`. When building Docker images, make sure it
isn't listed in `.dockerignore`. See [MBPDB_REPLICA.md](MBPDB_REPLICA.md).

**Background tasks never finish (the progress bar stalls).**
Redis and a Celery worker must be running
(`celery -A peptiline worker --loglevel=info`). Check the worker's terminal
for errors.

**PNG/SVG export fails.**
Kaleido needs its headless Chromium. Run `kaleido_get_chrome -f` once. On minimal
Linux images, install the shared libraries listed in the `Dockerfile`
(`libnss3`, `libgbm1`, and others).

## Still stuck?

Open an issue at <https://github.com/Kuhfeldrf/peptiline/issues>. Include your
operating system, Python version, PeptiLine commit or release, and the full error message.
