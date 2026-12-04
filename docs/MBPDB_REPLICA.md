# MBPDB reference data in PeptiLine

PeptiLine annotates peptides with known bioactivities by searching the
[Milk Bioactive Peptide Database](https://mbpdb.nws.oregonstate.edu/) (MBPDB).
The standalone application doesn't call MBPDB over the network. Instead, it reads
a local, read-only copy of MBPDB's reference tables.

## What is in the repository

`mbpdb_replica.sqlite3`, at the repository root, is a committed SQLite snapshot of five
MBPDB tables, exposed through the Django app `mbpdb_replica/` as the
`mbpdb_replica` database alias (`peptiline/settings.py`):

| Replica table | Contents |
|---|---|
| `mbpdb_replica_proteininfo` | Precursor proteins: UniProt ID, header, sequence, species |
| `mbpdb_replica_proteinvariant` | Protein sequence variants |
| `mbpdb_replica_peptideinfo` | Bioactive peptide sequences, parent protein, intervals |
| `mbpdb_replica_function` | Reported bioactivity per peptide |
| `mbpdb_replica_reference` | Literature reference (title, authors, DOI, IC50, PTMs, and other details) |

The replica is stored in its own SQLite file, separate from PeptiLine's working
database (`db.sqlite3`). That way a refresh can't lock or corrupt application
state, and PeptiLine never writes to these tables.

To check which snapshot you have:

```bash
sqlite3 mbpdb_replica.sqlite3 \
  "SELECT COUNT(*), MAX(time_approved) FROM mbpdb_replica_peptideinfo;"
```

## How search uses it

`data_transformation/services/blast_search.py` runs two passes:

1. **Exact match**: an ORM lookup of each query sequence against `PeptideInfo`. This needs no external tools.
2. **Homology match**: for sequences that need a similarity search, it writes the
   replica's peptides to a temporary FASTA file, indexes it with `makeblastdb`, and runs
   `blastp -task blastp-short` once for the whole batch. Hits below the
   user-selected identity threshold are discarded. The temporary files are deleted afterward.

Results are returned in the format of the `MBPDB_SEARCH.tsv` export (see
README Table 2), so they are interchangeable with a TSV downloaded from MBPDB's own
search or with a user-supplied annotation table.

## Refreshing the snapshot

The replica is updated from a copy of MBPDB's own database:

```bash
python manage.py loadreplica /path/to/mbpdb/db.sqlite3
```

`loadreplica` uses SQLite `ATTACH DATABASE` to copy the five tables column by
column, replacing their previous contents. It skips Django serialization,
so IDs and values stay identical to the source and PeptiLine's search
returns the same records MBPDB's own search would.

## Using your own annotations instead

Any table with the columns `search_peptide`, `peptide`, and `function`
(README Table 2) can be uploaded in place of an MBPDB search. This lets you use
other bioactivity databases or in-house curation with the same downstream
analysis.
