# Installing and running PeptiLine

You don't need to install anything to use PeptiLine: the hosted instance at
<https://peptiline.nws.oregonstate.edu/> has every feature. This guide is for
people who want to run their own copy, develop on the code, or check the
published results against a specific release.

There are three ways to run it:

| Option | Use it for | What you get |
|---|---|---|
| [A. Development server](#a-development-server) | Trying it out, development | Every interactive feature; long tasks need Redis and Celery running |
| [B. Development server with background workers](#b-development-server-with-background-workers) | Full local feature parity | Everything, including asynchronous BLAST and long exports |
| [C. Docker container](#c-docker-container) | Reproducible or production-style deployment | The same image the hosted service runs (nginx, gunicorn, Celery, Redis) |

## Requirements

- Python 3.10 or newer
- Git
- About 2 GB of disk space for dependencies (Kaleido downloads its own headless Chromium)
- For homology (BLAST) annotation: NCBI BLAST+ (`blastp` and `makeblastdb` on `PATH`)
- For background tasks: Redis 6 or newer
- For option C: Docker 20.10 or newer

## A. Development server

```bash
git clone https://github.com/Kuhfeldrf/peptiline.git
cd peptiline

python3 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate

pip install --upgrade pip
pip install -r requirements.txt
kaleido_get_chrome -f              # one-time: headless Chromium for PNG/SVG export

bash dev.sh                        # or: bash dev.sh 8080
```

`dev.sh` sets safe development defaults for the required environment
variables, runs `manage.py check`, applies migrations for both databases,
collects static files, and starts the server. It then prints these URLs:

- Landing page: <http://127.0.0.1:8000/>
- Data Transformation: <http://127.0.0.1:8000/data_transformation/>
- Data Analysis: <http://127.0.0.1:8000/data_analysis/>
- Heatmap Visualization: <http://127.0.0.1:8000/heatmap/>

On Windows, run the same steps without `dev.sh`:

```powershell
$env:DJANGO_SECRET_KEY="dev-secret-key-not-for-production"
$env:DEBUG="True"
python manage.py migrate --run-syncdb
python manage.py migrate --database=mbpdb_replica
python manage.py runserver
```

## B. Development server with background workers

BLAST annotation, UniProt retrieval for many proteins, and large exports run as
Celery tasks, with Redis as the broker. Settings expect Redis at
`redis://127.0.0.1:6379/0`.

```bash
# Terminal 1: Redis
redis-server                       # Debian/Ubuntu: sudo apt install redis-server
                                   # macOS: brew install redis && redis-server
# Terminal 2: Celery worker
source .venv/bin/activate
export DJANGO_SECRET_KEY=dev-secret-key-not-for-production
celery -A peptiline worker --loglevel=info --concurrency 2

# Terminal 3: web server
bash dev.sh
```

Install BLAST+ for homology matching (exact-match annotation works without it):

```bash
sudo apt install ncbi-blast+       # Debian/Ubuntu
brew install blast                 # macOS
conda install -c bioconda blast    # any platform
```

## C. Docker container

The repository's `Dockerfile` builds the same image that `.github/workflows/deploy.yml`
deploys to the hosted service. The image contains nginx (port 8000), gunicorn,
a Celery worker, a Redis server, NCBI BLAST+, and Kaleido's Chromium.

```bash
docker build -t peptiline .
docker run --rm -p 8000:8000 \
  -e DJANGO_SECRET_KEY="$(python3 -c 'import secrets; print(secrets.token_urlsafe(50))')" \
  peptiline
```

Then open <http://localhost:8000/>. `build.sh` wraps the same build and run steps
(`bash build.sh clean` rebuilds without the cache, and `bash build.sh --mount`
bind-mounts the source for quick iteration).

On startup the container runs `start.sh`, which:

1. starts Redis and nginx (`nginx.conf`: listens on 8000, proxies to gunicorn on 127.0.0.1:8001, serves `/static/`, allows uploads up to 200 MB);
2. runs `manage.py bootstrap` (migrations for both databases, clearing expired sessions, and creating a superuser if those variables are set);
3. starts gunicorn (1 worker, 8 threads, 600 s timeout);
4. starts a Celery worker as the unprivileged `celery_user`.

The health endpoint is `GET /health/`.

## Environment variables

| Variable | Required | Default | Purpose |
|---|---|---|---|
| `DJANGO_SECRET_KEY` | yes | none (`dev.sh` sets a development value) | Django cryptographic signing |
| `DEBUG` | no | `false` | Set `True` only for local development |
| `DJANGO_ALLOWED_HOSTS` | no | `127.0.0.1,localhost,peptiline.nws.oregonstate.edu` are always allowed | Extra comma-separated host names |
| `DJANGO_CORS_ORIGINS` | no | none | Extra comma-separated CORS origins |
| `DJANGO_CSRF_ORIGINS` | no | none | Extra comma-separated trusted CSRF origins |
| `DJANGO_SUPERUSER_USERNAME`, `DJANGO_SUPERUSER_PASSWORD`, `DJANGO_SUPERUSER_EMAIL` | no | none | Create an admin account at container startup |

Settings also read a git-ignored `.env` file at the repository root (via `python-dotenv`).

## Databases

PeptiLine uses two SQLite files:

- `db.sqlite3` holds sessions and application state. It is created by `migrate` and is not committed.
- `mbpdb_replica.sqlite3` is a committed, read-only snapshot of the Milk Bioactive
  Peptide Database (MBPDB) reference tables used for functional annotation. See
  [MBPDB_REPLICA.md](MBPDB_REPLICA.md).

## Running the tests

```bash
pip install pytest
python -m pytest -q
```

The suite (`tests/`) covers column mapping, data transformation, BLAST search
against the replica, statistics, and heatmap layout.

## Updating dependencies

Dependencies are listed in `requirements.txt`. To record the exact environment
you used for an analysis, run `pip freeze > my-environment.txt` and keep that
file with your results. To reproduce the published analysis, use the archived
release (Zenodo DOI [10.5281/zenodo.24539951](https://doi.org/10.5281/zenodo.24539951));
see [REPRODUCIBILITY.md](REPRODUCIBILITY.md).
