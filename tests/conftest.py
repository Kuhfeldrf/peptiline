"""
pytest conftest.py — configure Django for standalone service tests.

Configures minimal Django settings via settings.configure() so `from
django.conf import settings` works without a running server, then calls
django.setup() to populate the app registry -- required since
data_transformation/services/blast_search.py imports mbpdb_replica.models
at module load, and defining a Django model class requires the app
registry to be ready (see docs/MBPDB_REPLICA.md for how this
requirement got introduced).
"""
import os
import tempfile

os.environ.setdefault('DJANGO_SECRET_KEY', 'test-secret-key-not-for-production')

import django
from django.conf import settings

SPEC_TRANSLATE_LIST = [
    ["Bovine", "bos taurus", "btaurus", "bovin"],
    ["Human", "homo sapiens", "hsapiens", "human"],
    ["Sheep", "ovis aries", "oaries", "ovine"],
    ["Goat", "capra hircus", "chircus", "caprine"],
]

if not settings.configured:
    settings.configure(
        SECRET_KEY='test-secret-key-not-for-production',
        INSTALLED_APPS=[
            'django.contrib.contenttypes',
            'django.contrib.sessions',
            'mbpdb_replica',
        ],
        # View-level tests (django.test.Client) need sessions and URL routing.
        # File sessions need no sessions table and, unlike signed cookies, keep
        # a stable key when a test edits client.session and saves it.
        SESSION_ENGINE='django.contrib.sessions.backends.file',
        SESSION_FILE_PATH=tempfile.mkdtemp(prefix='peptiline_test_sessions_'),
        MIDDLEWARE=['django.contrib.sessions.middleware.SessionMiddleware'],
        ROOT_URLCONF='tests.urls',
        DATABASES={
            'default': {'ENGINE': 'django.db.backends.sqlite3', 'NAME': ':memory:'},
            'mbpdb_replica': {'ENGINE': 'django.db.backends.sqlite3', 'NAME': ':memory:'},
        },
        CACHES={'default': {'BACKEND': 'django.core.cache.backends.locmem.LocMemCache'}},
        SPEC_TRANSLATE_LIST=SPEC_TRANSLATE_LIST,
        WORK_DIRECTORY='/tmp',
        USE_TZ=True,
        DATABASE_ROUTERS=['peptiline.db_router.MBPDBReplicaRouter'],
    )
    django.setup()
