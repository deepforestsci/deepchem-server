import os

import pytest

from deepchem_server.jobs.database import init_db, reset_engine
from deepchem_server.settings import reset_settings


@pytest.fixture(autouse=True)
def isolated_settings(monkeypatch, tmp_path):
    """Isolate every test from the environment, cwd .env files and cached settings."""
    for key in list(os.environ):
        if key.startswith("DEEPCHEM_") or key == "DATADIR":
            monkeypatch.delenv(key)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DEEPCHEM_DATABASE_URL", "sqlite://")
    monkeypatch.setenv("DEEPCHEM_DATA_DIR", str(tmp_path / "data"))
    reset_settings()
    reset_engine()
    yield
    reset_engine()
    reset_settings()


@pytest.fixture
def db():
    init_db()


@pytest.fixture
def batch_env(monkeypatch):
    """Settings for the aws_batch compute backend."""
    monkeypatch.setenv("DEEPCHEM_DATASTORE_BACKEND", "s3")
    monkeypatch.setenv("DEEPCHEM_COMPUTE_BACKEND", "aws_batch")
    monkeypatch.setenv("DEEPCHEM_S3_BUCKET", "test-bucket")
    monkeypatch.setenv("DEEPCHEM_S3_PREFIX", "pre/")
    monkeypatch.setenv("DEEPCHEM_AWS_REGION", "us-east-1")
    monkeypatch.setenv("DEEPCHEM_BATCH_CPU_SPOT_JOB_QUEUE", "cpu-spot-q")
    monkeypatch.setenv("DEEPCHEM_BATCH_CPU_DEDICATED_JOB_QUEUE", "cpu-ded-q")
    monkeypatch.setenv("DEEPCHEM_BATCH_GPU_SPOT_JOB_QUEUE", "gpu-spot-q")
    monkeypatch.setenv("DEEPCHEM_BATCH_GPU_DEDICATED_JOB_QUEUE", "gpu-ded-q")
    monkeypatch.setenv("DEEPCHEM_BATCH_CPU_JOB_DEFINITION", "cpu-def")
    monkeypatch.setenv("DEEPCHEM_BATCH_GPU_JOB_DEFINITION", "gpu-def")
    monkeypatch.setenv("AWS_ACCESS_KEY_ID", "testing")
    monkeypatch.setenv("AWS_SECRET_ACCESS_KEY", "testing")
    reset_settings()
