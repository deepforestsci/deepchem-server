import pytest
from pydantic import ValidationError

from deepchem_server.settings import Settings, get_settings, reset_settings


def test_defaults(monkeypatch):
    monkeypatch.delenv("DEEPCHEM_DATABASE_URL")
    monkeypatch.delenv("DEEPCHEM_DATA_DIR")
    s = Settings(_env_file=None)
    assert s.datastore_backend == "local" and s.compute_backend == "local"
    assert s.data_dir == "./data"
    assert s.sqlalchemy_url == "mysql+pymysql://deepchem@localhost:3306/deepchem_server"


def test_env_and_legacy_datadir(monkeypatch):
    monkeypatch.delenv("DEEPCHEM_DATA_DIR")
    monkeypatch.setenv("DATADIR", "/legacy")
    assert Settings(_env_file=None).data_dir == "/legacy"
    monkeypatch.setenv("DEEPCHEM_DATA_DIR", "/new")
    assert Settings(_env_file=None).data_dir == "/new"


def test_settings_file(tmp_path):
    f = tmp_path / "settings.env"
    f.write_text("DEEPCHEM_DB_HOST=dbhost\nDEEPCHEM_DB_NAME=mydb\nDEEPCHEM_DB_PASSWORD=p@ss/w:rd\nUNKNOWN=1\n")
    s = Settings(_env_file=str(f), database_url=None)
    assert s.db_host == "dbhost"
    assert s.sqlalchemy_url == "mysql+pymysql://deepchem:p%40ss%2Fw%3Ard@dbhost:3306/mydb"


def test_database_url_overrides():
    assert Settings(_env_file=None).sqlalchemy_url == "sqlite://"


def test_s3_requires_bucket(monkeypatch):
    monkeypatch.setenv("DEEPCHEM_DATASTORE_BACKEND", "s3")
    with pytest.raises(ValidationError):
        Settings(_env_file=None)


def test_batch_requires_s3_and_queue(monkeypatch):
    monkeypatch.setenv("DEEPCHEM_COMPUTE_BACKEND", "aws_batch")
    with pytest.raises(ValidationError):
        Settings(_env_file=None)
    monkeypatch.setenv("DEEPCHEM_DATASTORE_BACKEND", "s3")
    monkeypatch.setenv("DEEPCHEM_S3_BUCKET", "b")
    with pytest.raises(ValidationError):
        Settings(_env_file=None)
    monkeypatch.setenv("DEEPCHEM_BATCH_CPU_SPOT_JOB_QUEUE", "q")
    with pytest.raises(ValidationError):  # definition missing
        Settings(_env_file=None)
    monkeypatch.setenv("DEEPCHEM_BATCH_CPU_JOB_DEFINITION", "d")
    s = Settings(_env_file=None)
    assert s.compute_backend == "aws_batch"
    assert (s.batch_default_compute_type, s.batch_default_capacity_type) == ("cpu", "spot")
    assert s.resolve() == ("q", "d")
    assert s.resolve("gpu", "dedicated") == (None, None)


def test_batch_requires_default_pair(monkeypatch):
    monkeypatch.setenv("DEEPCHEM_COMPUTE_BACKEND", "aws_batch")
    monkeypatch.setenv("DEEPCHEM_DATASTORE_BACKEND", "s3")
    monkeypatch.setenv("DEEPCHEM_S3_BUCKET", "b")
    monkeypatch.setenv("DEEPCHEM_BATCH_CPU_SPOT_JOB_QUEUE", "q")
    monkeypatch.setenv("DEEPCHEM_BATCH_CPU_JOB_DEFINITION", "d")
    monkeypatch.setenv("DEEPCHEM_BATCH_DEFAULT_CAPACITY_TYPE", "dedicated")
    with pytest.raises(ValidationError):
        Settings(_env_file=None)
    monkeypatch.setenv("DEEPCHEM_BATCH_CPU_DEDICATED_JOB_QUEUE", "dq")
    assert Settings(_env_file=None).resolve() == ("dq", "d")
    monkeypatch.setenv("DEEPCHEM_BATCH_DEFAULT_COMPUTE_TYPE", "gpu")
    with pytest.raises(ValidationError):
        Settings(_env_file=None)
    monkeypatch.setenv("DEEPCHEM_BATCH_DEFAULT_COMPUTE_TYPE", "tpu")
    with pytest.raises(ValidationError):
        Settings(_env_file=None)


def test_get_settings_cached_and_reset(monkeypatch):
    assert get_settings() is get_settings()
    monkeypatch.setenv("DEEPCHEM_DB_NAME", "other")
    reset_settings()
    assert get_settings().db_name == "other"
