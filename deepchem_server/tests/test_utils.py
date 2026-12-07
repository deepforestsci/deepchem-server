from unittest.mock import MagicMock

from deepchem_server import utils
from deepchem_server.core.datastore import DiskDataStore
from deepchem_server.settings import reset_settings


def test_init_datastore_local(tmp_path):
    ds = utils._init_datastore("p", "q")
    assert isinstance(ds, DiskDataStore)
    assert str(tmp_path / "data") in ds.storage_loc


def test_init_datastore_s3(monkeypatch):
    monkeypatch.setenv("DEEPCHEM_DATASTORE_BACKEND", "s3")
    monkeypatch.setenv("DEEPCHEM_S3_BUCKET", "bkt")
    monkeypatch.setenv("DEEPCHEM_S3_PREFIX", "pre/")
    monkeypatch.setenv("DEEPCHEM_AWS_REGION", "eu-west-1")
    reset_settings()
    fake = MagicMock()
    monkeypatch.setattr("deepchem_server.core.datastore.S3DataStore", fake, raising=False)
    utils._init_datastore("p", "q")
    fake.assert_called_once_with(profile_name="p",
                                 project_name="q",
                                 bucket_name="bkt",
                                 prefix="pre/",
                                 region_name="eu-west-1")


def test_download_file_s3(monkeypatch, tmp_path):
    monkeypatch.setenv("DEEPCHEM_DATASTORE_BACKEND", "s3")
    monkeypatch.setenv("DEEPCHEM_S3_BUCKET", "bkt")
    reset_settings()
    fake = MagicMock()
    fake.download_object.side_effect = lambda address, path: open(path, "w").write("x")
    monkeypatch.setattr(utils, "_init_datastore", lambda *a, **k: fake)
    path = utils._download_file("p", "q", "f.csv")
    assert path.endswith("f.csv")
    fake.download_object.assert_called_once()
    assert fake.download_object.call_args.args[0] == "deepchem://p/q/f.csv"


def test_local_datastore_data_roundtrip_via_api(tmp_path):
    from fastapi.testclient import TestClient
    from deepchem_server.main import app
    with TestClient(app) as c:
        r = c.post("/data/uploaddata",
                   files={"file": ("a.csv", b"x,y\n1,2\n")},
                   data={
                       "profile_name": "p",
                       "project_name": "q"
                   },
                   params={"backend": "s3"})
        assert r.status_code == 200, r.text
        assert c.get("/data", params={"profile_name": "p", "project_name": "q"}).status_code == 200
        d = c.get("/data/a.csv", params={"profile_name": "p", "project_name": "q"})
        assert d.status_code == 200 and d.content == b"x,y\n1,2\n"
