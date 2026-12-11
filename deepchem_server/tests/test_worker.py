import boto3
import pytest
from moto import mock_aws
from unittest.mock import MagicMock

from deepchem_server import worker
from deepchem_server.jobs import storage


@pytest.fixture
def s3(batch_env):
    with mock_aws():
        boto3.client("s3", region_name="us-east-1").create_bucket(Bucket="test-bucket")
        yield


def _patch(monkeypatch, workflow):
    monkeypatch.setattr("deepchem_server.utils._init_datastore", lambda *a, **k: MagicMock())
    monkeypatch.setattr("deepchem_server.core.config.set_datastore", lambda ds: None)
    monkeypatch.setattr("deepchem_server.core.primitives.compute.ComputeWorkflow", workflow)


def test_worker_success(s3, monkeypatch):
    storage.put_program("j1", {"program_name": "x"})
    seen = {}

    class WF:

        def __init__(self, program):
            seen["program"] = program

        def execute(self):
            return ("a", "b")

    _patch(monkeypatch, WF)
    code = worker.main(["--job-id", "j1", "--profile", "p", "--project", "q"])
    assert code == 0 and seen["program"] == {"program_name": "x"}
    assert storage.get_result("j1") == {"status": "SUCCEEDED", "result": ["a", "b"]}


def test_worker_failure(s3, monkeypatch):
    storage.put_program("j2", {"program_name": "x"})

    class WF:

        def __init__(self, program):
            pass

        def execute(self):
            raise RuntimeError("kaboom")

    _patch(monkeypatch, WF)
    assert worker.main(["--job-id", "j2", "--profile", "p", "--project", "q"]) == 1
    res = storage.get_result("j2")
    assert res["status"] == "FAILED" and "kaboom" in res["error"]


def test_worker_missing_program(s3):
    assert worker.run("missing", "p", "q") == 1
    assert "not found" in storage.get_result("missing")["error"]
