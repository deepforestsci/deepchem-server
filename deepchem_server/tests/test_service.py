import json

import boto3
import pytest
from moto import mock_aws
from unittest.mock import MagicMock

from deepchem_server.jobs import batch, service, storage
from deepchem_server.jobs.models import Job
from deepchem_server.jobs.database import get_sessionmaker
from deepchem_server.settings import reset_settings


def test_local_success(db, monkeypatch):
    monkeypatch.setattr("deepchem_server.utils.run_job", lambda **kw: ("a", "b"))
    out = service.run_program("p", "q", {"program_name": "x"})
    assert out["status"] == "SUCCEEDED" and out["result"] == ("a", "b")
    job = service.get_job(out["job_id"])
    assert job["status"] == "SUCCEEDED" and job["result"] == ["a", "b"]
    assert job["finished_at"] and job["compute_backend"] == "local"
    assert service.list_jobs("p", "q")[0]["id"] == out["job_id"]
    assert service.list_jobs("other") == []


def test_local_non_json_result(db, monkeypatch):
    monkeypatch.setattr("deepchem_server.utils.run_job", lambda **kw: object)
    out = service.run_program("p", "q", {"program_name": "x"})
    assert isinstance(service.get_job(out["job_id"])["result"], str)


def test_local_failure(db, monkeypatch):

    def boom(**kw):
        raise ValueError("bad")

    monkeypatch.setattr("deepchem_server.utils.run_job", boom)
    with pytest.raises(ValueError):
        service.run_program("p", "q", {"program_name": "x"})
    job = service.list_jobs()[0]
    assert job["status"] == "FAILED" and job["error"] == "bad"


def test_get_missing(db):
    assert service.get_job("nope") is None


@pytest.fixture
def s3(batch_env):
    with mock_aws():
        boto3.client("s3", region_name="us-east-1").create_bucket(Bucket="test-bucket")
        yield


@pytest.fixture
def batch_client(monkeypatch):
    client = MagicMock()
    client.submit_job.return_value = {"jobId": "bj-1"}
    monkeypatch.setattr(batch, "_client", lambda: client)
    return client


def test_batch_submit(db, s3, batch_client):
    out = service.run_program("prof", "proj", {"program_name": "train", "a": 1})
    assert out["status"] == "QUEUED" and "result" not in out
    jid = out["job_id"]
    assert storage.get_program(jid) == {"program_name": "train", "a": 1}
    obj = boto3.client("s3", region_name="us-east-1").get_object(Bucket="test-bucket",
                                                                 Key=f"pre/_jobs/{jid}/program.json")
    assert json.loads(obj["Body"].read())["a"] == 1
    kw = batch_client.submit_job.call_args.kwargs
    assert kw["jobQueue"] == "cpu-spot-q" and kw["jobDefinition"] == "cpu-def"
    assert kw["containerOverrides"]["command"] == [
        "python", "-m", "deepchem_server.worker", "--job-id", jid, "--profile", "prof", "--project", "proj"
    ]
    env = {e["name"]: e["value"] for e in kw["containerOverrides"]["environment"]}
    assert env["DEEPCHEM_S3_BUCKET"] == "test-bucket" and env["DEEPCHEM_S3_PREFIX"] == "pre/"
    assert env["DEEPCHEM_DATASTORE_BACKEND"] == "s3" and env["DEEPCHEM_COMPUTE_BACKEND"] == "local"
    assert env["AWS_DEFAULT_REGION"] == "us-east-1"
    assert kw["jobName"] == f"deepchem-train-{jid[:8]}"
    assert service.get_job(jid)["batch_job_id"] == "bj-1"


def _tags_and_queue(batch_client):
    kw = batch_client.submit_job.call_args.kwargs
    return kw["jobQueue"], kw["jobDefinition"], kw["tags"]


def test_batch_defaults_cpu_spot(db, s3, batch_client):
    service.run_program("p", "q", {"program_name": "relative_binding_free_energy"})
    queue, definition, tags = _tags_and_queue(batch_client)
    assert (queue, definition) == ("cpu-spot-q", "cpu-def")
    assert tags["compute_type"] == "cpu" and tags["capacity_type"] == "spot"


@pytest.mark.parametrize("compute,capacity,queue,definition", [
    ("cpu", "dedicated", "cpu-ded-q", "cpu-def"),
    ("gpu", "spot", "gpu-spot-q", "gpu-def"),
    ("gpu", "dedicated", "gpu-ded-q", "gpu-def"),
    (None, "dedicated", "cpu-ded-q", "cpu-def"),
    ("gpu", None, "gpu-spot-q", "gpu-def"),
])
def test_batch_explicit_routing(db, s3, batch_client, compute, capacity, queue, definition):
    service.run_program("p", "q", {"program_name": "train"}, compute_type=compute, capacity_type=capacity)
    q, d, tags = _tags_and_queue(batch_client)
    assert (q, d) == (queue, definition)
    assert tags["compute_type"] == (compute or "cpu") and tags["capacity_type"] == (capacity or "spot")


def test_batch_configured_defaults(db, s3, batch_client, monkeypatch):
    monkeypatch.setenv("DEEPCHEM_BATCH_DEFAULT_COMPUTE_TYPE", "gpu")
    monkeypatch.setenv("DEEPCHEM_BATCH_DEFAULT_CAPACITY_TYPE", "dedicated")
    reset_settings()
    service.run_program("p", "q", {"program_name": "train"})
    assert _tags_and_queue(batch_client)[:2] == ("gpu-ded-q", "gpu-def")


def test_batch_unconfigured_queue(db, s3, batch_client, monkeypatch):
    monkeypatch.delenv("DEEPCHEM_BATCH_GPU_DEDICATED_JOB_QUEUE")
    reset_settings()
    with pytest.raises(batch.QueueNotConfiguredError, match="DEEPCHEM_BATCH_GPU_DEDICATED_JOB_QUEUE"):
        service.run_program("p", "q", {"program_name": "train"}, compute_type="gpu", capacity_type="dedicated")
    batch_client.submit_job.assert_not_called()
    assert service.list_jobs()[0]["status"] == "FAILED"


def test_batch_unconfigured_definition(db, s3, batch_client, monkeypatch):
    monkeypatch.delenv("DEEPCHEM_BATCH_GPU_JOB_DEFINITION")
    reset_settings()
    with pytest.raises(batch.QueueNotConfiguredError, match="DEEPCHEM_BATCH_GPU_JOB_DEFINITION"):
        service.run_program("p", "q", {"program_name": "train"}, compute_type="gpu")


def test_local_ignores_options(db, monkeypatch):
    monkeypatch.setattr("deepchem_server.utils.run_job", lambda **kw: "x")
    out = service.run_program("p", "q", {"program_name": "x"}, compute_type="gpu", capacity_type="dedicated")
    assert out["status"] == "SUCCEEDED"


def test_batch_submit_failure(db, s3, batch_client):
    batch_client.submit_job.side_effect = RuntimeError("denied")
    with pytest.raises(RuntimeError):
        service.run_program("p", "q", {"program_name": "train"})
    job = service.list_jobs()[0]
    assert job["status"] == "FAILED" and "denied" in job["error"]


@pytest.mark.parametrize("bstatus,expected", [("SUBMITTED", "QUEUED"), ("PENDING", "QUEUED"), ("RUNNABLE", "QUEUED"),
                                              ("STARTING", "RUNNING"), ("RUNNING", "RUNNING")])
def test_refresh_states(db, s3, batch_client, bstatus, expected):
    jid = service.run_program("p", "q", {"program_name": "train"})["job_id"]
    batch_client.describe_jobs.return_value = {"jobs": [{"status": bstatus}]}
    assert service.get_job(jid)["status"] == expected


def test_refresh_succeeded(db, s3, batch_client):
    jid = service.run_program("p", "q", {"program_name": "train"})["job_id"]
    storage.put_result(jid, {"status": "SUCCEEDED", "result": "deepchem://p/q/m"})
    batch_client.describe_jobs.return_value = {"jobs": [{"status": "SUCCEEDED"}]}
    job = service.get_job(jid)
    assert job["status"] == "SUCCEEDED" and job["result"] == "deepchem://p/q/m" and job["finished_at"]
    batch_client.describe_jobs.reset_mock()
    service.get_job(jid)  # terminal: no more refresh
    batch_client.describe_jobs.assert_not_called()


def test_refresh_failed_with_result_error(db, s3, batch_client):
    jid = service.run_program("p", "q", {"program_name": "train"})["job_id"]
    storage.put_result(jid, {"status": "FAILED", "error": "traceback!"})
    batch_client.describe_jobs.return_value = {"jobs": [{"status": "FAILED", "statusReason": "Essential exited"}]}
    job = service.get_job(jid)
    assert job["status"] == "FAILED" and job["error"] == "traceback!"


def test_refresh_failed_with_status_reason(db, s3, batch_client):
    jid = service.run_program("p", "q", {"program_name": "train"})["job_id"]
    batch_client.describe_jobs.return_value = {"jobs": [{"status": "FAILED", "statusReason": "Host EC2 terminated"}]}
    assert service.get_job(jid)["error"] == "Host EC2 terminated"


def test_refresh_error_keeps_state(db, s3, batch_client):
    jid = service.run_program("p", "q", {"program_name": "train"})["job_id"]
    batch_client.describe_jobs.side_effect = RuntimeError("throttled")
    assert service.get_job(jid)["status"] == "QUEUED"


def test_batch_describe_missing(batch_env, monkeypatch):
    client = MagicMock()
    client.describe_jobs.return_value = {"jobs": []}
    monkeypatch.setattr(batch, "_client", lambda: client)
    assert batch.describe("x") == {"status": "MISSING"}
