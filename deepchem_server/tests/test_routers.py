import pytest
from fastapi.testclient import TestClient

from deepchem_server.main import app
from deepchem_server.jobs import batch, service
from unittest.mock import MagicMock


@pytest.fixture
def client():
    with TestClient(app) as c:  # runs startup -> init_db
        yield c


def _run(monkeypatch, result):
    calls = []

    def fake(**kw):
        calls.append(kw)
        return result

    monkeypatch.setattr("deepchem_server.utils.run_job", fake)
    return calls


def test_healthcheck(client):
    assert client.get("/healthcheck").json() == {"status": "ok"}


def test_featurize_keys_and_job_id(client, monkeypatch):
    calls = _run(monkeypatch, "deepchem://p/q/out.csv")
    r = client.post("/primitive/featurize",
                    json={
                        "profile_name": "p",
                        "project_name": "q",
                        "dataset_address": "deepchem://p/q/in.csv",
                        "featurizer": "ecfp",
                        "output": "out",
                        "dataset_column": "smiles"
                    })
    assert r.status_code == 200, r.text
    body = r.json()
    assert set(body) == {"featurized_file_address", "job_id"}
    assert body["featurized_file_address"] == "deepchem://p/q/out.csv"
    assert calls[0]["program"]["program_name"] == "featurize"
    got = client.get(f"/jobs/{body['job_id']}").json()
    assert got["status"] == "SUCCEEDED" and got["profile_name"] == "p"


def test_error_message_unchanged(client, monkeypatch):

    def boom(**kw):
        raise ValueError("nope")

    monkeypatch.setattr("deepchem_server.utils.run_job", boom)
    r = client.post("/primitive/featurize",
                    json={
                        "profile_name": "p",
                        "project_name": "q",
                        "dataset_address": "deepchem://p/q/in.csv",
                        "featurizer": "ecfp",
                        "output": "out",
                        "dataset_column": "smiles"
                    })
    assert r.status_code == 500 and r.json()["detail"] == "Featurization failed: nope"


def test_partition_and_tuple_results(client, monkeypatch):
    _run(monkeypatch, ["a", "b"])
    r = client.post("/primitive/partition",
                    json={
                        "profile_name": "p",
                        "project_name": "q",
                        "dataset_address": "deepchem://p/q/in.csv",
                        "n_partition": 2
                    })
    assert r.status_code == 200, r.text
    assert r.json()["partitioned_dataset_addresses"] == ["a", "b"] and "job_id" in r.json()


def test_batch_mode_response(client, batch_env, monkeypatch):
    import boto3
    from moto import mock_aws
    fake = MagicMock()
    fake.submit_job.return_value = {"jobId": "bj"}
    monkeypatch.setattr(batch, "_client", lambda: fake)
    with mock_aws():
        boto3.client("s3", region_name="us-east-1").create_bucket(Bucket="test-bucket")
        r = client.post("/primitive/partition",
                        json={
                            "profile_name": "p",
                            "project_name": "q",
                            "dataset_address": "deepchem://p/q/in.csv",
                            "n_partition": 2
                        })
    assert r.status_code == 200, r.text
    assert set(r.json()) == {"job_id", "status"} and r.json()["status"] == "QUEUED"


_PARTITION = {"profile_name": "p", "project_name": "q", "dataset_address": "deepchem://p/q/in.csv", "n_partition": 2}


@pytest.fixture
def batch_submit(client, batch_env, monkeypatch):
    import boto3
    from moto import mock_aws
    fake = MagicMock()
    fake.submit_job.return_value = {"jobId": "bj"}
    monkeypatch.setattr(batch, "_client", lambda: fake)
    with mock_aws():
        boto3.client("s3", region_name="us-east-1").create_bucket(Bucket="test-bucket")
        yield fake


def test_route_default_is_cpu_spot(client, batch_submit):
    assert client.post("/primitive/partition", json=_PARTITION).status_code == 200
    assert batch_submit.submit_job.call_args.kwargs["jobQueue"] == "cpu-spot-q"


def test_route_options_from_json_body(client, batch_submit):
    r = client.post("/primitive/partition", json={**_PARTITION, "compute_type": "gpu", "capacity_type": "dedicated"})
    assert r.status_code == 200, r.text
    kw = batch_submit.submit_job.call_args.kwargs
    assert kw["jobQueue"] == "gpu-ded-q" and kw["jobDefinition"] == "gpu-def"


def test_route_unconfigured_queue_is_400(client, batch_submit, monkeypatch):
    monkeypatch.delenv("DEEPCHEM_BATCH_GPU_SPOT_JOB_QUEUE")
    from deepchem_server.settings import reset_settings
    reset_settings()
    r = client.post("/primitive/partition", json={**_PARTITION, "compute_type": "gpu"})
    assert r.status_code == 400 and "DEEPCHEM_BATCH_GPU_SPOT_JOB_QUEUE" in r.json()["detail"]


def test_route_invalid_option_is_422(client):
    assert client.post("/primitive/partition", json={**_PARTITION, "compute_type": "tpu"}).status_code == 422


def test_route_options_ignored_locally(client, monkeypatch):
    _run(monkeypatch, ["a"])
    r = client.post("/primitive/partition", json={**_PARTITION, "compute_type": "gpu", "capacity_type": "spot"})
    assert r.status_code == 200 and "job_id" in r.json()


def test_jobs_router(client, monkeypatch):
    _run(monkeypatch, "x")
    for _ in range(3):
        service.run_program("p", "q", {"program_name": "t"})
    service.run_program("other", "q", {"program_name": "t"})
    r = client.get("/jobs", params={"profile_name": "p", "project_name": "q", "limit": 2})
    assert r.status_code == 200 and len(r.json()["jobs"]) == 2
    assert len(client.get("/jobs").json()["jobs"]) == 4
    assert client.get("/jobs/does-not-exist").status_code == 404
