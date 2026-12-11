"""S3 storage of job programs and results (used for AWS Batch jobs)."""
import json
from typing import Any, Dict, Optional

from deepchem_server.settings import get_settings


def _client():
    import boto3
    return boto3.client("s3", region_name=get_settings().aws_region)


def _key(job_id: str, name: str) -> str:
    s = get_settings()
    jobs_prefix = s.s3_jobs_prefix.strip("/")
    return f"{s.s3_prefix}{jobs_prefix}/{job_id}/{name}"


def _put(job_id: str, name: str, payload: Any) -> None:
    _client().put_object(Bucket=get_settings().s3_bucket,
                         Key=_key(job_id, name),
                         Body=json.dumps(payload).encode("utf-8"),
                         ContentType="application/json")


def _get(job_id: str, name: str) -> Optional[Any]:
    client = _client()
    try:
        obj = client.get_object(Bucket=get_settings().s3_bucket, Key=_key(job_id, name))
    except client.exceptions.NoSuchKey:
        return None
    return json.loads(obj["Body"].read())


def put_program(job_id: str, program: Dict) -> None:
    """Write the program of a job to S3."""
    _put(job_id, "program.json", program)


def get_program(job_id: str) -> Optional[Dict]:
    """Read the program of a job from S3 (None when missing)."""
    return _get(job_id, "program.json")


def put_result(job_id: str, result: Dict) -> None:
    """Write the result document of a job to S3."""
    _put(job_id, "result.json", result)


def get_result(job_id: str) -> Optional[Dict]:
    """Read the result document of a job from S3 (None when missing)."""
    return _get(job_id, "result.json")
