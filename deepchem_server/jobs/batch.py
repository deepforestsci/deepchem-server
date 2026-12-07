"""Thin wrapper around AWS Batch."""
import re
from typing import Any, Dict, Optional

from deepchem_server.settings import get_settings


def _client():
    import boto3
    return boto3.client("batch", region_name=get_settings().aws_region)


class QueueNotConfiguredError(ValueError):
    """Raised when the requested AWS Batch queue or job definition is not configured."""


def submit(job_id: str,
           program_name: str,
           profile_name: str,
           project_name: str,
           compute_type: Optional[str] = None,
           capacity_type: Optional[str] = None) -> str:
    """
    Submit a worker job to AWS Batch.

    Parameters
    ----------
    job_id: str
        Id of the job row (program is stored in S3 under this id).
    program_name: str
        Name of the program.
    profile_name: str
        Profile of the datastore.
    project_name: str
        Project of the datastore.
    compute_type: str, optional
        ``cpu`` or ``gpu``; the server default when None.
    capacity_type: str, optional
        ``spot`` or ``dedicated``; the server default when None.

    Returns
    -------
    str
        The AWS Batch job id.

    Raises
    ------
    QueueNotConfiguredError
        If the queue or job definition for the chosen types is not configured.
    """
    s = get_settings()
    compute = compute_type or s.batch_default_compute_type
    capacity = capacity_type or s.batch_default_capacity_type
    queue, definition = s.resolve(compute, capacity)
    if not queue:
        raise QueueNotConfiguredError(f"No AWS Batch queue configured for compute_type '{compute}' and capacity_type "
                                      f"'{capacity}': set DEEPCHEM_BATCH_{compute.upper()}_{capacity.upper()}_JOB_QUEUE")
    if not definition:
        raise QueueNotConfiguredError(f"No AWS Batch job definition configured for compute_type '{compute}': "
                                      f"set DEEPCHEM_BATCH_{compute.upper()}_JOB_DEFINITION")
    name = re.sub(r"[^A-Za-z0-9_-]", "-", f"{s.batch_job_name_prefix}-{program_name}-{job_id[:8]}")[:128]
    env = {
        "DEEPCHEM_DATASTORE_BACKEND": "s3",
        "DEEPCHEM_COMPUTE_BACKEND": "local",
        "DEEPCHEM_S3_BUCKET": s.s3_bucket or "",
        "DEEPCHEM_S3_PREFIX": s.s3_prefix,
        "DEEPCHEM_S3_JOBS_PREFIX": s.s3_jobs_prefix,
    }
    if s.aws_region:
        env["DEEPCHEM_AWS_REGION"] = s.aws_region
        env["AWS_DEFAULT_REGION"] = s.aws_region
    response = _client().submit_job(
        jobName=name,
        jobQueue=queue,
        jobDefinition=definition,
        containerOverrides={
            "command": [
                "python", "-m", "deepchem_server.worker", "--job-id", job_id, "--profile", profile_name, "--project",
                project_name
            ],
            "environment": [{
                "name": k,
                "value": v
            } for k, v in env.items()],
        },
        tags={
            "profile": profile_name,
            "project": project_name,
            "program": program_name,
            "compute_type": compute,
            "capacity_type": capacity
        },
    )
    return response["jobId"]


def describe(batch_job_id: str) -> Dict[str, Any]:
    """
    Describe an AWS Batch job.

    Parameters
    ----------
    batch_job_id: str
        The AWS Batch job id.

    Returns
    -------
    dict
        The Batch job description, or ``{"status": "MISSING"}`` if unknown.
    """
    jobs = _client().describe_jobs(jobs=[batch_job_id]).get("jobs", [])
    return jobs[0] if jobs else {"status": "MISSING"}
