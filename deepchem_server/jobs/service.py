"""Job lifecycle: create, run (locally or on AWS Batch), query."""

import logging
import uuid
from typing import Any, Dict, List, Optional

from deepchem_server import utils
from deepchem_server.jobs import batch, storage
from deepchem_server.jobs.database import get_sessionmaker
from deepchem_server.jobs.models import FAILED, QUEUED, RUNNING, SUCCEEDED, TERMINAL_STATUSES, Job, utcnow
from deepchem_server.settings import get_settings


logger = logging.getLogger("backend_logs")

_BATCH_STATUS = {
    "SUBMITTED": QUEUED,
    "PENDING": QUEUED,
    "RUNNABLE": QUEUED,
    "STARTING": RUNNING,
    "RUNNING": RUNNING,
    "SUCCEEDED": SUCCEEDED,
    "FAILED": FAILED,
    "MISSING": FAILED,
}


def _json_safe(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


def _to_dict(job: Job) -> Dict[str, Any]:
    iso = lambda d: d.isoformat() if d else None  # noqa: E731
    return {
        "id": job.id,
        "profile_name": job.profile_name,
        "project_name": job.project_name,
        "program_name": job.program_name,
        "compute_backend": job.compute_backend,
        "status": job.status,
        "batch_job_id": job.batch_job_id,
        "result": job.result,
        "error": job.error,
        "created_at": iso(job.created_at),
        "updated_at": iso(job.updated_at),
        "finished_at": iso(job.finished_at),
    }


def _finish(session, job: Job, status: str, result: Any = None, error: Optional[str] = None) -> None:
    job.status = status
    job.result = result
    job.error = error
    job.finished_at = utcnow()
    session.commit()


def run_program(profile_name: str,
                project_name: str,
                program: Dict,
                compute_type: Optional[str] = None,
                capacity_type: Optional[str] = None) -> Dict[str, Any]:
    """
    Create a job row and run the program on the configured compute backend.

    Parameters
    ----------
    profile_name: str
        Profile of the datastore.
    project_name: str
        Project of the datastore.
    program: Dict
        Program dictionary (``program_name`` plus kwargs).
    compute_type: str, optional
        ``cpu`` or ``gpu`` (AWS Batch only, server default when None).
    capacity_type: str, optional
        ``spot`` or ``dedicated`` (AWS Batch only, server default when None).

    Returns
    -------
    dict
        ``{"job_id", "status", "result"}`` for local compute (``result`` is the
        raw return value of the program) or ``{"job_id", "status"}`` for AWS Batch.
    """
    settings = get_settings()
    job_id = str(uuid.uuid4())
    Session = get_sessionmaker()
    with Session() as session:
        job = Job(
            id=job_id,
            profile_name=profile_name,
            project_name=project_name,
            program_name=str(program.get("program_name", "")),
            program=_json_safe(program),
            compute_backend=settings.compute_backend,
            status=QUEUED,
        )
        session.add(job)
        session.commit()

        if settings.compute_backend == "aws_batch":
            try:
                storage.put_program(job_id, program)
                job.batch_job_id = batch.submit(job_id, job.program_name, profile_name, project_name, compute_type,
                                                capacity_type)
                session.commit()
            except Exception as e:
                _finish(session, job, FAILED, error=str(e))
                raise
            return {"job_id": job_id, "status": QUEUED}

        job.status = RUNNING
        session.commit()
        try:
            result = utils.run_job(profile_name=profile_name, project_name=project_name, program=program)
        except Exception as e:
            _finish(session, job, FAILED, error=str(e))
            raise
        _finish(session, job, SUCCEEDED, result=_json_safe(result))
        return {"job_id": job_id, "status": SUCCEEDED, "result": result}


def _refresh(session, job: Job) -> None:
    if not job.batch_job_id:
        return
    info = batch.describe(job.batch_job_id)
    status = _BATCH_STATUS.get(info.get("status", ""), job.status)
    if status == job.status:
        return
    if status == SUCCEEDED:
        doc = storage.get_result(job.id) or {}
        if doc.get("status") == FAILED:
            _finish(session, job, FAILED, error=doc.get("error"))
        else:
            _finish(session, job, SUCCEEDED, result=doc.get("result"))
    elif status == FAILED:
        doc = storage.get_result(job.id) or {}
        _finish(session, job, FAILED, error=doc.get("error") or info.get("statusReason") or "Batch job failed")
    else:
        job.status = status
        session.commit()


def get_job(job_id: str) -> Optional[Dict[str, Any]]:
    """
    Fetch a job, refreshing non-terminal AWS Batch jobs from Batch.

    Parameters
    ----------
    job_id: str
        The job id.

    Returns
    -------
    dict or None
        Job description, None if the job does not exist.
    """
    with get_sessionmaker()() as session:
        job = session.get(Job, job_id)
        if job is None:
            return None
        if job.compute_backend == "aws_batch" and job.status not in TERMINAL_STATUSES and job.batch_job_id:
            try:
                _refresh(session, job)
            except Exception as e:
                logger.warning(f"Could not refresh job {job_id}: {e}")
        return _to_dict(job)


def list_jobs(profile_name: Optional[str] = None,
              project_name: Optional[str] = None,
              limit: int = 50) -> List[Dict[str, Any]]:
    """
    List jobs, newest first.

    Parameters
    ----------
    profile_name: str, optional
        Filter by profile.
    project_name: str, optional
        Filter by project.
    limit: int
        Maximum number of jobs returned.
    """
    with get_sessionmaker()() as session:
        query = session.query(Job)
        if profile_name:
            query = query.filter(Job.profile_name == profile_name)
        if project_name:
            query = query.filter(Job.project_name == project_name)
        jobs = query.order_by(Job.created_at.desc()).limit(limit).all()
        return [_to_dict(j) for j in jobs]
