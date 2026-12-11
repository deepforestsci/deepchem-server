from typing import Dict, Optional

from fastapi import APIRouter, HTTPException

from deepchem_server.jobs import service


router = APIRouter(prefix="/jobs", tags=["jobs"])


@router.get("")
async def list_jobs(profile_name: Optional[str] = None, project_name: Optional[str] = None, limit: int = 50) -> Dict:
    """
    List jobs, newest first

    Parameters
    ----------
    profile_name: str, optional
        Only return jobs of this Profile
    project_name: str, optional
        Only return jobs of this Project
    limit: int
        Maximum number of jobs returned (Default: 50)
    """
    return {"jobs": service.list_jobs(profile_name=profile_name, project_name=project_name, limit=limit)}


@router.get("/{job_id}")
async def get_job(job_id: str) -> Dict:
    """
    Get the status and result of a job

    Parameters
    ----------
    job_id: str
        Id returned when the job was submitted

    Raises
    ------
    HTTPException:
        If the job does not exist
    """
    job = service.get_job(job_id)
    if job is None:
        raise HTTPException(status_code=404, detail=f"Job {job_id} not found")
    return job
