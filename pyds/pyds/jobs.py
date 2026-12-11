"""
Jobs client module for interacting with DeepChem Server job endpoints.

Jobs are created when the server runs primitives asynchronously (for example
on AWS Batch). Use this client to look up and wait for them.
"""
import time
from typing import Any, Dict, Optional

from .base import BaseClient
from .settings import Settings


TERMINAL_STATUSES = ("SUCCEEDED", "FAILED")


class Jobs(BaseClient):
    """Client for the DeepChem Server jobs endpoints."""

    def __init__(self, settings: Optional[Settings] = None, base_url: Optional[str] = None):
        """
        Initialize Jobs client.

        Parameters
        ----------
            settings: Settings
                Settings instance for configuration
            base_url: str
                Base URL for the API (overrides settings if provided)
        """
        super().__init__(settings, base_url)

    def get(self, job_id: str) -> Dict[str, Any]:
        """
        Get the status and result of a job.

        Parameters
        ----------
        job_id: str
            Id returned when the job was submitted

        Returns
        -------
        Dict[str, Any]
            Job record (includes ``status``: QUEUED, RUNNING, SUCCEEDED or FAILED)

        Raises
        ------
        requests.exceptions.HTTPError
            If the job does not exist or the request fails
        """
        response = self._get(f"/jobs/{job_id}")
        return self._validate_response(response)

    def list(self,
             profile_name: Optional[str] = None,
             project_name: Optional[str] = None,
             limit: int = 50) -> Dict[str, Any]:
        """
        List jobs, newest first.

        Parameters
        ----------
        profile_name: str, optional
            Profile to filter by (defaults to the profile in settings)
        project_name: str, optional
            Project to filter by (defaults to the project in settings)
        limit: int
            Maximum number of jobs returned (Default: 50)

        Returns
        -------
        Dict[str, Any]
            ``{"jobs": [...]}``
        """
        params: Dict[str, Any] = {"limit": limit}
        profile = profile_name or self.settings.get_profile()
        project = project_name or self.settings.get_project()
        if profile:
            params["profile_name"] = profile
        if project:
            params["project_name"] = project
        response = self._get("/jobs", params=params)
        return self._validate_response(response)

    def wait(self, job_id: str, poll_interval: float = 10.0, timeout: Optional[float] = None) -> Dict[str, Any]:
        """
        Poll a job until it reaches SUCCEEDED or FAILED.

        A FAILED job is returned, not raised; check ``job["status"]``.

        Parameters
        ----------
        job_id: str
            Id of the job to wait for
        poll_interval: float
            Seconds to sleep between polls (Default: 10.0)
        timeout: float, optional
            Maximum seconds to wait; None waits forever

        Returns
        -------
        Dict[str, Any]
            The final job record

        Raises
        ------
        TimeoutError
            If the job is not finished within ``timeout`` seconds
        """
        start = time.monotonic()
        while True:
            job = self.get(job_id)
            if job.get("status") in TERMINAL_STATUSES:
                return job
            if timeout is not None and time.monotonic() - start + poll_interval > timeout:
                raise TimeoutError(f"Job {job_id} did not finish within {timeout} seconds "
                                   f"(last status: {job.get('status')})")
            time.sleep(poll_interval)
