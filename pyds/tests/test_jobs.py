"""
Unit tests for Jobs class.
"""

from unittest.mock import patch

import pytest
import requests
import responses

from pyds import Jobs
from pyds.settings import Settings


BASE = "http://localhost:8000"


@pytest.fixture
def jobs_client(test_settings: Settings) -> Jobs:
    return Jobs(settings=test_settings)


class TestJobs:

    def test_init(self, test_settings: Settings) -> None:
        client = Jobs(settings=test_settings)
        assert client.settings == test_settings
        assert client.base_url == BASE

    @responses.activate
    def test_get(self, jobs_client: Jobs) -> None:
        responses.add(responses.GET, f"{BASE}/jobs/abc", json={"job_id": "abc", "status": "RUNNING"})
        assert jobs_client.get("abc") == {"job_id": "abc", "status": "RUNNING"}

    @responses.activate
    def test_get_not_found(self, jobs_client: Jobs) -> None:
        responses.add(responses.GET, f"{BASE}/jobs/nope", json={"detail": "Job nope not found"}, status=404)
        with pytest.raises(requests.exceptions.HTTPError, match="not found"):
            jobs_client.get("nope")

    @responses.activate
    def test_list_defaults_from_settings(self, jobs_client: Jobs) -> None:
        responses.add(responses.GET, f"{BASE}/jobs", json={"jobs": []})
        assert jobs_client.list() == {"jobs": []}
        url = responses.calls[0].request.url or ""
        assert "profile_name=test_profile" in url
        assert "project_name=test_project" in url
        assert "limit=50" in url

    @responses.activate
    def test_list_overrides(self, jobs_client: Jobs) -> None:
        responses.add(responses.GET, f"{BASE}/jobs", json={"jobs": [{"job_id": "1"}]})
        result = jobs_client.list(profile_name="p", project_name="q", limit=5)
        assert result["jobs"][0]["job_id"] == "1"
        url = responses.calls[0].request.url or ""
        assert "profile_name=p" in url and "project_name=q" in url and "limit=5" in url

    @responses.activate
    def test_wait_polls_until_succeeded(self, jobs_client: Jobs) -> None:
        for status in ("QUEUED", "RUNNING", "SUCCEEDED"):
            responses.add(responses.GET, f"{BASE}/jobs/j1", json={"job_id": "j1", "status": status})
        with patch("pyds.jobs.time.sleep") as sleep:
            job = jobs_client.wait("j1", poll_interval=1)
        assert job["status"] == "SUCCEEDED"
        assert sleep.call_count == 2
        assert len(responses.calls) == 3

    @responses.activate
    def test_wait_returns_failed(self, jobs_client: Jobs) -> None:
        responses.add(responses.GET, f"{BASE}/jobs/j2", json={"job_id": "j2", "status": "FAILED", "error": "boom"})
        with patch("pyds.jobs.time.sleep") as sleep:
            job = jobs_client.wait("j2")
        assert job["status"] == "FAILED"
        sleep.assert_not_called()

    @responses.activate
    def test_wait_timeout(self, jobs_client: Jobs) -> None:
        responses.add(responses.GET, f"{BASE}/jobs/j3", json={"job_id": "j3", "status": "RUNNING"})
        with patch("pyds.jobs.time.sleep"), patch("pyds.jobs.time.monotonic", side_effect=[0, 0, 5, 11, 11]):
            with pytest.raises(TimeoutError, match="j3"):
                jobs_client.wait("j3", poll_interval=5, timeout=10)
