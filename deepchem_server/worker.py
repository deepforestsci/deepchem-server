"""AWS Batch worker entry point: ``python -m deepchem_server.worker --job-id ... --profile ... --project ...``."""
import argparse
import logging
import sys
import traceback
from typing import List, Optional

from deepchem_server.jobs import storage


logger = logging.getLogger("deepchem_worker")


def run(job_id: str, profile_name: str, project_name: str) -> int:
    """
    Run one job and write its result document to S3.

    Returns
    -------
    int
        Process exit code (0 on success, 1 on failure).
    """
    try:
        program = storage.get_program(job_id)
        if program is None:
            raise RuntimeError(f"Program for job {job_id} not found")
        from deepchem_server.core import config
        from deepchem_server.core.primitives.compute import ComputeWorkflow
        from deepchem_server.utils import _init_datastore
        config.set_datastore(_init_datastore(profile_name, project_name))  # type: ignore
        output = ComputeWorkflow(program).execute()
        from deepchem_server.jobs.service import _json_safe
        storage.put_result(job_id, {"status": "SUCCEEDED", "result": _json_safe(output)})
        return 0
    except Exception:
        err = traceback.format_exc()
        logger.error(err)
        try:
            storage.put_result(job_id, {"status": "FAILED", "error": err})
        except Exception:
            logger.exception("Could not write failure result")
        return 1


def main(argv: Optional[List[str]] = None) -> int:
    """Parse arguments and run the job."""
    logging.basicConfig(stream=sys.stdout, level=logging.INFO)
    parser = argparse.ArgumentParser()
    parser.add_argument("--job-id", required=True)
    parser.add_argument("--profile", required=True)
    parser.add_argument("--project", required=True)
    args = parser.parse_args(argv)
    return run(args.job_id, args.profile, args.project)


if __name__ == "__main__":
    sys.exit(main())
