"""Server wide settings loaded from environment variables and an optional settings file."""
import os
from functools import lru_cache
from typing import Literal, Optional, Tuple

from pydantic import AliasChoices, Field, model_validator
from pydantic_settings import BaseSettings, SettingsConfigDict
from sqlalchemy.engine import URL


class Settings(BaseSettings):
    """
    Configuration of the DeepChem server.

    Every value can be set through an environment variable prefixed with
    ``DEEPCHEM_`` (for example ``DEEPCHEM_S3_BUCKET``) or through the settings
    file given by ``DEEPCHEM_SETTINGS_FILE`` (default ``.env``).
    """

    model_config = SettingsConfigDict(
        env_prefix="DEEPCHEM_",
        env_file=os.environ.get("DEEPCHEM_SETTINGS_FILE", ".env"),
        env_file_encoding="utf-8",
        extra="ignore",
        populate_by_name=True,
    )

    # Storage and compute
    data_dir: str = Field(default="./data", validation_alias=AliasChoices("DEEPCHEM_DATA_DIR", "DATADIR"))
    datastore_backend: Literal["local", "s3"] = "local"
    compute_backend: Literal["local", "aws_batch"] = "local"

    # Database
    database_url: Optional[str] = None
    db_driver: str = "mysql+pymysql"
    db_host: str = "localhost"
    db_port: int = 3306
    db_user: str = "deepchem"
    db_password: str = ""
    db_name: str = "deepchem_server"

    # AWS
    aws_region: Optional[str] = None
    s3_bucket: Optional[str] = None
    s3_prefix: str = ""
    s3_jobs_prefix: str = "_jobs"
    batch_cpu_spot_job_queue: Optional[str] = None
    batch_cpu_dedicated_job_queue: Optional[str] = None
    batch_gpu_spot_job_queue: Optional[str] = None
    batch_gpu_dedicated_job_queue: Optional[str] = None
    batch_cpu_job_definition: Optional[str] = None
    batch_gpu_job_definition: Optional[str] = None
    batch_default_compute_type: Literal["cpu", "gpu"] = "cpu"
    batch_default_capacity_type: Literal["spot", "dedicated"] = "spot"
    batch_job_name_prefix: str = "deepchem"

    @property
    def sqlalchemy_url(self) -> str:
        """
        SQLAlchemy URL of the jobs database.

        Returns
        -------
        str
            ``database_url`` when set, else a URL built from the ``db_*`` fields
            (the password is escaped by SQLAlchemy).
        """
        if self.database_url:
            return self.database_url
        url = URL.create(self.db_driver,
                         username=self.db_user,
                         password=self.db_password or None,
                         host=self.db_host,
                         port=self.db_port,
                         database=self.db_name)
        return url.render_as_string(hide_password=False)

    def resolve(self, compute_type: Optional[str] = None, capacity_type: Optional[str] = None) -> Tuple[str, str]:
        """
        Resolve the AWS Batch job queue and job definition.

        Parameters
        ----------
        compute_type: str, optional
            ``cpu`` or ``gpu``; ``batch_default_compute_type`` when None.
        capacity_type: str, optional
            ``spot`` or ``dedicated``; ``batch_default_capacity_type`` when None.

        Returns
        -------
        tuple
            ``(job_queue, job_definition)``; either may be None when not configured.
        """
        compute = compute_type or self.batch_default_compute_type
        capacity = capacity_type or self.batch_default_capacity_type
        return (getattr(self, f"batch_{compute}_{capacity}_job_queue"), getattr(self,
                                                                                f"batch_{compute}_job_definition"))

    @model_validator(mode="after")
    def _check_backends(self) -> "Settings":
        if self.datastore_backend == "s3" and not self.s3_bucket:
            raise ValueError("s3_bucket is required when datastore_backend is 's3'")
        if self.compute_backend == "aws_batch":
            if self.datastore_backend != "s3":
                raise ValueError("compute_backend 'aws_batch' requires datastore_backend 's3'")
            compute, capacity = self.batch_default_compute_type, self.batch_default_capacity_type
            queue, definition = self.resolve()
            if not queue or not definition:
                raise ValueError(f"batch_{compute}_{capacity}_job_queue and batch_{compute}_job_definition are "
                                 "required when compute_backend is 'aws_batch'")
        return self


@lru_cache(maxsize=1)
def get_settings() -> Settings:
    """
    Return the cached server settings.

    Returns
    -------
    Settings
        The validated settings object.
    """
    return Settings()


def reset_settings() -> None:
    """Clear the cached settings (used by tests)."""
    get_settings.cache_clear()
