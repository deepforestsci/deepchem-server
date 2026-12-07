AWS Backend
===========

By default the server stores data on local disk and runs primitives in-process. The AWS backend
keeps data in S3 and runs primitives as AWS Batch jobs. Both are chosen server-wide in the
settings, not per request.

Settings
--------

Settings are read from ``DEEPCHEM_*`` environment variables and from a settings file
(``DEEPCHEM_SETTINGS_FILE``, default ``.env``). Environment variables win. See ``.env.example``
in the repository root for the full list.

.. list-table::
   :header-rows: 1

   * - Setting
     - Meaning
   * - ``DEEPCHEM_DATASTORE_BACKEND``
     - ``local`` (default) or ``s3``
   * - ``DEEPCHEM_COMPUTE_BACKEND``
     - ``local`` (default) or ``aws_batch`` (requires the ``s3`` datastore)
   * - ``DEEPCHEM_AWS_REGION``, ``DEEPCHEM_S3_BUCKET``, ``DEEPCHEM_S3_PREFIX``
     - Region, bucket and optional key prefix inside the bucket
   * - ``DEEPCHEM_BATCH_CPU_SPOT_JOB_QUEUE``, ``DEEPCHEM_BATCH_CPU_DEDICATED_JOB_QUEUE``
     - CPU queues (Spot and On-Demand capacity)
   * - ``DEEPCHEM_BATCH_GPU_SPOT_JOB_QUEUE``, ``DEEPCHEM_BATCH_GPU_DEDICATED_JOB_QUEUE``
     - Optional GPU queues (Spot and On-Demand capacity)
   * - ``DEEPCHEM_BATCH_CPU_JOB_DEFINITION``, ``DEEPCHEM_BATCH_GPU_JOB_DEFINITION``
     - CPU and optional GPU job definitions
   * - ``DEEPCHEM_BATCH_DEFAULT_COMPUTE_TYPE``
     - ``cpu`` (default) or ``gpu``
   * - ``DEEPCHEM_BATCH_DEFAULT_CAPACITY_TYPE``
     - ``spot`` (default) or ``dedicated``
   * - ``DEEPCHEM_DATABASE_URL`` or ``DEEPCHEM_DB_*``
     - MySQL connection of the jobs table

Jobs
----

Every primitive run is recorded in MySQL. With the local compute backend the response keeps its
existing keys and gains a ``job_id``. With ``aws_batch`` the route returns ``{"job_id", "status"}``
immediately. Poll ``GET /jobs/{job_id}`` for the status (``QUEUED``, ``RUNNING``, ``SUCCEEDED``,
``FAILED``) and the result, or ``GET /jobs`` to list jobs of a project.

Choosing compute and capacity
-----------------------------

Each primitive request may include ``"compute_type": "cpu" | "gpu"`` and
``"capacity_type": "spot" | "dedicated"`` in its JSON body. The pair selects one of the four queues.
Omitted fields fall back to ``DEEPCHEM_BATCH_DEFAULT_COMPUTE_TYPE`` and
``DEEPCHEM_BATCH_DEFAULT_CAPACITY_TYPE``, which default to ``cpu`` and ``spot``. Spot capacity is
cheaper but can be interrupted. With pyds:

.. code-block:: python

   Primitive("train", ..., compute_type="gpu", capacity_type="dedicated")

The same Docker image is the API server and the Batch worker. Batch overrides the command with
``python -m deepchem_server.worker``.

Provisioning with Terraform
---------------------------

``infra/aws`` creates the bucket, an ECR repository, a VPC (or uses yours), IAM roles, four
compute environments and queues (``cpu_spot``, ``cpu_dedicated``, and with ``enable_gpu`` also
``gpu_spot``, ``gpu_dedicated``) and two job definitions (``cpu`` and, with ``enable_gpu``, ``gpu``).
All names derive from ``name_prefix``.

.. code-block:: bash

   cd infra/aws
   cp terraform.tfvars.example terraform.tfvars   # set aws_region and s3_bucket_name
   terraform init && terraform apply

   # push the image
   REPO=$(terraform output -raw ecr_repository_url)
   aws ecr get-login-password | docker login --username AWS --password-stdin "${REPO%%/*}"
   docker build -t "$REPO:latest" ../.. && docker push "$REPO:latest"

   # write the settings
   terraform output -raw deepchem_settings_env > ../../.env

Add the database settings to ``.env`` and give the server credentials with the policy from the
``server_policy_arn`` output. The Terraform state is local unless you copy ``backend.tf.example``
to ``backend.tf``. See ``infra/aws/README.md`` for all variables and outputs.

MySQL with Docker Compose
-------------------------

``docker compose up`` starts a ``mysql`` service next to the server and wires the
``DEEPCHEM_DB_*`` settings. Override ``DEEPCHEM_DB_NAME``, ``DEEPCHEM_DB_USER`` and
``DEEPCHEM_DB_PASSWORD`` in your shell or ``.env``.
