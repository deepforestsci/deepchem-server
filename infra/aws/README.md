# AWS infrastructure

Terraform for the DeepChem Server AWS backend: S3 datastore bucket, ECR repository,
and AWS Batch (four compute environments and queues: CPU and GPU, each spot and dedicated, plus a CPU and a GPU job definition; the GPU parts need `enable_gpu`).
The MySQL database is not managed here.

Nothing is hardcoded: every name derives from variables (`name_prefix`, `s3_bucket_name`, ...).
Requires Terraform >= 1.5 and AWS provider ~> 5.0. State is local by default; copy
`backend.tf.example` to `backend.tf` for S3 state.

## Resources

| Name | Default |
| --- | --- |
| CPU compute envs / queues | `<name_prefix>-cpu-spot`, `<name_prefix>-cpu-dedicated` |
| GPU compute envs / queues (`enable_gpu`) | `<name_prefix>-gpu-spot`, `<name_prefix>-gpu-dedicated` |
| CPU job definition | `<name_prefix>-cpu` |
| GPU job definition (`enable_gpu`) | `<name_prefix>-gpu` |
| ECR repository | `ecr_repository_name`, else `name_prefix` |
| Log group | `/aws/batch/<name_prefix>` |
| IAM | batch service, instance, execution and job roles, plus the `<name_prefix>-server` policy |

Job role access is limited to the bucket. The server policy allows `batch:SubmitJob` only on the
queues and job definitions above, plus read/write on the bucket.

## Variables

Required: `aws_region`, `s3_bucket_name`. Optional: `name_prefix`, `tags`, `s3_force_destroy`,
`ecr_repository_name`, `ecr_keep_last_images`, `ecr_force_delete`, `cpu_image_tag`, `gpu_image_tag`,
`create_vpc`, `vpc_cidr`, `public_subnet_cidrs`, `existing_vpc_id`, `existing_subnet_ids`,
`cpu_instance_types`, `cpu_max_vcpus`, `cpu_job_vcpus`, `cpu_job_memory_mib`,
`enable_gpu`, `gpu_instance_types`, `gpu_max_vcpus`, `gpu_job_vcpus`, `gpu_job_memory_mib`,
`root_volume_size_gb`, `job_timeout_seconds`, `log_retention_days`. See `variables.tf`.

To reuse a VPC set `create_vpc = false`, `existing_vpc_id` and `existing_subnet_ids` (the subnets
need a route to ECR, S3 and CloudWatch).

## Deploy

```bash
cd infra/aws
cp terraform.tfvars.example terraform.tfvars   # edit
terraform init
terraform apply
```

## Build and push the image

The same image is the API server and the Batch worker (Batch overrides the command with
`python -m deepchem_server.worker`).

```bash
REPO=$(terraform output -raw ecr_repository_url)
REGION=$(terraform output -raw aws_region)
aws ecr get-login-password --region "$REGION" | docker login --username AWS --password-stdin "${REPO%%/*}"

# from the repository root
docker build -t "$REPO:latest" .
docker push "$REPO:latest"

# GPU (only when enable_gpu = true)
docker build -f Dockerfile.gpu -t "$REPO:gpu-latest" .
docker push "$REPO:gpu-latest"
```

## Configure the server

```bash
terraform output -raw deepchem_settings_env > ../../.env
```

Append the database settings (`DEEPCHEM_DB_HOST`, `DEEPCHEM_DB_USER`, `DEEPCHEM_DB_PASSWORD`,
`DEEPCHEM_DB_NAME`, or `DEEPCHEM_DATABASE_URL`); see `.env.example` at the repository root.
Give the identity that runs the server credentials with the `server_policy_arn` policy attached.

Capacity is chosen by the queue, not the job definition. `cpu_instance_types` and `cpu_max_vcpus`
apply to both CPU environments, `gpu_instance_types` and `gpu_max_vcpus` to both GPU ones. Each
primitive request picks a queue with `"compute_type"` (`cpu`/`gpu`) and `"capacity_type"`
(`spot`/`dedicated`) in its JSON body; defaults come from `DEEPCHEM_BATCH_DEFAULT_COMPUTE_TYPE` and
`DEEPCHEM_BATCH_DEFAULT_CAPACITY_TYPE`, otherwise `cpu` and `spot`. Spot jobs can be interrupted;
use `dedicated` for work that must not be.

## Outputs

`s3_bucket`, `ecr_repository_url`, `aws_region`, `batch_job_queues` (map of `cpu_spot`, `cpu_dedicated` and, with `enable_gpu`, `gpu_spot`, `gpu_dedicated` to queue names),
`batch_cpu_job_definition`, `batch_gpu_job_definition` (null unless `enable_gpu`), `server_policy_arn`,
`log_group`, `deepchem_settings_env`.
