output "s3_bucket" {
  description = "Datastore bucket name."
  value       = aws_s3_bucket.data.bucket
}

output "ecr_repository_url" {
  description = "ECR repository URL to push the server/worker image to."
  value       = aws_ecr_repository.this.repository_url
}

output "aws_region" {
  value = var.aws_region
}

output "batch_job_queues" {
  description = "Job queue names keyed by environment (cpu_spot, cpu_dedicated, and gpu_* when enable_gpu)."
  value       = { for k, q in aws_batch_job_queue.this : k => q.name }
}

output "batch_cpu_job_definition" {
  value = aws_batch_job_definition.cpu.name
}

output "batch_gpu_job_definition" {
  value = one(aws_batch_job_definition.gpu[*].name)
}

output "server_policy_arn" {
  description = "Attach this IAM policy to the identity running the API server."
  value       = aws_iam_policy.server.arn
}

output "log_group" {
  value = aws_cloudwatch_log_group.batch.name
}

output "deepchem_settings_env" {
  description = "DEEPCHEM_* settings for the server. Redirect into your settings file (DEEPCHEM_SETTINGS_FILE, default .env)."
  value = join("\n", concat(
    [
      "DEEPCHEM_DATASTORE_BACKEND=s3",
      "DEEPCHEM_COMPUTE_BACKEND=aws_batch",
      "DEEPCHEM_AWS_REGION=${var.aws_region}",
      "DEEPCHEM_S3_BUCKET=${aws_s3_bucket.data.bucket}",
    ],
    [for k, q in aws_batch_job_queue.this : "DEEPCHEM_BATCH_${upper(k)}_JOB_QUEUE=${q.name}"],
    ["DEEPCHEM_BATCH_CPU_JOB_DEFINITION=${aws_batch_job_definition.cpu.name}"],
    [for d in aws_batch_job_definition.gpu : "DEEPCHEM_BATCH_GPU_JOB_DEFINITION=${d.name}"],
    [""],
  ))
}
