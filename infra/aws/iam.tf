locals {
  partition = data.aws_partition.current.partition
  account   = data.aws_caller_identity.current.account_id

  bucket_arn = aws_s3_bucket.data.arn

  cpu_name = "${var.name_prefix}-cpu"
  gpu_name = "${var.name_prefix}-gpu"

  queue_arns = [for q in aws_batch_job_queue.this : q.arn]

  job_definition_names = concat([local.cpu_name], var.enable_gpu ? [local.gpu_name] : [])
  job_definition_arns = flatten([
    for n in local.job_definition_names : [
      "arn:${local.partition}:batch:${var.aws_region}:${local.account}:job-definition/${n}",
      "arn:${local.partition}:batch:${var.aws_region}:${local.account}:job-definition/${n}:*",
    ]
  ])
}

data "aws_iam_policy_document" "assume_batch" {
  statement {
    actions = ["sts:AssumeRole"]
    principals {
      type        = "Service"
      identifiers = ["batch.amazonaws.com"]
    }
  }
}

data "aws_iam_policy_document" "assume_ec2" {
  statement {
    actions = ["sts:AssumeRole"]
    principals {
      type        = "Service"
      identifiers = ["ec2.amazonaws.com"]
    }
  }
}

data "aws_iam_policy_document" "assume_ecs_tasks" {
  statement {
    actions = ["sts:AssumeRole"]
    principals {
      type        = "Service"
      identifiers = ["ecs-tasks.amazonaws.com"]
    }
  }
}

data "aws_iam_policy_document" "assume_spotfleet" {
  statement {
    actions = ["sts:AssumeRole"]
    principals {
      type        = "Service"
      identifiers = ["spotfleet.amazonaws.com"]
    }
  }
}

# ---- Batch service role ----
resource "aws_iam_role" "batch_service" {
  name               = "${var.name_prefix}-batch-service"
  assume_role_policy = data.aws_iam_policy_document.assume_batch.json
}

resource "aws_iam_role_policy_attachment" "batch_service" {
  role       = aws_iam_role.batch_service.name
  policy_arn = "arn:${local.partition}:iam::aws:policy/service-role/AWSBatchServiceRole"
}

# ---- ECS instance role (pulls from ECR, writes logs, joins the ECS cluster) ----
resource "aws_iam_role" "instance" {
  name               = "${var.name_prefix}-batch-instance"
  assume_role_policy = data.aws_iam_policy_document.assume_ec2.json
}

resource "aws_iam_role_policy_attachment" "instance" {
  role       = aws_iam_role.instance.name
  policy_arn = "arn:${local.partition}:iam::aws:policy/service-role/AmazonEC2ContainerServiceforEC2Role"
}

resource "aws_iam_instance_profile" "instance" {
  name = "${var.name_prefix}-batch-instance"
  role = aws_iam_role.instance.name
}

# ---- Task execution role ----
resource "aws_iam_role" "execution" {
  name               = "${var.name_prefix}-batch-execution"
  assume_role_policy = data.aws_iam_policy_document.assume_ecs_tasks.json
}

resource "aws_iam_role_policy_attachment" "execution" {
  role       = aws_iam_role.execution.name
  policy_arn = "arn:${local.partition}:iam::aws:policy/service-role/AmazonECSTaskExecutionRolePolicy"
}

# ---- Job role: what the worker container may do (bucket only) ----
data "aws_iam_policy_document" "bucket_rw" {
  statement {
    sid       = "ListBucket"
    actions   = ["s3:ListBucket", "s3:GetBucketLocation"]
    resources = [local.bucket_arn]
  }

  statement {
    sid       = "ReadWriteObjects"
    actions   = ["s3:GetObject", "s3:PutObject", "s3:DeleteObject", "s3:AbortMultipartUpload"]
    resources = ["${local.bucket_arn}/*"]
  }
}

resource "aws_iam_role" "job" {
  name               = "${var.name_prefix}-batch-job"
  assume_role_policy = data.aws_iam_policy_document.assume_ecs_tasks.json
}

resource "aws_iam_role_policy" "job_bucket" {
  name   = "bucket-access"
  role   = aws_iam_role.job.id
  policy = data.aws_iam_policy_document.bucket_rw.json
}

# ---- Spot fleet role (used by the spot compute environments) ----
resource "aws_iam_role" "spot_fleet" {
  name               = "${var.name_prefix}-spot-fleet"
  assume_role_policy = data.aws_iam_policy_document.assume_spotfleet.json
}

resource "aws_iam_role_policy_attachment" "spot_fleet" {
  role       = aws_iam_role.spot_fleet.name
  policy_arn = "arn:${local.partition}:iam::aws:policy/service-role/AmazonEC2SpotFleetTaggingRole"
}

# ---- Server policy: attach to whatever runs the API (user, role, instance profile) ----
data "aws_iam_policy_document" "server" {
  statement {
    sid       = "SubmitJobs"
    actions   = ["batch:SubmitJob"]
    resources = concat(local.queue_arns, local.job_definition_arns)
  }

  statement {
    sid       = "TagJobs"
    actions   = ["batch:TagResource"]
    resources = ["arn:${local.partition}:batch:${var.aws_region}:${local.account}:job/*"]
  }

  # These Batch read/terminate actions do not support resource-level restrictions
  # on all resource types, so they use "*".
  statement {
    sid       = "ManageJobs"
    actions   = ["batch:DescribeJobs", "batch:ListJobs", "batch:TerminateJob"]
    resources = ["*"]
  }

  source_policy_documents = [data.aws_iam_policy_document.bucket_rw.json]
}

resource "aws_iam_policy" "server" {
  name        = "${var.name_prefix}-server"
  description = "Lets the DeepChem server submit Batch jobs and use the datastore bucket."
  policy      = data.aws_iam_policy_document.server.json
}
