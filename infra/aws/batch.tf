resource "aws_launch_template" "batch" {
  name_prefix = "${var.name_prefix}-batch-"

  block_device_mappings {
    device_name = "/dev/xvda"

    ebs {
      volume_size           = var.root_volume_size_gb
      volume_type           = "gp3"
      delete_on_termination = true
      encrypted             = true
    }
  }

  update_default_version = true
}

locals {
  # One compute environment + queue per compute/capacity combination.
  # GPU environments exist only when enable_gpu is true.
  batch_environments = {
    for k, v in {
      cpu_spot = {
        compute        = "cpu"
        spot           = true
        instance_types = var.cpu_instance_types
        max_vcpus      = var.cpu_max_vcpus
        image_type     = null
      }
      cpu_dedicated = {
        compute        = "cpu"
        spot           = false
        instance_types = var.cpu_instance_types
        max_vcpus      = var.cpu_max_vcpus
        image_type     = null
      }
      gpu_spot = {
        compute        = "gpu"
        spot           = true
        instance_types = var.gpu_instance_types
        max_vcpus      = var.gpu_max_vcpus
        image_type     = "ECS_AL2_NVIDIA"
      }
      gpu_dedicated = {
        compute        = "gpu"
        spot           = false
        instance_types = var.gpu_instance_types
        max_vcpus      = var.gpu_max_vcpus
        image_type     = "ECS_AL2_NVIDIA"
      }
    } : k => v if v.compute == "cpu" || var.enable_gpu
  }
}

resource "aws_batch_compute_environment" "this" {
  for_each                        = local.batch_environments
  compute_environment_name_prefix = "${var.name_prefix}-${replace(each.key, "_", "-")}-"
  type                            = "MANAGED"
  service_role                    = aws_iam_role.batch_service.arn

  compute_resources {
    type                = each.value.spot ? "SPOT" : "EC2"
    allocation_strategy = each.value.spot ? "SPOT_CAPACITY_OPTIMIZED" : "BEST_FIT_PROGRESSIVE"
    spot_iam_fleet_role = each.value.spot ? aws_iam_role.spot_fleet.arn : null
    min_vcpus           = 0
    desired_vcpus       = 0
    max_vcpus           = each.value.max_vcpus
    instance_type       = each.value.instance_types
    instance_role       = aws_iam_instance_profile.instance.arn
    subnets             = local.subnet_ids
    security_group_ids  = [aws_security_group.batch.id]

    dynamic "ec2_configuration" {
      for_each = each.value.image_type == null ? [] : [each.value.image_type]
      content {
        image_type = ec2_configuration.value
      }
    }

    launch_template {
      launch_template_id = aws_launch_template.batch.id
      version            = "$Latest"
    }
  }

  lifecycle {
    create_before_destroy = true
    ignore_changes        = [compute_resources[0].desired_vcpus]
  }

  depends_on = [aws_iam_role_policy_attachment.batch_service]
}

resource "aws_batch_job_queue" "this" {
  for_each = local.batch_environments
  name     = "${var.name_prefix}-${replace(each.key, "_", "-")}"
  state    = "ENABLED"
  priority = 1

  compute_environment_order {
    order               = 1
    compute_environment = aws_batch_compute_environment.this[each.key].arn
  }
}

# Job definitions are per compute type; capacity (spot/dedicated) is chosen by the queue.
resource "aws_batch_job_definition" "cpu" {
  name                  = local.cpu_name
  type                  = "container"
  platform_capabilities = ["EC2"]

  container_properties = jsonencode({
    image            = "${aws_ecr_repository.this.repository_url}:${var.cpu_image_tag}"
    command          = ["python", "-m", "deepchem_server.worker"]
    jobRoleArn       = aws_iam_role.job.arn
    executionRoleArn = aws_iam_role.execution.arn
    resourceRequirements = [
      { type = "VCPU", value = tostring(var.cpu_job_vcpus) },
      { type = "MEMORY", value = tostring(var.cpu_job_memory_mib) },
    ]
    environment = [
      { name = "DEEPCHEM_DATASTORE_BACKEND", value = "s3" },
      { name = "DEEPCHEM_COMPUTE_BACKEND", value = "local" },
      { name = "DEEPCHEM_S3_BUCKET", value = aws_s3_bucket.data.bucket },
      { name = "DEEPCHEM_AWS_REGION", value = var.aws_region },
      { name = "AWS_DEFAULT_REGION", value = var.aws_region },
    ]
    logConfiguration = {
      logDriver = "awslogs"
      options = {
        "awslogs-group"         = aws_cloudwatch_log_group.batch.name
        "awslogs-region"        = var.aws_region
        "awslogs-stream-prefix" = "cpu"
      }
    }
  })

  timeout {
    attempt_duration_seconds = var.job_timeout_seconds
  }
}

resource "aws_batch_job_definition" "gpu" {
  count                 = var.enable_gpu ? 1 : 0
  name                  = local.gpu_name
  type                  = "container"
  platform_capabilities = ["EC2"]

  container_properties = jsonencode({
    image            = "${aws_ecr_repository.this.repository_url}:${var.gpu_image_tag}"
    command          = ["python", "-m", "deepchem_server.worker"]
    jobRoleArn       = aws_iam_role.job.arn
    executionRoleArn = aws_iam_role.execution.arn
    resourceRequirements = [
      { type = "VCPU", value = tostring(var.gpu_job_vcpus) },
      { type = "MEMORY", value = tostring(var.gpu_job_memory_mib) },
      { type = "GPU", value = "1" },
    ]
    environment = [
      { name = "DEEPCHEM_DATASTORE_BACKEND", value = "s3" },
      { name = "DEEPCHEM_COMPUTE_BACKEND", value = "local" },
      { name = "DEEPCHEM_S3_BUCKET", value = aws_s3_bucket.data.bucket },
      { name = "DEEPCHEM_AWS_REGION", value = var.aws_region },
      { name = "AWS_DEFAULT_REGION", value = var.aws_region },
    ]
    logConfiguration = {
      logDriver = "awslogs"
      options = {
        "awslogs-group"         = aws_cloudwatch_log_group.batch.name
        "awslogs-region"        = var.aws_region
        "awslogs-stream-prefix" = "gpu"
      }
    }
  })

  timeout {
    attempt_duration_seconds = var.job_timeout_seconds
  }
}
