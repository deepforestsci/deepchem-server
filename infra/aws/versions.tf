terraform {
  required_version = ">= 1.5"

  required_providers {
    aws = {
      source  = "hashicorp/aws"
      version = "~> 5.70" # compute_environment_order on aws_batch_job_queue
    }
  }

  # State is local by default. To keep state in S3, copy backend.tf.example to
  # backend.tf and fill in your own bucket.
}

provider "aws" {
  region = var.aws_region

  default_tags {
    tags = merge({ Project = var.name_prefix, ManagedBy = "terraform" }, var.tags)
  }
}

data "aws_caller_identity" "current" {}
data "aws_partition" "current" {}
data "aws_availability_zones" "available" {
  state = "available"
}
