variable "aws_region" {
  description = "AWS region to deploy into."
  type        = string
}

variable "name_prefix" {
  description = "Prefix for the names of all resources (queues, job definitions, roles, ...)."
  type        = string
  default     = "deepchem-server"
}

variable "tags" {
  description = "Extra tags applied to every resource."
  type        = map(string)
  default     = {}
}

# ---- S3 ----
variable "s3_bucket_name" {
  description = "Name of the S3 bucket holding the datastore and job files (globally unique)."
  type        = string
}

variable "s3_force_destroy" {
  description = "Allow terraform destroy to delete the bucket even if it contains objects."
  type        = bool
  default     = false
}

# ---- ECR ----
variable "ecr_repository_name" {
  description = "ECR repository name. Defaults to name_prefix."
  type        = string
  default     = null
}

variable "ecr_keep_last_images" {
  description = "Number of images kept by the ECR lifecycle policy."
  type        = number
  default     = 30
}

variable "ecr_force_delete" {
  description = "Allow terraform destroy to delete the repository even if it contains images."
  type        = bool
  default     = false
}

variable "cpu_image_tag" {
  description = "Image tag used by the CPU job definition."
  type        = string
  default     = "latest"
}

variable "gpu_image_tag" {
  description = "Image tag used by the GPU job definition (build with Dockerfile.gpu)."
  type        = string
  default     = "gpu-latest"
}

# ---- Network ----
variable "create_vpc" {
  description = "Create a VPC for Batch. Set to false to use existing_vpc_id / existing_subnet_ids."
  type        = bool
  default     = true
}

variable "vpc_cidr" {
  description = "CIDR of the created VPC."
  type        = string
  default     = "10.20.0.0/16"
}

variable "public_subnet_cidrs" {
  description = "CIDRs of the created public subnets (one per availability zone, at least 2)."
  type        = list(string)
  default     = ["10.20.0.0/20", "10.20.16.0/20"]
}

variable "existing_vpc_id" {
  description = "VPC to use when create_vpc is false."
  type        = string
  default     = null
}

variable "existing_subnet_ids" {
  description = "Subnets to use when create_vpc is false. They need a route to ECR/S3/CloudWatch (internet or VPC endpoints)."
  type        = list(string)
  default     = []
}

# ---- CPU compute ----
variable "cpu_instance_types" {
  description = "Instance types for the CPU compute environments (spot and dedicated)."
  type        = list(string)
  default     = ["optimal"]
}

variable "cpu_max_vcpus" {
  description = "Maximum vCPUs of each CPU compute environment (spot and dedicated)."
  type        = number
  default     = 64
}

variable "cpu_job_vcpus" {
  description = "vCPUs requested by the CPU job definition."
  type        = number
  default     = 4
}

variable "cpu_job_memory_mib" {
  description = "Memory (MiB) requested by the CPU job definition."
  type        = number
  default     = 16384
}

# ---- GPU compute ----
variable "enable_gpu" {
  description = "Create the GPU compute environments (spot and dedicated), queues and job definition."
  type        = bool
  default     = false
}

variable "gpu_instance_types" {
  description = "Instance types for the GPU compute environments (spot and dedicated)."
  type        = list(string)
  default     = ["g4dn.xlarge"]
}

variable "gpu_max_vcpus" {
  description = "Maximum vCPUs of each GPU compute environment (spot and dedicated)."
  type        = number
  default     = 16
}

variable "gpu_job_vcpus" {
  description = "vCPUs requested by the GPU job definition."
  type        = number
  default     = 4
}

variable "gpu_job_memory_mib" {
  description = "Memory (MiB) requested by the GPU job definition."
  type        = number
  default     = 15000
}

# ---- Common job settings ----
variable "root_volume_size_gb" {
  description = "Root EBS volume size (GiB) of Batch instances."
  type        = number
  default     = 100
}

variable "job_timeout_seconds" {
  description = "Per-attempt timeout of jobs."
  type        = number
  default     = 86400
}

variable "log_retention_days" {
  description = "CloudWatch log retention."
  type        = number
  default     = 30
}
