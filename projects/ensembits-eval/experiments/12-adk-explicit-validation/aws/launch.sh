#!/usr/bin/env bash
# PHASE 2 ONLY. Launches the one experiment-12 instance. Nothing in this file has been run for real.
#
#   BUCKET=... INSTANCE_PROFILE=... bash launch.sh            # a dry run: AWS checks the request and launches nothing
#   BUCKET=... INSTANCE_PROFILE=... LAUNCH=yes bash launch.sh # launches (only after "Approved - launch" and the README freeze)
#
# What it fixes, from the cost plan: us-east-1, g6.xlarge, On-Demand (no Spot: the account's Spot quota is 0), a 75 GB gp3 root volume that
# is deleted with the instance (75 GB is the AMI's own snapshot size, the smallest AWS allows for it), the default VPC and its default
# security group (no inbound rule from outside), a public IPv4 address only for the life of the instance, IMDSv2 required, and
# InstanceInitiatedShutdownBehavior=terminate so that `shutdown -h` inside the instance ends it. The first dead-man timer (90 minutes) is
# armed by user_data.sh before anything else runs; the runner re-arms it to projected hours + 3 h after the benchmark gate.
set -euo pipefail

export AWS_PROFILE="${AWS_PROFILE:-proteincad}" AWS_PAGER=""
REGION=us-east-1
ITYPE=g6.xlarge
HOURLY_RATE=0.8048          # On-Demand list price read from the Pricing API on 2026-12-26
PREFIX="${PREFIX:-exp12}"
: "${BUCKET:?set BUCKET to the experiment bucket (same region as the instance)}"
HERE="$(cd "$(dirname "$0")" && pwd)"
EXP="$(cd "$HERE/.." && pwd)"
PROJECT="$(cd "$EXP/../.." && pwd)"
SYSTEMS="$PROJECT/data/12-adk-explicit-validation/systems"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# 1. the bundle: the runner and the hashed inputs, nothing else
mkdir -p "$WORK/bundle/md" "$WORK/bundle/systems"
cp "$EXP/md/run_explicit.py" "$WORK/bundle/md/"
cp "$SYSTEMS"/systems.json "$SYSTEMS"/references.npz "$SYSTEMS"/4AKE_solvated.pdb "$SYSTEMS"/1AKE_solvated.pdb \
   "$SYSTEMS"/4AKE_box.json "$SYSTEMS"/1AKE_box.json "$WORK/bundle/systems/"
tar -C "$WORK/bundle" -cf "$WORK/bundle.tar" md systems
BUNDLE_SHA256="$(shasum -a 256 "$WORK/bundle.tar" | cut -d' ' -f1)"
echo "bundle: $(du -h "$WORK/bundle.tar" | cut -f1), sha256 $BUNDLE_SHA256"

# 2. user data
sed -e "s|__BUCKET__|$BUCKET|" -e "s|__PREFIX__|$PREFIX|" -e "s|__HOURLY_RATE__|$HOURLY_RATE|" \
    -e "s|__BUNDLE_SHA256__|$BUNDLE_SHA256|" "$HERE/user_data.sh" > "$WORK/user_data.sh"

AMI="$(aws ssm get-parameter --region $REGION --name /aws/service/deeplearning/ami/x86_64/base-oss-nvidia-driver-gpu-ubuntu-22.04/latest/ami-id \
        --query Parameter.Value --output text)"
echo "AMI $AMI"

DRY=(--dry-run)
if [ "${LAUNCH:-no}" = "yes" ]; then
  : "${INSTANCE_PROFILE:?a live launch needs INSTANCE_PROFILE: without the role the instance cannot write its results and the runner would stop at its S3 probe}"
  DRY=()
  aws s3api put-object --bucket "$BUCKET" --key "$PREFIX/bundle.tar" --body "$WORK/bundle.tar" \
      --checksum-algorithm SHA256 >/dev/null
  echo "bundle uploaded to s3://$BUCKET/$PREFIX/bundle.tar"
fi

# 3. one instance, trying each default-VPC subnet in turn if the zone has no g6.xlarge capacity
PROFILE_ARG=()
[ -n "${INSTANCE_PROFILE:-}" ] && PROFILE_ARG=(--iam-instance-profile "Name=$INSTANCE_PROFILE")
for subnet in $(aws ec2 describe-subnets --region $REGION --filters Name=default-for-az,Values=true --query 'Subnets[].SubnetId' --output text); do
  out="$(aws ec2 run-instances --region $REGION ${DRY[@]+"${DRY[@]}"} --image-id "$AMI" --instance-type $ITYPE --count 1 \
      --subnet-id "$subnet" --associate-public-ip-address \
      --instance-initiated-shutdown-behavior terminate \
      --block-device-mappings 'DeviceName=/dev/sda1,Ebs={VolumeSize=75,VolumeType=gp3,DeleteOnTermination=true}' \
      --metadata-options HttpTokens=required,HttpEndpoint=enabled \
      ${PROFILE_ARG[@]+"${PROFILE_ARG[@]}"} \
      --user-data "file://$WORK/user_data.sh" \
      --tag-specifications 'ResourceType=instance,Tags=[{Key=Name,Value=exp12-adk-explicit},{Key=Project,Value=ensembits-eval}]' \
                           'ResourceType=volume,Tags=[{Key=Name,Value=exp12-adk-explicit},{Key=Project,Value=ensembits-eval}]' \
      --query 'Instances[0].InstanceId' --output text 2>&1)" && rc=0 || rc=$?
  if echo "$out" | grep -q "DryRunOperation"; then echo "dry run ok in $subnet: AWS would have launched it"; exit 0; fi
  if [ $rc -eq 0 ]; then echo "$out" | tee "$HERE/last_instance_id.txt"; echo "launched $out in $subnet"; exit 0; fi
  echo "subnet $subnet: $out" | head -3
  case "$out" in *InsufficientInstanceCapacity*|*Unsupported*) continue;; *) exit 1;; esac
done
echo "no subnet had capacity"; exit 1
