#!/usr/bin/env bash
# STAGE 2 ONLY. Launches the one experiment-12b instance (apo 1AKE, large box). Nothing in this file has been run for real.
#
#   BUCKET=... INSTANCE_PROFILE=... bash launch.sh            # a dry run: AWS checks the request and launches nothing
#   BUCKET=... INSTANCE_PROFILE=... LAUNCH=yes bash launch.sh # launches (only after "Approved - launch" and the README freeze)
#
# Everything it fixes is experiment 12's, unchanged except the volume: us-east-1, g6.xlarge, On-Demand (no Spot: the account's Spot quota is 0),
# a **150 GB** gp3 root volume that is deleted with the instance (75 GB is the AMI's own snapshot size and the smallest AWS allows for it, but
# attempt 1 on 2026-12-28 measured only 22.77 GB of it free -- the AMI occupies about 52 GB -- and the runner's free-space gate stopped the run
# at exit 9; 150 GB leaves about 98 GB free, which is why it was raised), the default VPC and
# its default security group (no inbound rule from outside), a public IPv4 address only for the life of the instance, IMDSv2 required, and
# InstanceInitiatedShutdownBehavior=terminate so that `shutdown -h` inside the instance ends it. The first dead-man timer (90 minutes) is
# armed by user_data.sh before anything else runs; the runner re-arms it to projected hours + 3 h after the benchmark gate, and user_data.sh
# also passes --max-hours (below), so the runner stops itself before the budget could be spent twice. The timer is the final backstop.
#
# After a live launch this writes aws/last_instance_id.txt and aws/last_launch.json (instance id, AMI id, the SSM parameter's
# LastModifiedDate, subnet, prefix, budget, box-gate floor, --max-hours, bundle hash). If this script exits non-zero, run
# `aws ec2 describe-instances --region us-east-1 --filters Name=tag:Project,Values=ensembits-eval` before trying again: an instance can
# exist even when the CLI call failed, and in that case neither file was written.
#
# What is different from experiment 12: one state (1AKE) in a box of 9.00 nm as built, and **every S3 key goes under exp12/12b/**. The instance
# role's policy covers `exp12/*` and cannot be changed (IAM writes are neither wanted nor permitted here), so 12b borrows that bucket under
# its own sub-prefix; experiment 12's own objects sit beside it and must never be overwritten. A PREFIX of exactly `exp12` is refused.
set -euo pipefail

export AWS_PROFILE="${AWS_PROFILE:-proteincad}" AWS_PAGER=""
REGION=us-east-1
ITYPE=g6.xlarge
HOURLY_RATE=0.8048          # On-Demand list price read from the Pricing API on 2026-12-26
BUDGET_USD="${BUDGET_USD:-15}"
# The equilibrated box edge the runner's box gate insists on. 8.75 nm leaves 1.4592 nm against the largest diameter of experiment 12's clean
# 4AKE replicas (7.2908 nm) and 1.3108 nm against the 7.4392 nm of 1AKE_r1, which was itself touching its own image
# (results/13-adk-1ake-largebox/phase1_geometry.json) -- so the gate itself now guarantees the 1.2 nm clean line and not merely the 1.0 nm
# flag. The 9.00 nm build equilibrated to 8.8963 nm in a local full-schedule run (phase1_local.json); like for like (local mean of the last
# 20 ps against experiment 12's own mean of its last 20 ps) that local method read -0.088 % for 4AKE and +0.016 % for the small 1AKE box, so
# this floor sits 1.64 % below the measured prediction, about eighteen times that spread. (The 4AKE figure's own source file was truncated when
# the local job was stopped; it is recorded in phase1_local.json with that provenance and is not reconstructed. See README.md.)
MIN_EDGE_NM="${MIN_EDGE_NM:-8.75}"
# An upper bound on the runner's own wall clock, passed to --max-hours: the production hours $BUDGET_USD can buy at the all-in rate
# ($0.826238/h at a 150 GB volume), by the one cost formula of cost_plan.py, plus one hour. At $15 that is
# (15 - 0.15) / 0.826238 - 0.15 = 17.82 h, so 18.8 h.
# ($0.15, not $0.05, is the flat S3 charge since the dataset outputs made each replica's tar about 2.3 GB instead of about 290 MB.)
# It is a backstop for the case where the gate passed and production then crawled; the dead-man timer is still the final one.
MAX_HOURS="${MAX_HOURS:-18.8}"
PREFIX="${PREFIX:-exp12/12b}"
: "${BUCKET:?set BUCKET to the experiment bucket (same region as the instance)}"
case "$PREFIX" in
  exp12/12b|exp12/12b/*) ;;
  *) echo "refusing PREFIX=$PREFIX: experiment 12b writes under exp12/12b only (exp12/ holds experiment 12's results)"; exit 2;;
esac
HERE="$(cd "$(dirname "$0")" && pwd)"
EXP="$(cd "$HERE/.." && pwd)"
PROJECT="$(cd "$EXP/../.." && pwd)"
SYSTEMS="$PROJECT/data/13-adk-1ake-largebox/systems"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# 0. the box this is all about: refuse to launch experiment 12's small box, or the superseded 8.60 nm build, by mistake
python3 -I - "$SYSTEMS/1AKE_box.json" <<'PY' || exit 2
import json, math, sys
box = json.load(open(sys.argv[1]))["box_vectors_nm"]
edge = math.dist(box[0], (0.0, 0.0, 0.0))
print(f"built box edge: {edge:.4f} nm")
if edge < 8.90:
    print("refusing: experiment 12b needs the 9.00 nm build, not experiment 12's 6.775 nm box and not the superseded 8.60 nm one")
    raise SystemExit(1)
PY

# 1. the bundle: the runner and the hashed inputs, nothing else
mkdir -p "$WORK/bundle/md" "$WORK/bundle/systems"
cp "$EXP/md/run_explicit.py" "$WORK/bundle/md/"
cp "$SYSTEMS"/systems.json "$SYSTEMS"/references.npz "$SYSTEMS"/1AKE_solvated.pdb "$SYSTEMS"/1AKE_box.json "$WORK/bundle/systems/"
tar -C "$WORK/bundle" -cf "$WORK/bundle.tar" md systems
BUNDLE_SHA256="$(shasum -a 256 "$WORK/bundle.tar" | cut -d' ' -f1)"
echo "bundle: $(du -h "$WORK/bundle.tar" | cut -f1), sha256 $BUNDLE_SHA256"
BUNDLE_KEY="$PREFIX/bundle.tar"
[ "$BUNDLE_KEY" = "exp12/12b/bundle.tar" ] || { echo "refusing: the bundle key would be $BUNDLE_KEY"; exit 2; }

# 2. user data
sed -e "s|__BUCKET__|$BUCKET|" -e "s|__PREFIX__|$PREFIX|" -e "s|__HOURLY_RATE__|$HOURLY_RATE|" \
    -e "s|__BUDGET_USD__|$BUDGET_USD|" -e "s|__MIN_EDGE_NM__|$MIN_EDGE_NM|" -e "s|__MAX_HOURS__|$MAX_HOURS|" \
    -e "s|__BUNDLE_SHA256__|$BUNDLE_SHA256|" "$HERE/user_data.sh" > "$WORK/user_data.sh"
for ph in __BUCKET__ __PREFIX__ __HOURLY_RATE__ __BUDGET_USD__ __MIN_EDGE_NM__ __MAX_HOURS__ __BUNDLE_SHA256__; do
  if grep -q -- "$ph" "$WORK/user_data.sh"; then echo "refusing: $ph was left in the user data"; exit 2; fi
done

# The AMI id and the date that SSM parameter last changed: experiment 12 did not record its AMI id, and without the date there is no way to
# tell afterwards which image a run used. The physics is pinned by the wheel (openmm[cuda12]==8.6.1, numpy==2.4.6), not by the AMI.
read -r AMI AMI_LAST_MODIFIED <<<"$(aws ssm get-parameter --region $REGION \
        --name /aws/service/deeplearning/ami/x86_64/base-oss-nvidia-driver-gpu-ubuntu-22.04/latest/ami-id \
        --query 'Parameter.[Value,LastModifiedDate]' --output text)"
echo "AMI $AMI (SSM parameter last modified $AMI_LAST_MODIFIED)"

DRY=(--dry-run)
if [ "${LAUNCH:-no}" = "yes" ]; then
  : "${INSTANCE_PROFILE:?a live launch needs INSTANCE_PROFILE: without the role the instance cannot write its results and the runner would stop at its S3 probe}"
  DRY=()
  aws s3api put-object --bucket "$BUCKET" --key "$BUNDLE_KEY" --body "$WORK/bundle.tar" \
      --checksum-algorithm SHA256 >/dev/null
  echo "bundle uploaded to s3://$BUCKET/$BUNDLE_KEY"
fi

# 3. one instance, trying each default-VPC subnet in turn if the zone has no g6.xlarge capacity
PROFILE_ARG=()
[ -n "${INSTANCE_PROFILE:-}" ] && PROFILE_ARG=(--iam-instance-profile "Name=$INSTANCE_PROFILE")
for subnet in $(aws ec2 describe-subnets --region $REGION --filters Name=default-for-az,Values=true --query 'Subnets[].SubnetId' --output text); do
  out="$(aws ec2 run-instances --region $REGION ${DRY[@]+"${DRY[@]}"} --image-id "$AMI" --instance-type $ITYPE --count 1 \
      --subnet-id "$subnet" --associate-public-ip-address \
      --instance-initiated-shutdown-behavior terminate \
      --block-device-mappings 'DeviceName=/dev/sda1,Ebs={VolumeSize=150,VolumeType=gp3,DeleteOnTermination=true}' \
      --metadata-options HttpTokens=required,HttpEndpoint=enabled \
      ${PROFILE_ARG[@]+"${PROFILE_ARG[@]}"} \
      --user-data "file://$WORK/user_data.sh" \
      --tag-specifications 'ResourceType=instance,Tags=[{Key=Name,Value=exp12b-adk-1ake-largebox},{Key=Project,Value=ensembits-eval}]' \
                           'ResourceType=volume,Tags=[{Key=Name,Value=exp12b-adk-1ake-largebox},{Key=Project,Value=ensembits-eval}]' \
      --query 'Instances[0].InstanceId' --output text 2>&1)" && rc=0 || rc=$?
  if echo "$out" | grep -q "DryRunOperation"; then
    echo "dry run ok in $subnet: AWS would have launched it"
    echo "would record in aws/last_launch.json: ami=$AMI ami_ssm_last_modified=$AMI_LAST_MODIFIED subnet=$subnet prefix=$PREFIX max_hours=$MAX_HOURS"
    exit 0
  fi
  if [ $rc -eq 0 ]; then
    echo "$out" | tee "$HERE/last_instance_id.txt"
    printf '{\n "instance_id": "%s",\n "launched_utc": "%s",\n "region": "%s",\n "subnet": "%s",\n "instance_type": "%s",\n "ami_id": "%s",\n "ami_ssm_parameter_last_modified": "%s",\n "s3_prefix": "%s",\n "budget_usd": "%s",\n "box_gate_min_edge_nm": "%s",\n "max_hours": "%s",\n "bundle_sha256": "%s",\n "note": "the AMI is recorded because experiment 12 did not record its own; the physics is pinned by openmm[cuda12]==8.6.1 and numpy==2.4.6, not by the AMI"\n}\n' \
      "$out" "$(date -u +%FT%TZ)" "$REGION" "$subnet" "$ITYPE" "$AMI" "$AMI_LAST_MODIFIED" "$PREFIX" "$BUDGET_USD" "$MIN_EDGE_NM" "$MAX_HOURS" "$BUNDLE_SHA256" \
      > "$HERE/last_launch.json"
    echo "launched $out in $subnet on $AMI (SSM parameter last modified $AMI_LAST_MODIFIED); wrote aws/last_launch.json"
    exit 0
  fi
  echo "subnet $subnet: $out" | head -3
  case "$out" in *InsufficientInstanceCapacity*|*Unsupported*) continue;; *) exit 1;; esac
done
echo "no subnet had capacity"; exit 1
