#!/usr/bin/env bash
# READ-ONLY. Everything that has to be true before experiment 12b is launched, checked without changing anything in the account:
# describe / get / list only. It creates no bucket, no role and no lifecycle rule, and it makes **no `aws iam` call at all** -- the instance
# profile `ensembits-md12-instance` already exists (experiment 12 ran with it) and nothing here may change an IAM policy.
#
#   BUCKET=ensembits-md12-ceb64b8c INSTANCE_PROFILE=ensembits-md12-instance bash preflight.sh
#
# It ends with launch.sh's dry run, which is also read-only: AWS validates the request and launches nothing (including the 150 GB volume
# size, which AWS checks against the AMI's snapshot and the account's EBS limits before it returns DryRunOperation).
set -uo pipefail
export AWS_PROFILE="${AWS_PROFILE:-proteincad}" AWS_PAGER=""
REGION=us-east-1
PREFIX="${PREFIX:-exp12/12b}"
: "${BUCKET:?set BUCKET to the experiment bucket}"
HERE="$(cd "$(dirname "$0")" && pwd)"
bad=0
say() { printf '%-58s %s\n' "$1" "$2"; }
check() { if [ "$2" = "$3" ]; then say "$1" "ok ($2)"; else say "$1" "NOT OK: $2 (wanted $3)"; bad=1; fi; }

echo "== who"
aws sts get-caller-identity --query '[Account,Arn]' --output text || { echo "SSO is not live: run  aws sso login --profile ${AWS_PROFILE}"; exit 2; }

echo
echo "== the bucket (same region as the instance, or every upload pays for crossing a region)"
loc="$(aws s3api get-bucket-location --bucket "$BUCKET" --query 'LocationConstraint' --output text 2>&1)"
[ "$loc" = "None" ] && loc=us-east-1
check "bucket region" "$loc" "$REGION"
# What may be under exp12/12b/. It was "nothing" until attempt 1 of 2026-12-28, which stopped at the free-space gate (exit 9) and left
# exactly these six keys. Attempt 2 overwrites every one of them, attempt 1's copies are kept in
# results/13-adk-1ake-largebox/attempt1_disk_gate/, and no S3 object is deleted -- not by this script and not by anybody.
# Anything under exp12/12b/ that is NOT in this list is refused: it would mean something else wrote there.
ALLOWED="bundle.tar s3_probe.txt bench.json bootstrap.log run.log summary.json"
echo "-- objects already under $PREFIX/ (allowed: nothing, or attempt 1's six keys; exp12/ beside it is experiment 12 and is not touched):"
aws s3api list-objects-v2 --bucket "$BUCKET" --prefix "$PREFIX/" --query 'Contents[].[Key,Size]' --output text || true
unexpected=""
for key in $(aws s3api list-objects-v2 --bucket "$BUCKET" --prefix "$PREFIX/" --query 'Contents[].Key' --output text 2>/dev/null); do
  name="${key##*/}"
  case " $ALLOWED " in *" $name "*) ;; *) unexpected="$unexpected $name";; esac
done
if [ -n "$unexpected" ]; then
  say "objects under $PREFIX/" "NOT OK: unexpected key(s):$unexpected"
  bad=1
else
  say "objects under $PREFIX/" "ok (empty, or only attempt 1's six keys, which attempt 2 overwrites)"
fi
echo "-- experiment 12's objects, for the record (count and total bytes):"
aws s3api list-objects-v2 --bucket "$BUCKET" --prefix "exp12/" --query '[length(Contents||`[]`),sum(Contents[].Size||`[0]`)]' --output text || true

echo
echo "== quota: On-Demand G and VT vCPUs in $REGION (one g6.xlarge needs 4)"
quota="$(aws service-quotas get-service-quota --region $REGION --service-code ec2 --quota-code L-DB2E81BA --query 'Quota.Value' --output text 2>&1)"
if [ "${quota%.*}" -ge 4 ] 2>/dev/null; then say "G and VT On-Demand vCPUs" "ok ($quota)"; else say "G and VT On-Demand vCPUs" "NOT OK: $quota"; bad=1; fi

echo
echo "== the AMI the launch would use"
aws ssm get-parameter --region $REGION \
  --name /aws/service/deeplearning/ami/x86_64/base-oss-nvidia-driver-gpu-ubuntu-22.04/latest/ami-id \
  --query 'Parameter.[Value,LastModifiedDate]' --output text || bad=1

echo
echo "== nothing is running or billing yet (us-east-1, us-east-2, us-west-2)"
bash "$HERE/teardown_check.sh" || bad=1

echo
echo "== launch.sh dry run (AWS validates the request; nothing is launched)"
# INSTANCE_PROFILE is passed through when it is set, so the dry run validates the --iam-instance-profile the live launch would use
# (without the role the instance cannot write its results and the runner would stop at its S3 probe). It is still a dry run.
BUCKET="$BUCKET" PREFIX="$PREFIX" INSTANCE_PROFILE="${INSTANCE_PROFILE:-}" bash "$HERE/launch.sh" || bad=1

echo
[ $bad -eq 0 ] && echo "PREFLIGHT OK" || echo "PREFLIGHT FOUND SOMETHING: read the lines marked NOT OK"
exit $bad
