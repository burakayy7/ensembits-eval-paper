#!/usr/bin/env bash
# PHASE 2, STEP 0. Creates the three things the instance needs that do not exist yet: one S3 bucket, one IAM role and its instance profile.
# The IAM calls are writes to the account's IAM, so this is **not run without an explicit "yes" from the person who owns the account**.
# Nothing here has been run. It prints what it would do unless CONFIRM=yes.
set -euo pipefail
export AWS_PROFILE="${AWS_PROFILE:-proteincad}" AWS_PAGER=""
REGION=us-east-1
HERE="$(cd "$(dirname "$0")" && pwd)"
SUFFIX="$(openssl rand -hex 4)"
BUCKET="${BUCKET:-ensembits-md12-$SUFFIX}"
ROLE=ensembits-md12-instance
run() { echo "+ $*"; [ "${CONFIRM:-no}" = "yes" ] && "$@" || true; }

run aws s3api create-bucket --bucket "$BUCKET" --region $REGION
run aws s3api put-public-access-block --bucket "$BUCKET" --public-access-block-configuration \
    BlockPublicAcls=true,IgnorePublicAcls=true,BlockPublicPolicy=true,RestrictPublicBuckets=true
run aws s3api put-bucket-lifecycle-configuration --bucket "$BUCKET" --lifecycle-configuration \
    '{"Rules":[{"ID":"expire-exp12","Status":"Enabled","Filter":{"Prefix":"exp12/"},"Expiration":{"Days":14},"AbortIncompleteMultipartUpload":{"DaysAfterInitiation":2}}]}'

TRUST='{"Version":"2012-10-17","Statement":[{"Effect":"Allow","Principal":{"Service":"ec2.amazonaws.com"},"Action":"sts:AssumeRole"}]}'
run aws iam create-role --role-name $ROLE --assume-role-policy-document "$TRUST"
# IAM rejects a "Comment" key in a policy document, so the commentary in the proposed file is dropped here
POLICY="$(python3 -I -c 'import json,sys; d=json.load(open(sys.argv[1])); d.pop("Comment",None); print(json.dumps(d).replace("BUCKET", sys.argv[2]))' "$HERE/instance-policy.proposed.json" "$BUCKET")"
run aws iam put-role-policy --role-name $ROLE --policy-name exp12-bucket --policy-document "$POLICY"
run aws iam create-instance-profile --instance-profile-name $ROLE
run aws iam add-role-to-instance-profile --instance-profile-name $ROLE --role-name $ROLE
echo
echo "bucket: $BUCKET   instance profile: $ROLE   (launch.sh takes BUCKET=$BUCKET INSTANCE_PROFILE=$ROLE)"
echo "Removal afterwards: aws s3 rm s3://$BUCKET --recursive; aws s3api delete-bucket --bucket $BUCKET;"
echo "  aws iam remove-role-from-instance-profile ...; aws iam delete-instance-profile ...; aws iam delete-role-policy ...; aws iam delete-role ..."
