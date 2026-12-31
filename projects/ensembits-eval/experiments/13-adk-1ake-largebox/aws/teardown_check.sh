#!/usr/bin/env bash
# Proves nothing is left running or billing: no non-terminated instance, no EBS volume, no Elastic IP and no NAT gateway, in all three regions
# the quotas were read in. Read-only. Exit status 1 if anything is found. The baseline before experiment 12 (2026-12-26) was all zeros, and
# after experiment 12 finished it was all zeros again. Identical to experiment 12's script; it is copied rather than shared because an
# experiment's `aws/` is the record of what that experiment ran.
set -uo pipefail
export AWS_PROFILE="${AWS_PROFILE:-proteincad}" AWS_PAGER=""
bad=0
for r in us-east-1 us-east-2 us-west-2; do
  inst="$(aws ec2 describe-instances --region $r --query 'Reservations[].Instances[?State.Name!=`terminated`].[InstanceId,State.Name]' --output text)"
  vols="$(aws ec2 describe-volumes --region $r --query 'Volumes[].[VolumeId,Size,State]' --output text)"
  eips="$(aws ec2 describe-addresses --region $r --query 'Addresses[].PublicIp' --output text)"
  nats="$(aws ec2 describe-nat-gateways --region $r --filter Name=state,Values=available,pending --query 'NatGateways[].NatGatewayId' --output text)"
  echo "$r  instances: [${inst:-none}]  volumes: [${vols:-none}]  elastic IPs: [${eips:-none}]  NAT gateways: [${nats:-none}]"
  [ -n "$inst$vols$eips$nats" ] && bad=1
done
[ $bad -eq 0 ] && echo "CLEAN: 0 instances, 0 volumes, 0 elastic IPs, 0 NAT gateways" || echo "NOT CLEAN"
exit $bad
