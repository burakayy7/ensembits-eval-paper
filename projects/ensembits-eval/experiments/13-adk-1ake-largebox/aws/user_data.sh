#!/bin/bash
# First-boot script for the experiment-12b instance. launch.sh substitutes the seven __PLACEHOLDERS__ and passes the result as user data.
# It runs as root on the AWS Deep Learning Base OSS Nvidia Driver GPU AMI (Ubuntu 22.04). It opens no port and needs no ssh key: the instance
# fetches its inputs from one S3 bucket and writes its results to the same bucket under one prefix, with a role that can touch that bucket
# and nothing else. It is experiment 12's user_data.sh with the prefix, the work directory, the budget and the box-gate reference changed.
#
# Guardrails, in the order they matter:
#   1. A dead-man timer is the FIRST thing this script does (90 minutes, enough for the install and the benchmark gate). The runner re-arms it
#      to (projected hours + 3 h) once the gate has passed. The instance was launched with InstanceInitiatedShutdownBehavior=terminate, so
#      `shutdown -h` ends the instance and, with DeleteOnTermination, its disk. **The timer is the final backstop and nothing below replaces it.**
#   2. The runner is given --max-hours as well: an upper bound on its own wall clock, from the same cost cap (the production hours the budget
#      buys at the all-in rate, plus one hour). It stops the run before the next replica if production crawled after the gate passed.
#   3. Any error in this script uploads the bootstrap log and shuts the machine down.
set -uo pipefail
exec > >(tee -a /var/log/exp12b-bootstrap.log) 2>&1

BUCKET="__BUCKET__"
PREFIX="__PREFIX__"
RATE="__HOURLY_RATE__"
BUDGET="__BUDGET_USD__"
MIN_EDGE="__MIN_EDGE_NM__"
MAX_HOURS="__MAX_HOURS__"
BUNDLE_SHA256="__BUNDLE_SHA256__"
WORK=/opt/exp12b

shutdown -h +90 "exp12b dead-man timer (bootstrap)" || true

die() {
  echo "BOOTSTRAP FAILED: $1"
  aws s3 cp /var/log/exp12b-bootstrap.log "s3://${BUCKET}/${PREFIX}/bootstrap.log" || true
  shutdown -h now
  exit 1
}

case "$PREFIX" in
  exp12/12b|exp12/12b/*) ;;
  *) die "the prefix $PREFIX is not under exp12/12b: experiment 12's results are not to be touched";;
esac

echo "== $(date -u +%FT%TZ) boot"
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv || die "no NVIDIA GPU visible"
command -v aws >/dev/null || python3 -m pip install -q awscli || die "no aws cli"

mkdir -p "$WORK" && cd "$WORK" || die "no work dir"
aws s3 cp "s3://${BUCKET}/${PREFIX}/bundle.tar" bundle.tar || die "could not fetch the input bundle"
echo "${BUNDLE_SHA256}  bundle.tar" | sha256sum -c - || die "bundle checksum mismatch"
tar -xf bundle.tar || die "could not unpack the bundle"

python3 -m venv /opt/md || { apt-get update -qq && apt-get install -y -qq python3-venv && python3 -m venv /opt/md; } || die "no venv"
/opt/md/bin/pip install -q --upgrade pip || die "pip upgrade"
/opt/md/bin/pip install -q 'openmm[cuda12]==8.6.1' 'numpy==2.4.6' || die "could not install OpenMM 8.6.1 with CUDA 12"

probe() {
  /opt/md/bin/python -I - <<'PY'
import openmm
from openmm import Platform, System, Context, VerletIntegrator
print("openmm", openmm.__version__, [Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())])
s = System(); s.addParticle(1.0)
c = Context(s, VerletIntegrator(0.001), Platform.getPlatformByName("CUDA"), {"Precision": "mixed"})
print("CUDA context ok, device:", Platform.getPlatformByName("CUDA").getPropertyValue(c, "DeviceName"))
PY
}
probe || {
  echo "CUDA probe failed with the wheel's own compiler; trying the toolkit on the AMI"
  [ -x /usr/local/cuda/bin/nvcc ] && export OPENMM_CUDA_COMPILER=/usr/local/cuda/bin/nvcc
  probe || die "OpenMM cannot make a CUDA context on this machine"
}

echo "== $(date -u +%FT%TZ) starting the runner"
/opt/md/bin/python -I md/run_explicit.py all --systems systems --out "$WORK/out" \
  --s3-bucket "$BUCKET" --s3-prefix "$PREFIX" --hourly-rate "$RATE" --budget-usd "$BUDGET" \
  --box-gate-min-edge-nm "$MIN_EDGE" --max-hours "$MAX_HOURS" --terminate-on-exit
code=$?
echo "== $(date -u +%FT%TZ) runner exited with code $code"
aws s3 cp /var/log/exp12b-bootstrap.log "s3://${BUCKET}/${PREFIX}/bootstrap.log" || true
shutdown -h now
