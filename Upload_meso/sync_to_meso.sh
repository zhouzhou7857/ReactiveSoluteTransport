#!/usr/bin/env bash
set -euo pipefail

REMOTE_HOST="${REMOTE_HOST:-meso-umontpellier}"
REMOTE_DIR="${REMOTE_DIR:-/home/zhouw/work_reactive_transport_dfn}"
UPLOAD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

DRY_RUN=0
DELETE_REMOTE=0
SUBMIT_JOB=""

usage() {
  cat <<'USAGE'
Usage:
  Upload_meso/sync_to_meso.sh [options]

Options:
  -n, --dry-run          Show what would be uploaded without changing remote files.
      --delete           Delete remote files that are absent from Upload_meso.
      --submit JOB       Run "sbatch JOB" on the remote after a successful sync.
      --remote-host HOST Override SSH host alias. Default: meso-umontpellier.
      --remote-dir DIR   Override remote project directory.
  -h, --help             Show this help.

Environment overrides:
  REMOTE_HOST=meso-umontpellier
  REMOTE_DIR=/home/zhouw/work_reactive_transport_dfn

Upload_meso is synced as a remote-project-root mirror. For example:
  Upload_meso/Input/foo.txt   ->  REMOTE_DIR/Input/foo.txt
  Upload_meso/scripts/run.py  ->  REMOTE_DIR/scripts/run.py
  Upload_meso/job.sbatch      ->  REMOTE_DIR/job.sbatch
USAGE
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -n|--dry-run)
      DRY_RUN=1
      shift
      ;;
    --delete)
      DELETE_REMOTE=1
      shift
      ;;
    --submit)
      if [[ $# -lt 2 ]]; then
        echo "error: --submit requires a job file path" >&2
        exit 2
      fi
      SUBMIT_JOB="$2"
      shift 2
      ;;
    --remote-host)
      if [[ $# -lt 2 ]]; then
        echo "error: --remote-host requires a value" >&2
        exit 2
      fi
      REMOTE_HOST="$2"
      shift 2
      ;;
    --remote-dir)
      if [[ $# -lt 2 ]]; then
        echo "error: --remote-dir requires a value" >&2
        exit 2
      fi
      REMOTE_DIR="$2"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "error: unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

RSYNC_OPTS=(
  -avh
  --progress
  --exclude=README.md
  --exclude=sync_to_meso.sh
  --exclude=.gitkeep
  --exclude=.DS_Store
  --exclude='__pycache__/'
  --exclude='*.pyc'
)

if [[ "$DRY_RUN" -eq 1 ]]; then
  RSYNC_OPTS+=(--dry-run)
fi

if [[ "$DELETE_REMOTE" -eq 1 ]]; then
  RSYNC_OPTS+=(--delete)
fi

echo "Remote: ${REMOTE_HOST}:${REMOTE_DIR}"
echo "Source: ${UPLOAD_DIR}/"

ssh -o BatchMode=yes "$REMOTE_HOST" "mkdir -p '$REMOTE_DIR'"
rsync "${RSYNC_OPTS[@]}" "${UPLOAD_DIR}/" "${REMOTE_HOST}:${REMOTE_DIR}/"

if [[ -n "$SUBMIT_JOB" ]]; then
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "Dry-run mode: skipping sbatch ${SUBMIT_JOB}"
  else
    ssh -o BatchMode=yes "$REMOTE_HOST" "cd '$REMOTE_DIR' && sbatch '$SUBMIT_JOB'"
  fi
fi

