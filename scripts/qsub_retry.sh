#!/usr/bin/env bash
# =============================================================================
# qsub_retry.sh -- PBS Pro submission with retries for transient failures
#
# MetaCentrum login nodes occasionally drop the Kerberos/GSS credential or the
# connection to the PBS server while a large Snakemake DAG is being submitted.
# A plain `qsub` then fails the whole workflow even though the cluster is fine.
# This wrapper retries with exponential backoff and, importantly, creates the
# directory of the ``-o`` catch-all log *before* qsub runs (qsub refuses to
# write into a missing directory).
#
# Usage (from profiles/metacentrum/config.yaml):
#   scripts/qsub_retry.sh -V -j oe -o /abs/checkout/logs/ -l select=... ...
#
# Environment overrides:
#   QSUB_BIN               qsub executable (default: qsub)
#   QSUB_RETRY_ATTEMPTS    total attempts, including the first (default: 5)
#   QSUB_RETRY_DELAY       first backoff in seconds (default: 5)
#   QSUB_RETRY_MAX_DELAY   backoff cap in seconds (default: 60)
#
# On success qsub's stdout (the PBS job id) is passed through unchanged, which
# is what Snakemake's cluster executor expects.  All diagnostics go to stderr.
#
# Caveat: if the server accepted a job but the response was lost, a retry can
# submit a duplicate.  PBS returns the job id synchronously, so this window is
# small; the alternative (failing the whole DAG on a transient auth drop) is
# worse for a 462-job workflow.
# =============================================================================
set -uo pipefail

QSUB_BIN="${QSUB_BIN:-qsub}"
MAX_ATTEMPTS="${QSUB_RETRY_ATTEMPTS:-5}"
BASE_DELAY="${QSUB_RETRY_DELAY:-5}"
MAX_DELAY="${QSUB_RETRY_MAX_DELAY:-60}"

# ---- make the -o destination exist (directory or parent of a file) --------
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
    if [[ "${args[$i]}" == "-o" ]] && ((i + 1 < ${#args[@]})); then
        out="${args[$((i + 1))]}"
        # PBS accepts [host:]path; only a local path can be created here.
        if [[ "$out" == *:* && "$out" != /* ]]; then
            out="${out#*:}"
        fi
        if [[ "$out" == */ ]]; then
            mkdir -p "$out" 2>/dev/null || true
        elif [[ -d "$out" ]]; then
            :
        else
            mkdir -p "$(dirname "$out")" 2>/dev/null || true
        fi
    fi
done

stdout_tmp="$(mktemp)"
stderr_tmp="$(mktemp)"
trap 'rm -f "$stdout_tmp" "$stderr_tmp"' EXIT

attempt=1
while ((attempt <= MAX_ATTEMPTS)); do
    "$QSUB_BIN" "$@" >"$stdout_tmp" 2>"$stderr_tmp"
    rc=$?
    if ((rc == 0)); then
        cat "$stdout_tmp"
        cat "$stderr_tmp" >&2
        exit 0
    fi

    # Preserve qsub's diagnostic in the Snakemake log before deciding.
    cat "$stderr_tmp" >&2
    if ((attempt >= MAX_ATTEMPTS)); then
        echo "qsub_retry: giving up after $attempt attempt(s) (exit $rc)" >&2
        cat "$stdout_tmp"
        exit "$rc"
    fi

    delay=$((BASE_DELAY * (1 << (attempt - 1))))
    ((delay > MAX_DELAY)) && delay=$MAX_DELAY
    echo "qsub_retry: attempt $attempt/$MAX_ATTEMPTS failed (exit $rc); " \
         "retrying in ${delay}s" >&2
    sleep "$delay"
    attempt=$((attempt + 1))
done

exit 1