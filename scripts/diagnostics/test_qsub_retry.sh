#!/usr/bin/env bash
# =============================================================================
# test_qsub_retry.sh -- offline test of scripts/qsub_retry.sh (no real qsub)
#
# A mock qsub fails twice with a Kerberos-like error and then succeeds.  The
# test checks that the wrapper (1) creates the -o directory, (2) retries, and
# (3) passes the PBS job id through on stdout.  It also asserts that the PBS
# profile no longer contains the invalid SGE `-cwd` flag.
# =============================================================================
set -euo pipefail

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

cat > "$WORK/qsub" <<'MOCK'
#!/usr/bin/env bash
count_file="$MOCK_COUNT"
n=0
[[ -f "$count_file" ]] && n=$(cat "$count_file")
n=$((n + 1))
echo "$n" > "$count_file"
if ((n < 3)); then
    echo "qsub: Kerberos credential expired (mock transient failure)" >&2
    exit 1
fi
echo "123456.pbs-m1.metacentrum.cz"
MOCK
chmod +x "$WORK/qsub"

export MOCK_COUNT="$WORK/count"
QSUB_BIN="$WORK/qsub" QSUB_RETRY_ATTEMPTS=4 QSUB_RETRY_DELAY=1 \
    "$PROJECT/scripts/qsub_retry.sh" -V -j oe -o "$WORK/logs/" \
    -l walltime=01:00:00 > "$WORK/stdout" 2> "$WORK/stderr"

[[ -d "$WORK/logs" ]] || { echo "FAIL: -o directory not created"; exit 1; }
[[ "$(cat "$WORK/count")" == "3" ]] || {
    echo "FAIL: expected 3 attempts, got $(cat "$WORK/count")"; exit 1; }
grep -q '^123456\.pbs-m1\.metacentrum\.cz$' "$WORK/stdout" || {
    echo "FAIL: job id not passed through"; cat "$WORK/stdout"; exit 1; }
grep -q 'retrying in 1s' "$WORK/stderr" || {
    echo "FAIL: retry diagnostic missing"; cat "$WORK/stderr"; exit 1; }
if grep -Eq '^[[:space:]]*[^#]*-cwd([[:space:]]|$)' \
        "$PROJECT/profiles/metacentrum/config.yaml"; then
    echo "FAIL: profile still passes SGE -cwd to qsub"; exit 1
fi
grep -q 'max-jobs-per-second: 1' "$PROJECT/profiles/metacentrum/config.yaml"
grep -q 'max-status-checks-per-second: 1' \
    "$PROJECT/profiles/metacentrum/config.yaml"
grep -q 'restart-times: 3' "$PROJECT/profiles/metacentrum/config.yaml"

echo "PASS: qsub_retry creates logs, retries twice, passes job id; profile clean"