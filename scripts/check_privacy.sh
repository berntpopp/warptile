#!/usr/bin/env bash
# Offline privacy, credential, and local/HPC path leak gate for public-repo hygiene.
# Runs inside `make quality` and CI to prevent accidental commits of secrets,
# local home paths, cluster/HPC infrastructure, private IPs, or internal scratch dirs.
set -euo pipefail

SELF="scripts/check_privacy.sh"
FAIL=0

check_regex() {
    local label="$1"
    local pattern="$2"
    local exclude="${3:-}"
    local hits
    hits="$(git grep -nI -E -e "$pattern" -- . ":(exclude)$SELF" ":(exclude)Cargo.lock" || true)"
    if [[ -n "$exclude" && -n "$hits" ]]; then
        hits="$(printf '%s\n' "$hits" | grep -Ev "$exclude" || true)"
    fi
    if [[ -n "$hits" ]]; then
        echo "[check_privacy] FAIL ($label):" >&2
        printf '%s\n' "$hits" | head -n 20 >&2
        FAIL=1
    fi
}

# 1. Tracked internal/scratch directories and credential files that must never be committed.
FORBIDDEN_PATHS="$(git ls-files -- .planning .claude dist '*.pem' '*.key' '.env' '.env.*' || true)"
if [[ -n "$FORBIDDEN_PATHS" ]]; then
    echo "[check_privacy] FAIL (forbidden tracked paths):" >&2
    printf '%s\n' "$FORBIDDEN_PATHS" >&2
    FAIL=1
fi

# 2. Private keys, cloud/API tokens, and service-account credentials.
check_regex "private key material" \
    '-----BEGIN ([A-Z0-9 ]+ )?PRIVATE KEY-----' \
    'AGENTS\.md:'
check_regex "cloud or API token" \
    '(ghp_[A-Za-z0-9]{30,}|gho_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{20,}|AKIA[0-9A-Z]{16}|AIza[0-9A-Za-z_-]{35}|sk-(ant|proj)-[A-Za-z0-9_-]{20,}|"type"[[:space:]]*:[[:space:]]*"service_account")' \
    'AKIAIOSFODNN7EXAMPLE'

# 3. Local workstation home paths (allow only generic synthetic placeholders and CI runner).
check_regex "local /home/<user> path" \
    '/home/[A-Za-z0-9._-]+/' \
    '/home/(alice|bob|user|runner|example|x|smith|local-nvme)/'
check_regex "local /Users/<user> path" \
    '/Users/[A-Za-z0-9._-]+/' \
    '/Users/(alice|bob|user|runner|example)/'

# 4. Institutional HPC/cluster root mounts and hostnames.
check_regex "HPC/cluster mount or hostname" \
    '((^|[^/A-Za-z0-9_-])/ifs/|(^|[^/A-Za-z0-9_-])/gpfs/|(^|[^/A-Za-z0-9_-])/work/groups/|/data/cephfs|hpc-login-[0-9]+|hpc-cpu-[0-9]+)' \
    '^AGENTS\.md:'

# 5. Private RFC-1918 IPv4 addresses (prefer RFC-5737 192.0.2.0/24 or 127.0.0.1 in tests/docs).
check_regex "private RFC-1918 IPv4 address" \
    '\b(10\.[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}|172\.(1[6-9]|2[0-9]|3[01])\.[0-9]{1,3}\.[0-9]{1,3}|192\.168\.[0-9]{1,3}\.[0-9]{1,3})\b' \
    '10\.0\.0\.0/8|172\.16\.0\.0/12|192\.168\.0\.0/16|store_lock_cluster\.rs:.*10\.0\.0\.[123]'

# 6. Personal consumer email addresses in tracked files.
check_regex "personal email address" \
    '[A-Za-z0-9._%+-]+@(gmail|yahoo|hotmail|outlook|icloud)\.com' \
    'AGENTS\.md:'

if [[ "$FAIL" -ne 0 ]]; then
    echo "[check_privacy] Privacy/security leak check FAILED." >&2
    exit 1
fi

echo "[check_privacy] Privacy, credential, and path hygiene gate PASSED."
