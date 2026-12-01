#!/usr/bin/env bash
#
# push.sh — one-command GitHub sync.
#
# DEFAULT PATH (since 2026-12-02): plain `git push` over SSH.
# -------------------------------------------------------------
# The account's SSH public key is registered, so:
#
#   git remote set-url origin git@ssh.github.com:<owner>/<repo>.git
#
# and a normal `git push` works.  SSH is the primary channel because it
# has no token expiry, and it sidesteps the flaky github.com HTTPS
# route entirely (see ~/.ssh/config, which maps github.com and
# ssh.github.com to HostName ssh.github.com + Port 22).
#
# FALLBACK PATH: tools/push_via_api.py replays the local history through
# the REST API (blobs -> trees -> commits -> refs).  It is kept because
# api.github.com is fast and reliable here even when github.com is not.
# It needs a PAT:
#
#       export GITHUB_TOKEN=ghp_xxx
#
# Force the API path with:  FORCE_API=1 ./push.sh
#
# PREREQUISITES (API path only)
# -----------------------------
#   A PAT with `public_repo` (classic) or repo read/write (fine-grained)
#   for the target account.  Export it, do not commit it.
#
# USAGE
# -----
#   ./push.sh                      # push master to $REPO
#   REPO=owner/name ./push.sh      # override the target repository
#   BRANCH=main ./push.sh          # override the branch
#   FORCE_API=1 ./push.sh          # use the REST API path instead of SSH
#
# SSH KEY SETUP (already done for this account, kept for reference)
# ------------------------------------------------------------------
#   cat ~/.ssh/id_ed25519_goldbach.pub
#   # -> GitHub -> Settings -> SSH and GPG keys -> New SSH key
#
set -euo pipefail

REPO_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$REPO_DIR"

GIT_USER="${GIT_USER:-nondev10}"
REPO_NAME="${REPO_NAME:-goldbach-bot}"
REPO="${REPO:-${GIT_USER}/${REPO_NAME}}"
BRANCH="${BRANCH:-$(git rev-parse --abbrev-ref HEAD)}"

SSH_URL="git@ssh.github.com:${REPO}.git"
if [ "$(git remote get-url origin 2>/dev/null || echo '')" != "$SSH_URL" ]; then
    git remote set-url origin "$SSH_URL"
fi

echo "=== 目标仓库: https://github.com/${REPO} (branch: ${BRANCH}) ==="
echo "=== remote: $(git remote get-url origin) ==="
echo

git add -A
if git diff --cached --quiet; then
    echo "== 没有待提交的改动 =="
else
    git commit -q -m "$(cat <<'EOF'
Update Goldbach research toolkit

Co-Authored-By: OpenClaw <noreply@openclaw.ai>
EOF
)"
    echo "== 已提交 =="
fi

echo
if [ "${FORCE_API:-0}" != "1" ]; then
    echo "=== 通过 SSH 推送（git push）==="
    git push origin "$BRANCH"
    echo
    echo "✅ 推送完成: https://github.com/${REPO}/tree/${BRANCH}"
    exit 0
fi

if [ -z "${GITHUB_TOKEN:-}" ]; then
    echo "!! FORCE_API=1 但没有设置 GITHUB_TOKEN" >&2
    echo >&2
    echo "   export GITHUB_TOKEN=ghp_xxx    # classic PAT，勾 public_repo" >&2
    echo "   export GITHUB_TOKEN=github_pat_xxx   # fine-grained PAT，勾 repo" >&2
    exit 1
fi

echo "=== 通过 REST API 推送（绕过不稳定的 github.com HTTPS）==="
python3 tools/push_via_api.py --repo "$REPO" --local . --branch "$BRANCH"

echo
echo "✅ 推送完成: https://github.com/${REPO}/tree/${BRANCH}"
