#!/usr/bin/env bash
#
# push.sh — one-command GitHub sync.
#
# WHY THIS IS MORE COMPLICATED THAN `git push`
# -------------------------------------------
# Two obstacles in this environment:
#
#   1. github.com over HTTPS is extremely flaky here (most requests time
#      out after ~12 s), while api.github.com is fast and reliable.
#      A plain `git push` dies with "Failed to connect to github.com
#      port 443".
#   2. A brand new repository created through the web UI has no commits,
#      and the GitHub API refuses POST /git/blobs and POST /git/trees on
#      an empty repository ("409 Git Repository is empty").
#
# So the default path is tools/push_via_api.py, which replays the local
# history through the REST API (blobs -> trees -> commits -> refs).
# It seeds a throwaway first commit via the contents API to unlock the
# blob API.
#
# PREREQUISITES
# -------------
#   A PAT with `public_repo` (classic) or repo read/write (fine-grained)
#   for the target account.  Export it, do not commit it:
#
#       export GITHUB_TOKEN=ghp_xxx
#
#   The account's SSH public key can also be registered instead; see
#   KEY-SETUP below for the plain `git push` variant.
#
# USAGE
# -----
#   ./push.sh                      # push master to $REPO
#   REPO=owner/name ./push.sh      # override the target repository
#   BRANCH=main ./push.sh          # override the branch
#
# KEY-SETUP (for the plain git-push variant, faster once it works)
# -----------------------------------------------------------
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

echo "=== 目标仓库: https://github.com/${REPO} (branch: ${BRANCH}) ==="
echo

if [ -z "${GITHUB_TOKEN:-}" ]; then
    echo "!! 没有设置 GITHUB_TOKEN" >&2
    echo >&2
    echo "   export GITHUB_TOKEN=ghp_xxx    # classic PAT，勾 public_repo" >&2
    echo "   export GITHUB_TOKEN=github_pat_xxx   # fine-grained PAT，勾 repo" >&2
    echo >&2
    echo "或者注册 SSH 公钥后用普通 git push：" >&2
    cat "$HOME/.ssh/id_ed25519_goldbach.pub" 2>/dev/null | sed 's/^/   /' >&2
    echo >&2
    echo "   -> GitHub -> Settings -> SSH and GPG keys -> New SSH key" >&2
    exit 1
fi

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
echo "=== 通过 REST API 推送（绕过不稳定的 github.com HTTPS）==="
python3 tools/push_via_api.py --repo "$REPO" --local . --branch "$BRANCH"

echo
echo "✅ 推送完成: https://github.com/${REPO}/tree/${BRANCH}"
