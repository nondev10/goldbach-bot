#!/usr/bin/env bash
#
# push.sh — 一键把项目推到 GitHub。
#
# 前置条件（二选一）：
#   (A) 把本机的公钥加到 GitHub 账号：
#         cat ~/.ssh/id_ed25519_goldbach.pub
#       然后在 GitHub → Settings → SSH and GPG keys → New SSH key 粘贴。
#   (B) 提供一个 fine-grained PAT（勾选 repo 权限），然后：
#         export GH_PAT=ghp_xxxxxxxxxxxx
#
# 用法：
#   ./push.sh                    # 用已配置的 SSH key
#   GH_PAT=ghp_xxx ./push.sh    # 用 PAT
#
set -euo pipefail

REPO_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$REPO_DIR"

SSH_KEY="$HOME/.ssh/id_ed25519_goldbach"
GIT_USER="${GIT_USER:-iofficial10}"
REPO_NAME="${REPO_NAME:-goldbach-bot}"

echo "=== 本机公钥（请添加到 GitHub） ==="
cat "$SSH_KEY.pub"
echo

# remote 名与分支
BRANCH="$(git rev-parse --abbrev-ref HEAD)"

if [ -n "${GH_PAT:-}" ]; then
    echo "=== 使用 PAT 认证 ==="
    git remote set-url origin "https://${GIT_USER}:${GH_PAT}@github.com/${GIT_USER}/${REPO_NAME}.git"
elif [ -f "$SSH_KEY" ]; then
    echo "=== 使用 SSH 密钥认证 ==="
    chmod 600 "$SSH_KEY"
    git remote set-url origin "git@github.com:${GIT_USER}/${REPO_NAME}.git"
else
    echo "!! 找不到 $SSH_KEY，也没有设置 GH_PAT" >&2
    exit 1
fi

echo "=== remote: $(git remote get-url origin) ==="
echo "=== branch: $BRANCH ==="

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

git push -u origin "$BRANCH"
echo
echo "✅ 推送完成: https://github.com/${GIT_USER}/${REPO_NAME}"
