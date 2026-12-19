#!/usr/bin/env bash
# Publish RileySliceData.jl to github.com/caliconphius as a public repository.
# Run this after authenticating the GitHub CLI with a fresh token:
#
#   gh auth login -h github.com     # paste your new API key (repo scope)
#   ./scripts/publish.sh
#
# Idempotent: skips steps that are already done. The remote uses HTTPS so the
# gh credential helper supplies the token; no SSH key is required.

set -euo pipefail
cd "$(dirname "$0")/.."

REMOTE_URL="https://github.com/caliconphius/RileySliceData.jl.git"

# 1. Verify authentication.
if ! gh auth status >/dev/null 2>&1; then
    echo "gh is not authenticated. Run:  gh auth login -h github.com"
    exit 1
fi
echo "Authenticated as: $(gh api user -q .login)"

# 2. Commit any pending work.
if [ -n "$(git status --porcelain)" ]; then
    git add -A
    git commit -m "Update RileySliceData.jl ($(date -u +%Y-%m-%dT%H:%M:%SZ))"
fi

# 3. Set the remote.
if git remote get-url origin >/dev/null 2>&1; then
    git remote set-url origin "$REMOTE_URL"
else
    git remote add origin "$REMOTE_URL"
fi

# 4. Create the public repository if it does not exist, then push.
if gh repo view caliconphius/RileySliceData.jl >/dev/null 2>&1; then
    echo "Repository already exists; pushing."
    git push -u origin main
else
    gh repo create caliconphius/RileySliceData.jl --public --source . --remote origin --push
fi

echo "Published: https://github.com/caliconphius/RileySliceData.jl"
