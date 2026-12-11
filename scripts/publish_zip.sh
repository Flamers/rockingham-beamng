#!/bin/sh
# Publish the newest build zip to the repo (Git LFS) and remove the previous one. Run from the repo root after phase_g3.
set -e
new=$(ls -1 build/rockingham_level_v*.zip | sort -V | tail -1)
for old in $(git ls-files 'build/rockingham_level_v*.zip'); do [ "$old" != "$new" ] && git rm -q --cached "$old" && echo "removed $old"; done
git add -f "$new" && git add -A
git -c core.safecrlf=false commit -q -m "Level $(cat build/VERSION): $(sed -n '3p' build/CHANGELOG.md | cut -c1-80)

Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>" || echo "nothing to commit"
git push
