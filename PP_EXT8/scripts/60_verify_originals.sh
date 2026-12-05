#!/usr/bin/env bash
# Phase 10 check: did this extension write anything into the original projects?
# Lists every file under each original root whose mtime is today, classified.
set -u
CUT="2026-12-05 00:00"
echo "files modified since $CUT, per original project root"
for root in /home/nudge/Project/PP_FINAL \
            /home/nudge/Project/peptide_pipeline \
            /home/nudge/Project/elix/mdm2p53 \
            /home/nudge/Project/ppd-github; do
  n=$(find "$root" -newermt "$CUT" -type f 2>/dev/null | wc -l)
  echo "=== $root : $n file(s)"
  if [ "$n" -gt 0 ]; then
    find "$root" -newermt "$CUT" -type f 2>/dev/null \
      | sed "s|^$root/||" | awk -F/ '{print $1"/"$2}' | sort | uniq -c | sort -rn | head -10
    echo "    -- extensions:"
    find "$root" -newermt "$CUT" -type f 2>/dev/null \
      | sed 's|.*\.||' | sort | uniq -c | sort -rn | head -8
  fi
done
echo
echo "git status of the two tracked repos (untracked/modified under the original trees)"
for repo in /home/nudge/Project/elix /home/nudge/Project/ppd-github; do
  echo "=== $repo"; git -C "$repo" status --porcelain 2>/dev/null | head -5
  echo "    (total porcelain lines: $(git -C "$repo" status --porcelain 2>/dev/null | wc -l))"
done
