#!/usr/bin/env bash
# Re-launch every long job; each one resumes from its checkpoint file, so this is safe to run after any restart or crash (finished jobs return at once).
# Usage (repo root):  bash scripts/resume_all.sh        Progress: tail -f logs/*.log
set -u; mkdir -p logs; export PYTHONPATH=.
while read -r name cmd; do
  [ -z "$name" ] && continue; case "$name" in \#*) continue;; esac
  if pgrep -f "$cmd" >/dev/null; then echo "$name: already running"; else echo "$name: (re)starting"; nohup bash -c "$cmd" >> "logs/$name.log" 2>&1 & fi
done < scripts/jobs.txt
