#!/usr/bin/env bash
# Re-launch every long job listed in scripts/jobs.txt; each resumes from its checkpoint files, so this is safe to run after any restart or crash
# (finished jobs return at once). A job already running is detected through logs/<name>.pid. Usage (repo root): bash scripts/resume_all.sh ; progress: tail -f logs/*.log
set -u; mkdir -p logs; export PYTHONPATH=.
while read -r name cmd; do
  [ -z "$name" ] && continue; case "$name" in \#*) continue;; esac
  if [ -f "logs/$name.pid" ] && kill -0 "$(cat logs/$name.pid)" 2>/dev/null; then echo "$name: already running (pid $(cat logs/$name.pid))"
  else echo "$name: (re)starting"; nohup bash -c "$cmd" >> "logs/$name.log" 2>&1 & echo $! > "logs/$name.pid"; fi
done < scripts/jobs.txt
