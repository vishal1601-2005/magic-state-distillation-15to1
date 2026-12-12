"""Crash-safe, resumable chunked sums. State lives in a JSON file written atomically (temp file + rename) after every chunk, so a killed process (sandbox restart,
laptop sleep) loses at most one chunk and the same command picks up where it stopped.

    from magic15.checkpoint import resumable_sum
    total, extra = resumable_sum("out/job.json", n_tasks, work, chunk=100, procs=2)
where work(i) returns a float for task i (module-level function, picklable). Tasks must be independent and the task set fixed for a given file; a `signature` string guards against resuming
with different parameters."""
import json, os
from multiprocessing import Pool

def _load(path, sig):
    if os.path.exists(path):
        s = json.load(open(path))
        if s.get("signature") != sig: raise RuntimeError(f"{path} was written with different parameters ({s.get('signature')!r} != {sig!r}); delete it or change the file name")
        return s
    return {"signature": sig, "done": 0, "total": 0.0}

def _save(path, s):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True); tmp = path + ".tmp"
    json.dump(s, open(tmp, "w"), indent=1); os.replace(tmp, path)

def resumable_sum(path, n_tasks, work, chunk=100, procs=2, signature="", log=print):
    s = _load(path, signature)
    with Pool(procs) as pool:
        while s["done"] < n_tasks:
            lo = s["done"]; hi = min(lo + chunk, n_tasks)
            s["total"] += sum(pool.map(work, range(lo, hi), chunksize=max(1, chunk // (4 * procs)))); s["done"] = hi; _save(path, s)
            log(f"{path}: {hi}/{n_tasks} total={s['total']:.6e}")
    return s["total"], s
