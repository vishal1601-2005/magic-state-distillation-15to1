import json, os, subprocess, sys, textwrap
from magic15.checkpoint import resumable_sum

def sq(i): return float(i * i)

def test_resumable_sum_matches_and_resumes(tmp_path):
    p = str(tmp_path / "j.json")
    tot, _ = resumable_sum(p, 50, sq, chunk=10, procs=1, signature="a", log=lambda *a: None)
    assert tot == sum(i * i for i in range(50))
    # simulate a crash after 30 tasks: rewrite the checkpoint as it would have been
    json.dump({"signature": "b", "done": 30, "total": float(sum(i * i for i in range(30)))}, open(p, "w"))
    tot2, s = resumable_sum(p, 50, sq, chunk=10, procs=1, signature="b", log=lambda *a: None)
    assert tot2 == tot and s["done"] == 50

def test_signature_mismatch_refuses(tmp_path):
    p = str(tmp_path / "j.json"); resumable_sum(p, 10, sq, chunk=5, procs=1, signature="x", log=lambda *a: None)
    try: resumable_sum(p, 10, sq, chunk=5, procs=1, signature="y", log=lambda *a: None)
    except RuntimeError: return
    raise AssertionError("expected RuntimeError")
