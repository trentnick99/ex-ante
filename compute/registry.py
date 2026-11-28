"""Registry of ground-truth computations.

Each function decorated with @truth(id, method) returns the exact (or, where
noted, Monte Carlo) answer to the question with that id in predictions.toml.
"""
import os
import subprocess

REGISTRY = {}
C_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "c")


def truth(qid, method):
    def wrap(fn):
        REGISTRY[qid] = (fn, method)
        return fn
    return wrap


def run_c(prog, *args):
    """Run a compiled helper from compute/c and return its stdout split on whitespace."""
    exe = os.path.join(C_DIR, prog)
    if not os.path.exists(exe):
        subprocess.run(["gcc", "-O2", "-o", exe, exe + ".c", "-lm"], check=True)
    out = subprocess.run([exe, *map(str, args)], check=True, capture_output=True, text=True)
    return out.stdout.split()
