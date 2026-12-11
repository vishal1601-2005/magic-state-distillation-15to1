"""Hill-climb over injection-circuit CNOT orderings to minimise the exact first-order logical error (and rejection) of
encode + one syndrome round. Objective is evaluated exactly (fault enumeration through Stim's detector error model), not sampled."""
import random, sys, json
from magic15.injection import *

EPS = 1e-8
def cost(enc, order, rspec, mode):
    kw = dict(p1=EPS, p2=EPS, pm=EPS, pr=EPS) if mode == "uniform" else dict(p1=0, p2=EPS, pm=0, pr=0)
    ops = build_ops(**kw, enc=enc, order=order, round_spec=rspec, p_inject=kw["p1"])
    try: inf, rej = leading_ops(ops, EPS)
    except ValueError: return (1e9, 1e9)          # invalid circuit (does not encode): Stim's determinism check rejects it
    return inf, rej

def default_order(enc):
    return [("fan", t) for t in enc["T"]] + [("row", i, t) for i in range(3) for t in enc["rows"][i]]

def mutate(state, encs, rng):
    enc, order, rspec = state; order = list(order); rspec = list(rspec)
    r = rng.random()
    if r < 0.4:                                             # reorder CNOTs within the encoder
        i, j = rng.sample(range(len(order)), 2); order[i], order[j] = order[j], order[i]
    elif r < 0.8:                                           # reorder qubits inside one stabiliser measurement
        k = rng.randrange(6); typ, S = rspec[k]; S = list(S); i, j = rng.sample(range(len(S)), 2); S[i], S[j] = S[j], S[i]; rspec[k] = (typ, tuple(S))
    elif r < 0.9:                                           # reorder stabiliser measurements
        i, j = rng.sample(range(6), 2); rspec[i], rspec[j] = rspec[j], rspec[i]
    else:                                                   # switch encoder
        enc = rng.choice(encs); order = default_order(enc)
    return enc, order, rspec

def search(mode, iters, seed):
    rng = random.Random(seed); encs = encoder_choices()
    state = (DEFAULT_ENCODER, default_order(DEFAULT_ENCODER), DEFAULT_ROUND)
    best = cost(*state, mode); start = best; cur = state
    for it in range(iters):
        cand = mutate(cur, encs, rng); c = cost(*cand, mode)
        if (c[0], c[1]) <= (best[0] + 1e-9, best[1] + 1e-9) or rng.random() < 0.02:
            cur = cand
            if (c[0], c[1]) < (best[0] - 1e-9, best[1]): best = c; state = cand
    return start, best, state

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "uniform"
    iters = int(sys.argv[2]) if len(sys.argv) > 2 else 1500
    results = [search(mode, iters, s) for s in range(4)]
    results.sort(key=lambda r: r[1])
    start, best, (enc, order, rspec) = results[0]
    print(mode, "start (infidelity coeff, reject coeff):", start, " best:", best)
    json.dump(dict(mode=mode, start=start, best=best, enc=enc, order=order, round_spec=[(t, list(S)) for t, S in rspec]), open(f"scripts/best_injection_{mode}.json", "w"), default=list)
