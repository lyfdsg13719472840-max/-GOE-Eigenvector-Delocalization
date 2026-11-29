"""Monte Carlo experiments for GOE eigenvector delocalization.
Reconstructed from manuscript Sections 2.5 and 2.6; not original trial data.
Run: python experiments/conjectures.py --help
Requires numpy and scipy.
"""
import argparse
import csv
import sys
import numpy as np
from scipy.linalg import eig, eigvals

def goe(n, rng):
    x = rng.standard_normal((n, n))
    return (x + x.T) / np.sqrt(2*n)

def product(n, k, rng):
    a = goe(n, rng)
    for _ in range(k-1):
        a = a @ goe(n, rng)
    return a

def rigidity(v):
    v = v / np.linalg.norm(v)
    return abs(v.T @ v)

def summarize(x):
    x = np.asarray(x, dtype=float)
    if len(x) == 0:
        return float("nan"), float("nan")
    return float(x.mean()), float(x.std(ddof=1)/np.sqrt(len(x))) if len(x)>1 else float("nan")

def real_probability(n, trials, rng):
    counts = []
    for _ in range(trials):
        # Manuscript tolerance uses the unscaled product.
        lam = eigvals(product(n, 2, rng)*n)
        tol = 1e-10 * max(1, np.max(np.abs(lam)))
        counts.append(np.count_nonzero(np.abs(lam.imag)<=tol))
    p, se = summarize(np.asarray(counts)/n)
    return [n, trials, sum(counts), n*trials, p, se, np.sqrt(n)*p]

def uniform_rigidity(n, trials, rng):
    rows = []
    for _ in range(trials):
        lam, vec = eig(product(n, 2, rng))
        j = rng.integers(n)
        v = vec[:, j]
        v = v/np.linalg.norm(v)
        rho = rigidity(v)
        s = np.sqrt(n/(2*np.log(n))) * np.max(np.abs(v))
        a = np.sqrt((1+rho)/2)
        rows.append([rho, s, a, s/a, np.sqrt(2)*s])
    r = np.asarray(rows)
    mean, se = summarize(r[:,0])
    return [n, trials, mean, se, n**(1/3)*mean, *r[:,1:].mean(axis=0),
            *np.quantile(n**(1/3)*r[:,0], [.05,.5,.95])]

def multiple_factors(n, k, trials, rng):
    values = []
    for _ in range(trials):
        lam, vec = eig(product(n,k,rng))
        eligible = np.flatnonzero(lam.imag > 1e-10)
        if len(eligible)==0:
            continue
        j = max(eligible, key=lambda j: (abs(lam[j]), lam[j].real, lam[j].imag))
        values.append(rigidity(vec[:,j]))
    mean, se = summarize(values)
    return [n,k,trials,len(values),mean,se]

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("experiment", choices=["real","rigidity","multiple"])
    p.add_argument("--n", nargs="+", type=int, default=[10,30,100,300,1000])
    p.add_argument("--k", nargs="+", type=int, default=[5,10,20,50,100])
    p.add_argument("--trials", type=int, default=None)
    p.add_argument("--seed", type=int, default=2026)
    args = p.parse_args()
    if min(args.n)<2 or min(args.k)<3 or (args.trials is not None and args.trials<1):
        p.error("Require n >= 2, k >= 3, trials >= 1.")
    rng = np.random.default_rng(args.seed)
    w = csv.writer(sys.stdout)
    t = args.trials if args.trials is not None else (50 if args.experiment=="multiple" else 10)
    if args.experiment=="real":
        w.writerow(["n","trials","real_count","total","p","se_p","sqrt_n_p"])
        for n in args.n:
            w.writerow(real_probability(n,t,rng))
    elif args.experiment=="rigidity":
        w.writerow(["n","trials","mean_rho","se_rho","n_cuberoot_mean_rho","mean_S","mean_A","mean_R1","mean_R2","scaled_q05","scaled_median","scaled_q95"])
        for n in args.n:
            w.writerow(uniform_rigidity(n,t,rng))
    else:
        w.writerow(["n","k","attempts","eligible","mean_rho","se_rho"])
        for k in args.k:
            for n in args.n:
                w.writerow(multiple_factors(n,k,t,rng))

if __name__ == "__main__":
    main()
