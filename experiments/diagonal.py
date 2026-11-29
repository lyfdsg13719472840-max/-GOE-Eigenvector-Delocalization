"""Exploratory Monte Carlo tests for Conjecture 3.1.
These are new experiments, not numerical results reported in the manuscript.
Run from repository root: python experiments/diagonal.py
"""
import argparse
import csv
import sys
import numpy as np
from scipy.linalg import eig, eigh
from conjectures import goe

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", nargs="+", type=int, default=[10,100,1000])
    p.add_argument("--trials", type=int, default=50)
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--epsilon", type=float, default=0.1)
    p.add_argument("--c", type=float, default=0.5)
    p.add_argument("--C", type=float, default=2.0)
    args = p.parse_args()
    if min(args.n)<2 or args.trials<1 or not 0<args.epsilon<1 or not 0<args.c<=args.C:
        p.error("Invalid dimensions, trials, epsilon or diagonal bounds.")
    rng = np.random.default_rng(args.seed)
    w = csv.writer(sys.stdout)
    w.writerow(["model","n","trials","mean_scaled_sup","q95_scaled_sup","mean_min_mass","q05_min_mass"])
    for n in args.n:
        for model in ["GOE","positive_diagonal","mixed_sign_diagonal","rademacher"]:
            # Fix each deterministic multiplier before sampling independent GOE matrices.
            magnitudes = np.linspace(args.c,args.C,n)
            signs = np.where(np.arange(n)%2==0,1.,-1.)
            d = {"GOE":np.ones(n),"positive_diagonal":magnitudes,
                 "mixed_sign_diagonal":magnitudes*signs,"rademacher":signs}[model]
            sup, mass = [], []
            for _ in range(args.trials):
                g = goe(n,rng)
                if np.all(d>0):
                    root=np.sqrt(d)
                    _, q=eigh(root[:,None]*g*root[None,:])
                    v=q[:,rng.integers(n)]/root
                else:
                    _, q=eig(g*d[None,:])
                    v=q[:,rng.integers(n)]
                v=v/np.linalg.norm(v)
                a=np.abs(v)
                sup.append(np.sqrt(n/np.log(n))*a.max())
                mass.append(np.sort(a*a)[:int(args.epsilon*n)].sum())
            w.writerow([model,n,args.trials,np.mean(sup),np.quantile(sup,.95),
                        np.mean(mass),np.quantile(mass,.05)])

if __name__=="__main__":
    main()
