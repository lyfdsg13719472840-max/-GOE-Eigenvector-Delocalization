# Eigenvector Delocalization of GOE Matrices and Their Products

**Author:** Yifan Li  
**Affiliation:** Southern University of Science and Technology (SUSTech)  
**Status:** Research manuscript

## Overview

This project investigates the eigenvector delocalization of Gaussian Orthogonal Ensemble (GOE) matrices and their products, focusing on sup-norm asymptotics and no-gaps delocalization.

Starting from the classical eigenvector properties of the GOE, this work explores how multiplication by independent GOE matrices or deterministic matrices preserves, modifies, or destroys these properties.

## Research Motivation

The orthogonal invariance of the GOE provides an elegant representation of its normalized eigenvectors through independent Gaussian variables. This representation makes it possible to study their asymptotic properties using probabilistic methods.

A natural question is whether similar representations and delocalization properties persist under matrix multiplication.

Products of independent GOE matrices preserve orthogonal invariance but are generally nonsymmetric. Their eigenvectors may therefore be complex, making the original Gaussian representation insufficient.

To address this difficulty, I introduce the rigidity parameter

$$
\rho_n = |v^T v|
$$

for a normalized complex eigenvector. By conditioning on this parameter, the coordinate magnitudes of complex eigenvectors can be represented using a Haar-uniform orthonormal pair and subsequently analyzed through Gaussian approximations.

## Main Research Topics

### 1. Products of Independent GOE Matrices

- Establishing distributional representations for real and complex eigenvectors.
- Deriving rigidity-dependent sup-norm asymptotics.
- Investigating the limiting minimal mass profiles of complex eigenvectors.
- Studying the asymptotic behavior of rigidity through numerical experiments.
- Extending the analysis to products of several independent GOE matrices.

### 2. Deterministic Rank-One Multipliers

For a GOE matrix \(G\) and a deterministic rank-one matrix \(U=ab^T\), the normalized right eigenvector associated with the nonzero eigenvalue admits an explicit Gaussian representation.

The first-order sup-norm asymptotics and limiting minimal mass profile agree with those of a classical GOE eigenvector.

### 3. Deterministic Diagonal Multipliers

Right multiplication by a diagonal matrix may destroy eigenvector delocalization. In particular, a zero diagonal entry produces a completely localized coordinate eigenvector.

This motivates further investigation of whether delocalization persists when the absolute values of all diagonal entries are uniformly bounded away from zero and infinity.

## Open Questions and Conjectures

- Does rigidity converge to zero as the matrix dimension increases?
- What is the asymptotic decay scale of rigidity?
- How does the number of independent GOE factors influence rigidity?
- Does eigenvector delocalization persist under bounded, invertible diagonal multiplication?

These questions are motivated by theoretical analysis and numerical observations and remain open in the present manuscript.

## Research Approach

The project combines:

- Orthogonal invariance and Gaussian representations
- High-dimensional probability
- Extreme-value asymptotics
- Order statistics
- Rigorous mathematical proofs
- Monte Carlo simulations

The underlying research approach is to start with concrete mathematical models, identify their structural properties, and gradually extend the analysis to more general settings.

## Repository Contents

- Research manuscript (PDF)
- Numerical simulation code (to be added)
