# The zeta function of the random period-doubling substitution

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25115636.svg)](https://doi.org/10.5281/zenodo.25115636)

Current version on Zenodo: https://doi.org/10.5281/zenodo.25163812

Yitzchak Shmalo

## Abstract

Rust and Spindeler computed the first terms of the Artin--Mazur zeta function of the random period-doubling substitution $0\mapsto\{01,10\}$, $1\mapsto00$, and asked for an effective method to compute zeta functions of primitive random substitutions; Rust later tabulated the periodic points of this substitution through period $42$. For this substitution we give an explicit Euler product whose exponents are finite sums of dyadic window tests, and a second formula for the exponents through ranks of binary matrices. The zeta function is not rational. The number $N_n$ of points of period $n$ vanishes unless $3$ divides $n$, satisfies $\limsup_{n\to\infty}N_n^{1/n}=2^{2/3}$, and along $n=3\cdot2^k$ grows like $2^k\,2^{2n/3}$ up to a positive constant.

## Files

- `zeta-function-random-period-doubling-substitution.tex`, [`zeta-function-random-period-doubling-substitution.pdf`](zeta-function-random-period-doubling-substitution.pdf): the paper.
- `check_counts.py`: computes $N_n$ for $n\le 27$ by the window tests, compares each test with inverse substitution and (through length 12) with the language of the substitution, compares $N_n$ with the values tabulated by Rust (2020), and checks the overlap bound and, for $n\le6$, the rank formula. Python 3, standard library only:

```
python3 check_counts.py > CHECK.log
```
- `CHECK.log`: its output.
