# The bunkbed inequality on graphs of treewidth at most two

Research draft for independent review. For any two vertices of a finite graph of treewidth at most two, the draft proves that the probability of connection within one layer is at least the probability of connection across layers. It includes fixed posts, unequal edge probabilities, and Linusson’s model in which each edge is placed independently in exactly one of the two layers.

[Read the paper](bunkbed.pdf) · [LaTeX source](bunkbed.tex) · [Exact certificate](certificate.json)

## Reproduce the finite proof

From the repository root, run both scripts with Python 3. They use the standard library.

```sh
python3 verify.py
python3 independent_check.py
```

The first script verifies the certificate using exact rational arithmetic. The second reconstructs the transfers independently and compares them against direct enumeration on a six-vertex graph.

## Background

The paper gives a proof for the outerplanar case stated in Linusson’s Theorem 3.1. Linusson withdrew the original proof in 2019. A counterexample to the unrestricted conjecture appeared in 2024. [Original paper](https://arxiv.org/abs/0811.0949) · [Erratum](https://doi.org/10.1017/S0963548319000038) · [General counterexample](https://doi.org/10.1073/pnas.2420725122)
