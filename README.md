# Finite-resource coherent thermal conversion

Two preprints and their reproduction package for restricted cases of Open Quantum Problems O6. [OQP O6](https://openquantumproblems.com/p/O6)

| Paper | Scope | Files |
| --- | --- | --- |
| Joint dimension–energy-width bounds for correlated catalytic thermal conversion | Matching mutual-information scaling for a specified product-state neighborhood with exact whole-catalyst return and a finite Gibbs bath | [PDF](O6-catalytic.pdf) · [LaTeX](O6-catalytic.tex) |
| Bounds on catalyst-free coherent state conversion | Quantitative bounds on the minimum trace-distance error under TO and CGPO for the central four-level mixed-state pair | [PDF](O6-catalyst-free.pdf) · [LaTeX](O6-catalyst-free.tex) |

- [Verification supplement](AUDIT.md) gives the uniform ladder estimates and the physical constraints used by the TO lower-bound certificate.
- [Reproduction package](reproducibility.zip) includes the full construction proof, interval and symbolic checks, active certificate coordinates, raw finite-bath witnesses, and fresh replay logs. See [reproduction commands](REPRODUCING.md).
- `shasum -a 256 -c SHA256SUMS.txt` verifies the deposited files.

For the catalytic model the correlation cost is of order the maximum of inverse catalyst dimension and inverse squared energy width, at large simultaneous budgets. The stated order holds at exact output and at fixed small nonzero trace-distance tolerance. For the catalyst-free pair, the gap between the TO and CGPO optimal errors is greater than 0.00020243375054. The general finite-resource problem and the exact TO optimum for this pair remain open.

Version 0.4 clarifies the AI contributions in both preprints. The mathematical results and reproduction package are the same as in version 0.3.

## Contributions

Daegeon Kang coordinated the project and requested verification and review. ChatGPT developed the mathematical arguments, computational certificates and original verification scripts, and drafted both manuscripts. Codex audited the uniform estimates in the catalytic proof and reran its checks. For the catalyst-free paper, Codex audited the physical constraints, reproduced the exact certificate checks and finite-bath witnesses, and implemented additional numerical regression tests for the physical constraints. Codex also revised both manuscripts. These manuscripts have not undergone independent human peer review. No formal verification is supplied.
