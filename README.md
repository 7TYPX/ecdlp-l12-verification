# Independent checks of an L[1/2] elliptic curve discrete logarithm preprint

Runnable checks of the claims in Kaiyi Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time*, version 1, 15 December 2026, hexagon:2612.02490v1.

The preprint is not on arXiv and has not been peer reviewed. Its author states that it is primarily AI generated and that no part of it has been both checked and understood by a human.

Every number below comes from a script in this repository. Each script runs on a stock Python 3 with no dependencies and prints what it compared and how many comparisons failed.

## What was checked, and what was not

| Claim | Status | Script |
|---|---|---|
| The release files match the checksums the author published | reproduced | see *Checksums* below |
| Classical elliptic net identities: support, Ward, polar | reproduced, 12,088 comparisons, 0 failures | `eds_check.py` |
| Isolation lemma, by exhaustive search within the stated window | reproduced, 5,254 values, 0 violations | `isolation_check.py` |
| The paper's worked example over F_13: the full table of weights | reproduced, all twelve summands and all four totals | `omega_check.py` |
| The gate proposition, beyond the paper's example | reproduced, 96 curve/point/chain cases, 5,208 comparisons, 0 failures | `omega_broad.py` |
| The search procedure: no false witness, no missed solution | reproduced, 1,204 spheres, 0 failures | `search_check.py`, `search_check2.py` |
| Common weights lemma and its example; weights also solved from scratch | reproduced | `shells_check.py` |
| The doubling identity behind the fast evaluation | reproduced to machine precision, 72 cases | `gauss_check.py` |
| The half-integer Poisson identity | reproduced to machine precision, 45 points | `poisson_check.py` |
| The central expansion identity | reproduced, 0 mismatches at four values of b | `cone_identity.py` |
| The index pairing: involution, invariants, residue set | reproduced at five values of b | `pairing_check.py` |
| The branch interpolation | reproduced exactly over the rationals, 189 random forms | `branch_check.py` |
| Every arithmetic step of the cost derivation | reproduced | `cost_audit.py` |
| The arithmetic of the two counting bounds the constant rests on | reproduced | `two_numbers.py`, `build_tables.py`, `closing_chain.py` |
| The counting lemmas themselves: how many tables arise, that the truncation suffices, that E_* stays within its bound | **not checked** | see *Scope and limits* |
| **The asymptotic time bound itself** | **not checked, and not checkable by computation** | see *The part no script can settle* |

No discrepancy was found in anything a computation can settle. This is not a proof that the preprint is correct, and it is not a refutation of it.

## Three observations

These are ours, not the paper's.

**1. At the sizes of curves in use, the method is slower than what already exists.**

Substituting the paper's own parameter rule into its own cost model:

| Curve | Field size | The paper's model | Pollard rho (1978) |
|---|---|---|---|
| secp256k1 | 256 bits | 2^172 | 2^128 |
| Curve25519 | 253 bits | 2^176 | 2^126 |
| P-384 | 384 bits | 2^219 | 2^192 |
| P-521 | 521 bits | 2^261 | 2^260 |

About thirteen orders of magnitude slower at secp256k1, and no advantage at any of them, P-521 included. The paper states its asymptotics and does not substitute real sizes; it also says plainly that neither of its bounds predicts a practical crossover. Run `verify_real_curves.py`.

**2. The constant rests on two numbers, and not on a third.**

The headline constant comes from the node call count (Y^2) and the work per node (Y^4). The outer loop exponent does not affect the result at all: the answer stays the same for any value up to 12, where the paper has 10. An error in that part of the cost argument would not change the constant. Run `two_numbers.py`.

**3. One of those two bounds is an exact equality, the other is forced.**

The frequency count is claimed as at most (B^2 n^{O(1)})^{2g}. Under the parameter rule Y = B^g, so (B^2)^{2g} = B^{4g} = Y^4 identically. There is no slack in it. The node count cannot be reduced either: the truncation degree is bounded below by 4Y^2 for correctness. Run `two_numbers.py` and `build_tables.py`.

## The part no script can settle

The claim is an asymptotic upper bound: for every tolerance there is a size beyond which the bound holds. No finite computation addresses a statement of that shape, so none of the scripts here confirms or refutes it.

Measurement shows how far out of reach it is. Using the paper's own integer parameter rule, the normalised exponent approaches its limit slowly and not monotonically: 5.49, 4.48, 4.05, 3.79, 3.54 at inputs of 10^4 to 10^13 bits, then back up to 4.19 at 10^16, down to 3.53 at 10^30, up again to 3.81 at 10^40. The target is 3.4641. Nobody will ever observe convergence here. Run `verify_sqrt12.py`.

Two things could settle the claim: an error found in one of the lemmas, or a proof carried to the end. The author's own Lean archive proves a weaker statement with an unspecified constant and supplies the machine, tape and clock definitions. What it does not cover is the formalisation of three lemmas in the cost section: the node call count, the node interface, and the work inside a node. The author says as much: the explicit constant for this algorithm has no end-to-end formal verification.

## Running the checks

    python3 -I scripts/eds_check.py

One note for anyone reimplementing: the triangular numbers are T_m = m(m-1)/2, defined in the paper just before the theta series. With the other common convention the central identity does not hold.


Any Python 3.9 or later. No packages are required. `search_check.py` and `search_check2.py` read `omega_check.py` from the same directory; everything else is self-contained. Total runtime is a few minutes.

## Checksums

The preprint and its archives are published by the author with a `SHA256SUMS.txt`. All four listed files were downloaded and verified against it:

    fc682a2fe65856ab5a1b4a9f66a64c9dc8ff0909346977a341f211a921a86b80  ec-dlog-sqrt12.pdf
    b9769c5d6dc6e097dda6e47d97e60aa7d3fdab075c5247f6ae8d2e86ea802f3b  hexagon-source.zip
    fe08f7e26b823fdc1c7eb9612beceb4d8e34a65f23625358e178730dadc9f24d  proof-checks.zip
    b11b68d76589580d8ae54aa84793b861156320e7371e01e787127355f225718e  cost-guide.html

The files themselves are not redistributed here; they are available from the author's release.

## Scope and limits

The checks are finite and small: fields up to 31 elements, point orders up to 25, series truncated at low order, random lattices in dimensions one and two. They test whether the stated identities hold and whether the stated arithmetic reproduces. They say nothing about behaviour at cryptographic sizes.

The constructions underlying the identities were followed and verified computationally, not re-derived analytically. The paper's analytic proofs were read, not rewritten.

Three structural claims in the cost argument were not checked and are not checkable by these scripts. They are: that at most 2g low-level tables arise in the construction, that a truncation at 4Y^2 preserves the cancellation it is required to preserve, and that the quantity written E_* stays within its stated bound. What the scripts do cover is the arithmetic that follows from those claims, and the size of a single weight table at small parameters. The table count itself is taken from the paper, not measured: measuring it would mean building the algorithm.

Nothing here establishes that the preprint is correct, and nothing here establishes that it is wrong.

## About

7TYPX Research, an independent research laboratory. Published 2026-12-16.

Corrections are welcome. If a script is wrong, say which line and what it should be; the numbers in this file come from these scripts and will be corrected with them.

## Licence

The scripts are released under the MIT licence (`LICENSE`); this README is CC BY 4.0. Both are free
licences: use the material, including commercially, without asking us and without paying us, and credit
7TYPX Research when you do. `NOTICE` has the details and `CITATION.cff` a citable form. The 7TYPX name
and wordmark are not licensed with the material: cite us by name, but do not label a fork 7TYPX.

The preprint itself belongs to its author and is not covered by any of this.
