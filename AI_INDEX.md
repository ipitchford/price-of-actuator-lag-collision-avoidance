# AI index: The price of actuator lag in repulsive collision avoidance

If a robot must approach faster and its force limit is raised to match, how good must the actuator model be? Version 0.1.0-candidate, DOI [10.5281/zenodo.25053154](https://doi.org/10.5281/zenodo.25053154) (concept DOI 10.5281/zenodo.25053153). Author: Anonymous. Unrefereed research candidate; internal AI-assisted checking only.

## Context
A common way to keep a robot off a wall is to push it back with a force that grows as the gap closes, up to a limit. Real actuators respond with a delay, and engineers usually leave the fastest parts of that response out of their models. The paper asks what happens when the robot must approach faster and the force limit is raised to match: how much force is needed, and how good must the actuator model be? It answers for one head-on approach to a plane wall, a fixed repulsion that grows like the inverse cube of the gap (Khatib's classical force), and an actuator made of first-order response stages. Here V is the approach speed, T1 and T2 are the response times of the modelled and the omitted stage, and kappa is the strength of the repulsion.

## Claims and where they are checked

| Claim | Paper location | Evidence in this package |
|---|---|---|
| Contact bound for any positive actuator; growth V^3, V^9, exponential in V^4, then a ceiling | Proposition 3.1, Theorem 3.2 | written proofs (Appendix A) |
| Two sufficient conditions for safety; example with cap 900 and speed 5/2 in which an omitted stage turns a safe encounter into contact above 59% of the approach speed (81% computed) | Proposition 3.3, Example 3.4 | written proof (Appendix B); [code/paper_numbers.py](code/paper_numbers.py), output [code/results/paper_numbers.txt](code/results/paper_numbers.txt) |
| Ramp command: polynomial limit, omitted stage of order 1/V, explicit sufficient limit (3.9) | Proposition 3.5 | written proof |
| Threshold curve k_c(S): continuous, increasing; finite encounters never need less, and converge to it | Theorem 4.1 | written proof (Appendix C) |
| Explicit contact test (5.2); dead time above 3.17 in scaled units cannot be overcome at any cap | Theorem 5.1, Corollary 5.2, Proposition 5.3 | written proofs; numerical checks in [code/paper_numbers.py](code/paper_numbers.py) |
| Price law: explicit bounds, sharp order, limit K S^(-9/8) e^(3S/2) | Theorem 6.1 | written proof (Appendix D); numerical checks in [code/price_law_checks.py](code/price_law_checks.py), output [code/results/price_law_checks.txt](code/results/price_law_checks.txt) |
| Omitted stage tolerable at a V^9 limit only if T2 = O(V^-4); what extra force buys; a family with small model error and contact | Corollaries 7.1 and 7.2, Proposition 7.3 | written proofs; Proposition 7.3(b) also uses the certified bound k_c(4) > 1.61 |
| Fourteen bounds enclosing k_c at S = 0, 0.1, 0.5, 1, 2, 4, 8 | Table 2, Appendix E | interval arithmetic: [code/certificates.py](code/certificates.py), [code/interval.py](code/interval.py), output [code/results/certificates.txt](code/results/certificates.txt), records in [code/results/certificates/](code/results/certificates/) |
| K = 0.02954 | Sections 6 and 8 | NOT proved; computed by two routes in [code/price_law_checks.py](code/price_law_checks.py) |
| Last column of Table 2, Tables 3 and 4, curves in Figures 1 and 2 | Sections 8 and 9 | NOT proved; computed by [code/threshold_orbit.py](code/threshold_orbit.py) and [code/paper_numbers.py](code/paper_numbers.py) |
| Anything about hardware or field use | Section 10 | NOT claimed |

## Replay
From `code/`, with Python 3.10 or later and [code/requirements.txt](code/requirements.txt), run `python -B run_all.py` (about 15 minutes with 4 workers) or `python -B run_all.py --quick` (omits the two slow interval bounds at S = 8). It ends with "ALL CHECKS PASSED". See [README.md](README.md), [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) and [ENVIRONMENT.txt](ENVIRONMENT.txt). Recorded outputs are in [code/results/](code/results/).

## Related work
The repulsive force is Khatib's (1986). That neglected actuator dynamics can defeat a safety argument is well established: see Seiler, Jankovic and Hellstrom (2022) and the barrier-function designs of Koga and Krstic (2023), Molnar, Kiss, Ames and Orosz (2023) and Chen, Molnar and Orosz (2026). Di Gregorio, Carnevale and Notarstefano (2026) and Krishnamurthy and Khorrami (2026) treat safety of systems with fast and slow parts on a fixed operating set. A weighted-integral criterion of the same form decides quenching for Volterra equations; it is credited to Yang and Brunner (2014), Theorems 3.6 and 3.7. No priority claim is made.

## Scope and limits
The results are mathematical. They cover one head-on approach to a plane wall with exact sensing and no actuator memory on entry. No device is modelled and no hardware or field data are used; the worked example is illustrative and uses no measurements. The limiting curve can reject a design, but at moderate speed it cannot approve one. The ramp comparison is between two ways of using a force limit, not between tuned controllers. Force limits such as 10^18 in one example belong to a theoretical family.

## Assurance
Internal AI-assisted checking only: a five-role review of two earlier technical reports, now merged; two rounds of proof audit by a second AI system, of which the first ended before a full report and the second covered every theorem, proof and certificate program of the rewritten paper; a verification review; three separate computations of the thresholds; and a full clean replay at release. This is not peer review. See [REVIEW.md](REVIEW.md) and [RESEARCH_GATES.json](RESEARCH_GATES.json).

## Licences
Text, figures, recorded outputs and documentation: CC0-1.0. Code: MIT (may also be treated as CC0). No third-party code or data are included. Fonts embedded in the PDFs keep their own licences (GUST for Latin Modern, DejaVu; see licences/). See [LICENSE.md](LICENSE.md) and [licences/](licences/). Digests: [SHA256SUMS](SHA256SUMS).
