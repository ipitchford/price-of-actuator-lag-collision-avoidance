# Record of AI-assisted checking

This file records how the manuscript was checked. All of the checking was AI-assisted. **It is not peer review.** No human referee has assessed the paper. The file lists the objections raised and what was done about each.

## What was done

1. **Structured multi-role review of two earlier technical reports**, now merged into this paper. Five roles were covered: editor, methodology, domain specialist, a cross-disciplinary (engineering) perspective and a devil's advocate. No false theorem, constant or table entry was found. The objections concerned framing, engineering reach, merging, credit and notation.
2. **Proof audits by a second AI system, two rounds.** The first, on the earlier reports, ended before it delivered a full report, so its scope was covered again. The second covered every theorem, proof and certificate program of the rewritten paper. It found no defect in a proof, a constant or the certificate logic, and two overstatements in the text. It replayed three of the fourteen interval bounds.
3. **Verification review of the rewritten paper.** A further AI review checked the first-round objections against the new text and re-derived Sections 3 and 5 to 7 with Appendices B and D. It found no false step, and listed sixteen points of advice, scope and presentation. The small text changes made in response to rounds 2 and 3 were re-derived during the revision, not sent to a further audit.
4. **Independent computation.** The thresholds were computed by three methods: interval certificates, a 34-digit series solver written separately, and direct integration of the physical equations. They agree within the stated tolerances.
5. **Replay.** The certificates of the earlier reports were re-run in a fresh copy, and the code of this package was run in full from a clean copy.
6. **References.** Bibliographic records were checked against Crossref, arXiv, the publisher's contents page or the paper itself. Theorems 3.6 and 3.7 of Yang and Brunner (2014), which the paper credits for the weighted-integral criterion, were read with their proofs in the authors' posted copy of the article. No proof here depends on them.

## Objections and dispositions

### Correctness and scope

| Objection | Disposition |
|---|---|
| The practical recipe rejected a design whenever the logarithmic contact bound was positive, without its hypothesis S·k^(1/3) ≥ 1. A provably safe encounter would have been rejected. | Hypothesis added (Section 10). The theorem already stated it. |
| "A sufficiently fast stage cannot matter" ignored the borderline case in which the body exactly grazes the wall. | Qualified (Section 1.2). |
| The advice to lengthen the range contradicted the paper's own lower bound, which does not depend on the range. | Advice withdrawn. The paper now states that range alone does not help, with a computed illustration (Sections 1.4, 9 and 10). |
| The recipe named the fastest omitted stage; it should be the slowest. | Corrected. |
| The earlier convergence proof used one Lipschitz constant for both the finite and the limiting command. It is wrong for the finite one. | The proof uses only the limiting command's constant and treats the difference separately (Appendix C.3). |
| The comparison principle was applied, in the last step of the price law, to an orbit coming from infinity, outside the lemma's hypotheses. | The argument for that orbit is written out (Appendix D.4). |
| Rejection "at any speed" was wider than the stated parameter range. | The threshold theorem now covers all finite parameters. |
| Finite-speed thresholds can be many times the limiting one. | Table 3 and Section 9 show the size of the difference. The paper says the limiting curve must not be used to accept a design at moderate speed. |
| The contact bound lost a factor that grows with the number of stages. | Replaced by a one-sided bound with the sharp constant (Proposition 3.1). |
| During preparation, a step-size fault in the direct integrator could miss a brief wall crossing and understate a limit by several per cent. | Found by comparison with the series solver, and fixed. The two now agree to better than one part in a million on the worked example. |

### Positioning and claims

| Objection | Disposition |
|---|---|
| Khatib advised choosing the range from speed and deceleration ability, so a fixed range departs from his advice. | Stated, with the range-independent lower bound. |
| Scaling alone suggests the V⁻⁴ requirement. | Said so. Section 1.3 lists what the theorems add. |
| The steep growth might be blamed on lag in general. | The ramp command shows that it belongs to this way of scaling the controller. Controllers that feed back the actuator state are cited. |
| A small transfer-function error was presented without its input scale. | The norm is defined, and the discrepancy scaled by the input is given beside it (Section 7.3). |
| The weighted-integral criterion resembles known work on Volterra equations. | Credited to Yang and Brunner (2014), Theorems 3.6 and 3.7. No priority claim is made. |
| Very large force limits could be read as engineering. | Labelled as a theoretical family. Examples with moderate numbers and a worked example in physical units are included and marked illustrative. |

### Presentation

| Objection | Disposition |
|---|---|
| Two overlapping reports with clashing notation. | One paper, one proof per result, one notation table, and a conversion between the two systems of units. |
| Hard to follow for non-specialists. | Plain-language introduction, a purpose statement at the start of each section, and a four-step guide to use. |

### Left open

- Certified thresholds over ranges of physical parameters, other force exponents beyond the classification, and the best position-only command (Section 10).
- Sampling, sensing error, glancing approaches with attraction to a goal, and oscillatory actuators.
- The constants in the uniform bound are far from sharp, and the limit constant is not certified.
