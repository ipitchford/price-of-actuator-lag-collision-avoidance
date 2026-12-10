# The price of actuator lag in repulsive collision avoidance

Version 0.1.0-candidate. DOI: [10.5281/zenodo.25053154](https://doi.org/10.5281/zenodo.25053154) (all versions: [10.5281/zenodo.25053153](https://doi.org/10.5281/zenodo.25053153)).

Start with **manuscript.pdf**.

A common way to keep a robot off a wall is to push it back with a force that grows as the gap closes, up to a limit. Real actuators respond with a delay, and engineers usually leave the fastest parts of that response out of their models. Suppose the robot must now approach faster, and the force limit is raised to match. How much force is needed, and how good must the actuator model be?

The paper answers this for one head-on approach, a fixed repulsion that grows like the inverse cube of the gap (Khatib's classical force), and an actuator made of first-order response stages. V is the approach speed, T1 and T2 the response times, and κ the strength of the repulsion.

Main results:

- **Each response stage changes the kind of growth.** The force limit needed grows like V³ with no lag, like V⁹ with one stage, and exponentially in V⁴ with two. With three or more stages, no limit is enough above a certain speed.
- **One number governs an omitted stage:** S = T1·T2·V⁴/κ. At high speed, safe and unsafe encounters are separated by a single increasing curve k_c(S), where k is the limit in units of T1³V⁹/κ².
- **The price law.** For large S the curve behaves like K·S^(−9/8)·e^(3S/2). A version that is uniform over finite speeds and ranges joins the V⁹ law to the exponential one.
- **What this means for a model.** With a force limit of order V⁹, an omitted stage is harmless only if T2 shrinks like V⁻⁴. At large S, ten times more force raises the tolerable S by only about 1.5.
- **A way out.** A command that rises linearly across the range needs a limit that is only polynomial in V, and tolerates an omitted stage of order 1/V. The paper gives an explicit sufficient limit.
- **Certified numbers.** Seven values of k_c are enclosed by interval arithmetic.

**What is not claimed.** The results are mathematical. No device is modelled and no hardware or field data are used. They cover one head-on approach to a plane wall, with exact sensing and no actuator memory on entry. Force limits such as 10^18 in one example belong to a theoretical family. The limiting curve can rule a design out, but at moderate speed it must not be used to approve one. The constant K ≈ 0.0295 is computed, not certified.

The research, proofs, computations and drafting were carried out with AI assistance. The manuscript has not been peer reviewed; `REVIEW.md` records the AI-assisted checking that was done. Author: Anonymous.

## Reproduce the checks

From `code/`, with Python 3.10 or later and the packages in `requirements.txt`:

~~~sh
python -B run_all.py            # everything, about 15 minutes with 4 workers
python -B run_all.py --quick    # omits the two slow interval bounds at S = 8
~~~

The run ends with "ALL CHECKS PASSED" only if every step succeeds. The scripts do not rely on `assert`, so they also fail properly under `python -O`.

- `certificates.py`, `interval.py`: the rigorous bounds of Table 2. Outward-rounded integer arithmetic, standard library only.
- `threshold_orbit.py`: a separate 34-digit computation of the threshold, for the limiting and the finite encounter. Not rigorous.
- `price_law_checks.py`: numerical checks of the price law and its constant.
- `paper_numbers.py`: the examples, the bounds in them (exact rational arithmetic where the paper proves an inequality), and every row of Tables 3 and 4.
- `encounters.py`: direct integration of the physical equations, used for cross-checks and Figure 2.
- `make_figures.py`: `figure1.pdf` and `figure2.pdf`.

Only the certified bound k_c(4) > 1.61 is used in a proof (Proposition 7.3). Recorded outputs are in `code/results/`.

To rebuild the PDF: `latexmk -pdf manuscript.tex` (it needs `references.bib` and the two figures).

## Files

- `manuscript.tex`, `manuscript.pdf`, `manuscript.bbl`, `references.bib`, `figure1.pdf`, `figure2.pdf`: the paper.
- `code/`: scripts and `results/` (recorded outputs and certificate records).
- `REVIEW.md`: the record of AI-assisted checking. It is not peer review.
- `LICENSE.md`, `licences/`: CC0 1.0 for text, figures and outputs, MIT for code, and the font licences.
- `SHA256SUMS`: digests of every other file.
