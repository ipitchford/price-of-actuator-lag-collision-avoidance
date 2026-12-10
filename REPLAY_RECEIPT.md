# Replay receipt (0.1.0-candidate)

## Release replay, 10 December 2026

- Fresh copy of the package; working directory `code/`; command `python -B -O run_all.py --workers 4` with `PYTHONOPTIMIZE=1`.
- Interpreter: CPython 3.12.11 with mpmath 1.4.1, gmpy2 2.3.2, SciPy 1.18.1, NumPy 2.5.5 and Matplotlib 3.11.2, on macOS (arm64). BLAS/OpenMP threads 1.
- Result: all five steps passed, with 14 of 14 interval bounds certified. The run ended "ALL CHECKS PASSED" (exit status 0) after 885 seconds.
- Regenerated outputs equal the recorded ones byte for byte, including the certificate records and both figures, with two exceptions: the order and run times of the lines in `certificates.txt`, and the run times and interpreter line of `run_all.txt`. The recorded files are the ones shipped.
- While the replay ran, the wording of one literature credit was corrected in the manuscript, its bibliography and `REVIEW.md`, and the DOI was then added. No code, figure or recorded output changed, and the tables that `paper_numbers.py` compares with the manuscript did not change.
- Negative controls (under `-O`): two false bounds at S = 0 (k_c > 0.0220 and k_c < 0.0210) were refused, and a changed entry in the worked-example table made `paper_numbers.py` fail (exit status 1).

## Continuous integration

The GitHub workflow `.github/workflows/verify.yml` checks `SHA256SUMS` and runs `run_all.py --quick` under `python -B -O` on Linux with the same package versions. It then checks that the 12 certified bounds it runs are the recorded ones, that the seven computed thresholds agree with the recorded ones within a relative 1e-9, and that the two false bounds above are refused. The two slow bounds at S = 8 are not run in CI; they were replayed locally as above.
