# Multiplicity work log, 17 December 2026 UTC

- 06:40–06:41. Located the Γ/X minima at Δ = 0.5 eV in the original packet. Registered a second pass on the previously stored CPU tridiagonal and a two-vector deflation test. Launched rebuild.py.
- 06:42–06:45. Wrote the signed rotation, registered the separate recurrence sensitivity diagnostic and checked the 169-step reconstruction. Its full-H residual is 9.994 × 10⁻⁷ eV. Launched deflate.py with an independent start.
- 06:47–06:51. The signed symmetry and two-vector checks passed. Worked out the alternating-sign inverse bound and the exact multiplicity transport to X and Y. The 69-step prefix did not resolve the overlap cutoff. The 109-step prefix resolved it conditionally while the complementary energy residual was still too large.
- 06:52. The full complementary solve passed the residual threshold in 208 iterations. The reconstruction and complementary calculation spent 211 and 265 seconds respectively in the main loops on six physical CPU cores, about 0.80 core-hours. Reviewed the trajectory excerpts and checked the stored tridiagonal using standard Python. See [README.md](README.md) for resulting numbers and limitations.
