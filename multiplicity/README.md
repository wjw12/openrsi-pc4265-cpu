# Multiplicity test at Δ = 0.5 eV

## Result on the eight-cell torus

**Both numerical gates pass.** The [reconstructed odd Γ vector](rebuild.txt) has Rayleigh quotient −15.250688095198589 eV and full-H residual 9.994 × 10⁻⁷ eV. Its quarter turn has the same residual to this precision. The measured overlap is 6.63 × 10⁻¹⁵, the error in R²a = −a is 2.72 × 10⁻¹⁹, and ‖[H,R]a‖ = 3.06 × 10⁻¹⁵ eV.

After both vectors are removed, the [208-step compressed solve](complement.txt) gives −15.117068597240195 eV, an estimated separation of **133.6195 meV total**. The terminal residual estimate is 9.864 × 10⁻⁶ eV. The largest removed-direction overlap observed in its Krylov vectors was 3.27 × 10⁻¹⁶. This is a separation to the estimated compressed odd Γ minimum. It does not give the excitation gap over all momenta, or a rigorous lower bound on a third eigenvalue.

The [overlap calculation](overlap.py) passes its separate test. Under the registered 10⁻⁸ eV scalar recurrence defect assumption, any additional exact ground vector orthogonal to the removed pair must have initial overlap below 1.080 × 10⁻⁹. The same estimate with 10⁻⁶ eV defects is 1.076 × 10⁻⁷. Under the ideal independent Gaussian assumptions in [the argument](proof.md), a hidden extra doublet meeting the preselected 10⁻⁶ overlap cutoff in both directions requires an event of probability at most 1.44 × 10⁻⁴. This is a model for sensitivity to the start vector, with no certification of the floating-point implementation or random generator.

**Interpretation.** The data support exactly one odd Γ doublet at this offset. Assuming that multiplicity and the original momentum and parity exclusions, the [pair-exchange argument](proof.md) fixes ground-state dimensions (Γ,X,Y) = (2,1,1) in S_z = 1/2. Every translation-averaged signed Cu–O bond current then vanishes in the finite ground space, including coherent superpositions. On the reconstructed pair alone the measured residuals give an estimated per-cell bound of 2.813 × 10⁻⁷ eV for each such current independently of other states. This extends the symmetry comparison in [the first addendum](../followup/bonds.md) at Δ = 0.5 eV. It makes no such multiplicity claim at the other offsets.

## Registered checks

In the pinned data the unrestricted Γ and X sector minima coincide to much better than 10⁻⁵ eV. The lower Γ level is odd under inversion. Preserve the first CPU addendum and replay its odd Γ tridiagonal on the full 56,455,938-dimensional space. Require the reconstructed unit vector to have norm before normalization within 10⁻⁵ of one, odd-parity error below 10⁻¹⁰, energy within 2 × 10⁻⁶ eV of the reported Γ minimum and explicit residual below 2 × 10⁻⁶ eV. Obtain its partner by signed orbital quarter turn. Require the square of this transformation to give inversion, orthogonality and commutation with H to 10⁻¹⁰ in Euclidean norm. Check the signed one-body and density symmetries to 10⁻¹² eV.

Remove both vectors and solve the remaining odd Γ problem with independent Gaussian seed 36791. Project after each multiplication. Target terminal Lanczos residual estimate <10⁻⁵ eV. The extra-copy hypothesis is disfavoured numerically if the lowest remaining energy is more than 10⁻⁴ eV above the unrestricted odd energy and projection leakage stays below 10⁻¹⁰. An unresolved or missed state precludes any unconditional multiplicity claim. There is no measurement-model uncertainty. The exact conditional interpretation uses the min–max principle, followed by the finite-torus symmetry relating Γ to X and Y.

### Conditional overlap diagnostic

Before starting the independent deflation seed, register a separate sensitivity test. If an exact extra Γ ground vector exists, choose one orthogonal to the removed pair. Test the actual three-term recurrence against this vector. Bound its overlap with the initial Lanczos vector from the first row of the inverse of T − λI, uniformly for λ ≤ −15.250688095198711 + 10⁻⁴ eV. Treat a per-step scalar defect bound of 10⁻⁸ eV as an explicit assumption, and show the dependence on the assumed defect instead of giving an unconditional confidence level. Require terminal norm ≤ 1.00001 and initial Gaussian normalization ≤ 15000. Report whether a maximum start overlap below 10⁻⁶ follows. The overlap test is secondary. The gap and convergence requirements remain unchanged.

## Reproduction

This directory and the [earlier CPU addendum](../followup/README.md) go side by side. Keep the addendum unchanged. BASE is the unpacked root of the [original pinned #1972 package](https://github.com/wjw12/openrsi-pc4265/tree/7c7783091eed10d4ef0d29114662b60e93476254). Use the CPU dependencies from the first addendum. A temporary NumPy vector consumes about 431 MiB of disk. On the original Linux host the two commands ran under 12 GiB RAM with six physical cores. Run from this directory. Preserve the supplied logs and put new output in scratch.

```bash
set -e
work=$(mktemp -d)
export NUMBA_NUM_THREADS=6 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python rebuild.py "$BASE" "$work/psi.npy" > "$work/rebuild.txt"
python deflate.py "$BASE" "$work/psi.npy" > "$work/complement.txt"
python3 -I overlap.py "$work/complement.txt"
```

The recurrence replay uses the exact stored coefficients and seed, including the ordering and normalization convention in the first addendum. Floating-point differences between hosts can affect a long recurrence. Check the explicit residual before accepting a replay. The complement search uses the same row order and an independent seed. For each tridiagonal row, columns are iteration, α, β, lowest Ritz energy, residual estimate, and cumulative seconds. The first JSON record gives the two-vector checks, and the last gives the termination tests. Run `python3 -I overlap.py` on its own for the standard-library overlap calculation on the stored coefficients. This checks the inverse bounds, without repeating the underlying Hamiltonian operations.
