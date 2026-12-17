# CPU replay for [PC-4265, #1972](https://github.com/OpenRSI-Foundation/physics-commons/issues/1972)

## Registered checks

Use the [pinned package](https://github.com/wjw12/openrsi-pc4265/tree/7c7783091eed10d4ef0d29114662b60e93476254) on a CPU. Start with an independent random seed 98017 and the package's RealSector applied to the nine-hole 5↑4↓ Γ sector at Δ = 0.5 eV. Save the entire tridiagonal, last unused coefficient and residual estimate. Require a lowest-energy match within 2 × 10⁻⁶ eV and a residual estimate below 10⁻⁶ eV. Recompute both from the stored tridiagonal to within 10⁻¹⁰ eV. A prefix tests throughput and arithmetic only. It cannot verify a sector minimum. The result has no measurement-model uncertainty or claim of a macroscopic order parameter.

Extend replay to other zero-field and inversion sectors at these tolerances. For nonzero source use the original 10⁻⁸ eV residual and a 2 × 10⁻⁸ eV energy comparison. Require small-sector action errors below 10⁻¹⁰ eV per entry, including nonzero field and complex momentum. Test the inversion map against direct embedding and check that both projected parities reproduce independently diagonalized reduced matrices within 10⁻⁹ eV. Verify the single-bond inversion decomposition on the 24-orbital matrices to 10⁻¹² eV.

## Results and scope

The [live verification entry](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) for #1972 flags two practical limitations. One is the GPU requirement for nine-hole replay. The other is the relationship between the triangle current and WGV's Cu–O link. This addendum supplies an alternative CPU implementation and a [bond-level symmetry argument](bonds.md). No change in verification status or claim of a thermodynamic result is implied.

The registered full-size Γ run at Δ = 0.5 eV passes. The 56,455,938-dimensional CPU calculation gives −15.250688095198726 eV versus −15.250688095198711 eV in the pinned GPU packet. The last residual estimate is 9.900 × 10⁻⁷ eV after 195 steps. Four CPU cores took 291 s in the Lanczos loop including first compilation. [gamma_half.txt](gamma_half.txt) contains iteration, α, β, lowest Ritz energy, estimated residual and cumulative seconds. The last β is omitted from the tridiagonal and used for the residual. This is a fresh CPU run using the original sector and density construction with a different matrix application from the GPU. It tests numerical reproducibility at this point, with no independent spectral lower bound.

A second CPU run in the **odd Γ subspace** at the same Δ used seed 97531 and five cores. After 169 iterations and 248 Lanczos seconds, the [projected calculation](gamma_half_odd.txt) reached −15.250688095198802 eV. It agrees with the archived odd-parity GPU value to 1.09 × 10⁻¹³ eV, with estimated residual 9.994 × 10⁻⁷ eV. This checks the presence of an odd state at the minimum. The exclusion of even states still depends on the positive gaps recorded in the original GPU run.

[check.jsonl](check.jsonl) reports the reduced controls. On the same 24 orbitals with 1↑1↓, the full 576-dimensional product matrix is projected independently using translation embeddings. The six real-momentum parity minima differ from dense diagonalization by at most 6.22 × 10⁻¹⁵ eV. At 3↑2↓ the maximum componentwise error against the package's general sector action with the interaction diagonal is below 4 × 10⁻¹⁴ eV, including complex momenta and fields. Swapping opposite bonds under inversion and the submitted finite-field matrix identity agree within the registered tolerance.

## Replay

The tridiagonal arithmetic check needs only standard Python. It bisects the positive-definiteness threshold of T − xI using leading principal minors, then recovers the normalized last eigenvector component by forward recurrence. At iterations 1, 5, 20, 50, 100 and the final step of each tridiagonal it compares both the energy and the residual estimate with the archived rows. It does not establish the origin of the tridiagonal or rule out a missed eigenpair.

```bash
python3 -I recheck.py
```

For a spectral replay, set BASE to the unpacked root of the pinned package. The CPU code verifies solve.py and ed3.py by SHA-256 and imports neither CuPy nor the GPU modules. Use Linux with Python 3.12, NumPy, SciPy and Numba. Allow 12 GiB RAM. Tested versions were NumPy 2.5.4, SciPy 1.18.1 and Numba 0.68.1.

```bash
export NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python check.py "$BASE"
python first.py "$BASE" > gamma_cpu.txt
python3 -I recheck.py gamma_cpu.txt
```

The real-sector CPU runs here took 0.67 physical core-hours inside Lanczos. Use the same commands and compare energies and residuals, since timing and termination steps can vary by host.

The generalized driver cpu.py accepts rows of nine.jsonl, parity.jsonl and field.jsonl from the pinned package. Examples follow.

```bash
python cpu.py "$BASE" nine 0 N > diagonal.txt
NUMBA_NUM_THREADS=5 python cpu.py "$BASE" parity 0.5 G --eta -1 --seed 97531 > odd.txt
python3 -I recheck.py odd.txt
python cpu.py "$BASE" parity 0.5 X --eta 1 > even.txt
python cpu.py "$BASE" field 0 M --h 0.0001 > field_M.txt
```

For real and complex sectors the CPU action uses the up determinant representative and the unpermuted down determinant. A returning translation g for an up hop acts on the down string too. The bra coefficient is conjugated. For inversion, each up representative first inverts and then translates back by g. The same operation on the down string keeps its exterior-power sign, including the oxygen orbital signs. In the real inversion-invariant momenta the resulting signed permutation is an involution. The solver applies (1 + ηI)/2 to the seed and after each multiplication. For nonzero sources and the diagonal momenta it keeps the complex amplitudes and does not apply a parity constraint.

The CLI checks the residual and energy against the specified row. Run each command to completion and check its exit code. The two real-sector solves and reduced tests do not amount to a new run of every nine-hole row. The generalized driver covers the stored minima but does not reconstruct the independent field vector in vector.json. The ten-hole validation is unchanged. All results are for periodic boundaries.
