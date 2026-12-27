# CPU replay and Cu–O currents for PC-4265

This material supplements [Physics Commons #1972](https://github.com/OpenRSI-Foundation/physics-commons/issues/1972) and uses the [pinned original code and data](https://github.com/wjw12/openrsi-pc4265/tree/7c7783091eed10d4ef0d29114662b60e93476254).

- The [CPU replay](followup/README.md) reproduces two full nine-hole Γ energies at Δ = 0.5 eV on the eight-cell periodic torus, with independent starts. It also tests both parity projections and complex finite-field matrix actions in reduced sectors.
- The [multiplicity test](multiplicity/README.md) removes the reconstructed odd state and its quarter-turn partner. The next numerical minimum in that block is 133.6195 meV higher in total energy. The [argument](multiplicity/proof.md) explains why the inferred doublet, together with the original momentum and parity tests, implies zero signed current on every translation-averaged Cu–O bond orientation in the finite ground space.

The multiplicity conclusion is conditional. Ritz residuals cannot certify that the eigensolver found every lower state. The sensitivity analysis states its additional assumptions. The finite-size argument makes no inference of interacting thermodynamic order and supplies no numerical conversion from the triangle probe to the WGV single-link observable.

## Quick replay

From this directory, with only standard Python, run

```bash
python3 -IB followup/recheck.py
python3 -IB multiplicity/overlap.py
```

These commands check the stored tridiagonal arithmetic and the conditional overlap calculation. For actual many-body CPU runs, use the commands in the two linked guides, each run in its own directory. Set BASE to an absolute path to the unpacked pinned commit. The only nonstandard dependencies are NumPy, SciPy and Numba. [Work log and selected tool records](log.md).

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
