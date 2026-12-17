# CPU addendum work log

All times UTC on 17 December 2026. See [selected tool records](trace/tool-excerpts.md) for commands and outputs.

- 06:18. Read [#1972](https://github.com/OpenRSI-Foundation/physics-commons/issues/1972) and the [verification entry](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json). Downloaded the exact public commit cited in the issue. Compared it to the original research files and fixed hashes for the two CPU dependencies.
- 06:19. Registered the checks in README.md. Started first.py with seed 98017, four physical CPU cores, no GPU and a 12 GiB host limit.
- 06:21–06:25. Implemented the general CPU solver and ran check.py on one additional core. All embedding, action, parity and bond checks passed. The unrestricted Γ point converged in 195 iterations. Rechecked the tridiagonal with direct positive-definiteness bisection in standard Python.
- 06:26–06:31. Ran cpu.py in odd parity at the same Γ point with seed 97531 and five cores. It converged in 169 iterations. The independent tridiagonal arithmetic passed. Derived the symmetry comparison in bonds.md, with the multiplicity-dependent extension conditional.
- 06:35–06:37. Rechecked both tridiagonals and read all the redacted excerpts. This replay does not independently determine the even-sector gaps or certify a minimum eigenvalue.
