# What inversion says about a Cu–O bond

[Weber, Giamarchi and Varma, PRL 112, 117001 (2014)](https://doi.org/10.1103/PhysRevLett.112.117001), [author copy](https://access.archive-ouverte.unige.ch/access/metadata/1a3d459c-3bf6-421e-8ece-4d04f3e96e40/download), Fig. 2(b) and Table I, give a current pattern including axial oxygen currents, and a Jdp column for their ten-hole calculation. We address the symmetry of a directed Cu–O current, without assuming a conversion from a variational magnitude to our nine-hole probe.

## Exact operator comparison

In the real hopping gauge define the oriented current on the ordered pair (a,b) by −i t_ab times (h†_a h_b − h†_b h_a), summed over spin. As in [the original calculation](https://github.com/wjw12/openrsi-pc4265/tree/7c7783091eed10d4ef0d29114662b60e93476254), charge and ℏ are stripped. Write D_E, D_N, D_W, D_S for the sums over all cells on pairs ordered from the copper to its four oxygen neighbours. Let B_EN, B_WS, B_EW, B_NS be the corresponding sums on oxygen pairs in the indicated order. Inversion about a copper swaps D_E with D_W and D_N with D_S. It exchanges B_EN with B_WS and reverses B_EW and B_NS. The orbital signs in the hopping and the two hole operators cancel in the bond transformation.

The submitted operator is

    J = (D_E − D_W − D_N + D_S + B_EN − B_WS)/3.

It is odd, as are D_E − D_W and D_N − D_S individually. So are the axial oxygen currents even though they do not enter J. For a projector P onto a ground manifold of a single inversion parity, P O P = 0 for **each** of these odd operators O. This extends the selection rule to the Cu–O part of a uniform inversion-odd pattern, independently of the normalization of J. A nonzero pure ΘII pattern of opposite outward currents on the two collinear Cu–O links is excluded on the finite torus under this parity premise.

In contrast, D_E contains the even operator (D_E + D_W)/2 as well as the odd difference (D_E − D_W)/2. Both have nonzero one-body Frobenius norm, verified in check.py. The common-parity result alone gives P D_E P = P D_W P. The corresponding current equality is for translation averages, or individual cells in a translation eigenstate. A single local bond in a superposition of distinct momenta can have off-diagonal terms. Neither the finite-field secant nor the fixed-current energy cost in #1972 transfers numerically to a single link.

## Conditional strengthening for the entire uniform bond

There is a useful stronger implication **if there are no extra copies of the minimal momentum multiplet**. Use the real occupation basis in a fixed spin projection S_z = 1/2. Assume a two-dimensional odd ground subspace at Γ or M, and one-dimensional ground subspaces at X and Y. This additional multiplicity assumption has not been established by the sector minima.

At X and Y a real nondegenerate vector has zero expectation of every purely imaginary current. At Γ or M choose a real orthonormal basis of the two-dimensional subspace. Each projected D is i times a real antisymmetric matrix. The orbital quarter turn R about Cu preserves this momentum and acts by a real orthogonal matrix with R² = inversion = −1 there. Spin is a spectator. Thus det R = +1 and conjugation by R preserves every two-by-two antisymmetric matrix. R cycles the four Cu–O bond sums, so their projections are all equal. Their sum is i[H,N_d] with N_d the total copper occupation. Projection onto any single energy eigenspace annihilates that commutator. Consequently each projected D vanishes separately. Distinct momenta do not mix under the uniform sums. Since all the operators are spin scalars, the same conclusion then holds in the full spin multiplets.

This proof uses neither a fit nor an assumption of vanishing axial oxygen current. It concerns the *signed expectation* of the uniform bond sum. It imposes no such zero on a squared current, a correlation function, an unsigned measure, or the current after taking the interacting infinite-area limit.
