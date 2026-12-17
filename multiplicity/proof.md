# What removing two vectors tests

Fix 5↑4↓, Δ = 0.5 eV, the periodic eight-cell cluster and the real Γ block of [#1972](https://github.com/OpenRSI-Foundation/physics-commons/issues/1972). Work in the inversion-odd space. The Hamiltonian is real and spin independent. All dimensions here count states in a single S_z = 1/2 sector. This sector has one representative per spin multiplet.

## The necessary pair

The signed spatial quarter turn R preserves Γ. In the ed3 orbital gauge one choice sends d to d, east oxygen to north oxygen, and north oxygen to minus west oxygen, and rotates all Cu coordinates. Multiplying all orbitals by a common sign is immaterial. Its exterior-power lift remains orthogonal. R² is inversion and hence −1 on the odd block. Thus R is skew-symmetric there, and for any real normalized vector a the vector b = Ra has unit norm and is orthogonal to a. The code uses the transpose quarter turn with these same properties. Every odd Γ eigenspace has even real dimension.

We reconstruct a from an independent-seed tridiagonal and explicitly check both residuals. For exact orthonormal a,b, projecting the odd block orthogonal to both and minimizing gives an energy between its first and third eigenvalues by the min–max principle. A compressed minimum above the ground energy excludes multiplicity greater than two. A **Ritz value** for the compression is an upper estimate of that minimum. Thus a converged higher Ritz value alone is evidence, not an exclusion certificate.

## Sensitivity to a missed ground vector

The following additional test works for any prefix. Suppose the exact odd Γ ground level λ has dimension at least four and lies below the threshold L = −15.250688095198711 + 0.0001 eV. Before drawing the new Gaussian start, fix two real orthonormal ground vectors q orthogonal to both removed vectors. They exist even if a,b are approximate. For either q the exact odd projection and every subtraction in the span of a,b leave the inner product with q unchanged. No estimate of the gap to other odd levels is needed.

Let v_i be the computed Lanczos vectors and z_i = qᵀv_i. Write T for the m-step tridiagonal with diagonal α and off-diagonal β and write β_m for the unused coefficient. Assume a bound ε on the absolute scalar defect of each executed recurrence along q. Then

    (T − λI)z = −β_m e_m z_(m+1) + δ,    |δ_i| ≤ ε.

Here the entries of z on the left are z₁ through z_m. The defect includes the matrix action, projection roundoff, subtraction and normalization, using the recorded binary64 coefficients. It is zero for exact recurrence arithmetic. No mutual orthogonality of v_i is needed. This is a conditional diagnostic. No interval verification of the sparse matrix products is claimed.

With S = diag(1,−1,1,…) set A = S T S − LI. If all unpivoted LDLᵀ pivots are positive, A is positive definite with nonpositive off-diagonals. Its inverse is entrywise nonnegative by the triangular recurrences. The inverse for any smaller shift λ is entrywise bounded by A⁻¹, by the resolvent identity. In particular

    |z₁| ≤ β_m (A⁻¹)₁ₘ ‖v_(m+1)‖ + ε Σ_j (A⁻¹)₁ⱼ.

The script [overlap.py](overlap.py) rounds the logged decimal numbers back to binary64, converts exactly to Decimal, then rounds each LDLᵀ pivot down and each nonnegative entry bound up. It reports the two multipliers and evaluates the sensitivity for several ε using the terminal norm allowance 1.00001. The ε = 10⁻⁸ eV scenario is the preselected diagnostic. It is an assumption rather than a validated floating-point theorem.

For intuition only, suppose additionally that the unprojected start g has ideal independent standard normal entries and |qᵀg − s z₁| ≤ 10⁻⁸ for both q, where s ≤ 15000 is the norm used before normalization. For a fixed start-overlap cutoff b the joint event of this hypothesis, the norm/defect limits, and an observed overlap upper bound ≤ b requires two independent standard normals to be ≤ 15000b + 10⁻⁸ in absolute value. Its probability under the extra-copy hypothesis is at most

    min(1, (2/π) (15000b + 10⁻⁸)²).

This is a fixed-threshold small-ball calculation. It is not a posterior probability, a confidence statement conditional on selection of the data, or a bound on a fixed pseudorandom stream. Report the preselected b = 10⁻⁶ cutoff separately. A small conditional value cannot rule out implementation error.

## Transporting the multiplicity to the other momenta

Use the [four commuting pair exchanges](https://github.com/wjw12/openrsi-pc4265/blob/7c7783091eed10d4ef0d29114662b60e93476254/symmetry.md) on the tilted torus. In the inversion-odd, z-translation-even subspace at any fixed energy, simultaneous swap eigenvectors have exactly two odd pair labels, one on each bipartite sublattice. The two labels are adjacent horizontally or vertically on the 2 × 2 label square. The horizontal and vertical subspaces are invariant under translations. On the horizontal subspace define an involution by the sign +1 for a pair on the first row of labels and −1 on the second row. This commutes with H and T_x and anticommutes with T_y. It therefore gives a **bijection**, not just an injection, between horizontal subspaces at Γ and X = (0,π), as well as between Y and M. The vertical counterpart exchanges Γ with Y = (π,0), and X with M. Rotation equates the horizontal and vertical dimensions at Γ and at M. At each energy separately, the odd multiplicities satisfy

    d_X = d_Y = (d_Γ + d_M)/2.

Assuming the recorded momentum and even-sector gaps, the ground energy is absent at M and at the diagonal momenta, and all ground vectors at Γ,X,Y are odd. Thus a Γ ground doublet suffices for exactly one ground state each at X and Y. This uses the particular extra symmetry of this torus.

## Consequence for Cu–O currents

At Γ let the projected Cu-to-east current, summed over cells, act on a single real odd doublet. It is i times a real two-by-two antisymmetric matrix since hopping is real. Every such matrix is unchanged by conjugation by R, a real rotation of determinant +1 on the doublet. The four projected outgoing bond currents must be equal. Their sum is i[H,N_d], where N_d is total Cu occupation. Its projection onto a single energy eigenspace vanishes, so each projection is zero. At X and Y nondegenerate real eigenvectors have zero expectation of imaginary antisymmetric currents. Translation sums have no cross terms between momenta. Spin scalars preserve this conclusion on the full multiplets.

Consequently, **conditional on the multiplicities and the original sector minima**, every state in the finite ground space has zero signed current on each individual translation-averaged Cu–O bond orientation. This conclusion is stronger than inversion alone. It does not fix local currents for translation-breaking superpositions, current magnitudes or correlations, the response to other source operators, or the interacting infinite-area limit. It supplies no numerical conversion between the submitted triangle probe and the variational Jdp in Weber, Giamarchi and Varma, [PRL 112, 117001](https://doi.org/10.1103/PhysRevLett.112.117001), Table I.

### Scale of the defect allowance

This estimate explains the choice of ε. Assume standard binary64 arithmetic with unit roundoff u ≈ 1.11 × 10⁻¹⁶, ordinary correctly rounded operations or fused multiply-add, benign underflow and no overflow. Write γ_k = ku/(1−ku). The sparse Γ row has at most 54 off-diagonal contributions (nine holes, degree at most six), each of magnitude at most 1.4 eV. Its diagonal is at most 4×8 + 5×4 + 9×0.5 eV, since n_d n_p ≤ 20. The bound 140 eV therefore applies to the maximum row sum of the entrywise absolute matrix, and to its column sums by symmetry. It also bounds the 2-norm of that absolute matrix. Production coefficients at Γ have phases ±1 and the diagonal is built from exact half-integers.

For a normalized recurrence vector the usual sparse dot-product model thus gives a normwise error on the order of 140γ₂₅₆ < 5 × 10⁻¹² eV, allowing for the coefficient rounding and the number of operations per entry. The signed-permutation projection has at most two terms per entry. A long parallel dot product may have much larger relative error after cancellation, but its computed projection coefficient multiplies a vector orthogonal to q. Only the error of entrywise application of that subtraction matters along q. Similarly we use the *actual* α,β, not ideal dot products. The sum-of-squares norm reduction has nonnegative summands and length below 6 × 10⁷, giving a scale γ(120,000,000) < 2 × 10⁻⁸ for normalized squared norms. At this scale a dot product with either unit vector has magnitude below 150 eV by absolute Cauchy–Schwarz. Even absolute sums of intermediate vector terms of norm 1000 eV would incur only about 10⁻¹² eV for ten rounded operations per entry. These scales motivate a conservative sensitivity test. Compiler transformations, exact operand ordering and the random generator have not been independently certified.

## A residual bound for the reconstructed pair alone

One comparison does not use the no-extra-copy hypothesis. Take an exactly odd real unit vector a and b = Ra. On their span all four compressed uniform bond currents agree by the quarter-turn argument even when that span is not an eigenspace. Each has zero diagonal and a purely imaginary off-diagonal matrix element. Hence the largest absolute expectation of D_E over all complex unit combinations of these two vectors is

    |⟨a|[H,N_d]|b⟩|/4 ≤ ‖N_d − 4.5‖ (‖(H−E)a‖ + ‖(H−E)b‖)/4.

The shift by 4.5 leaves the commutator unchanged. The particle number is nine, so ‖N_d − 4.5‖ ≤ 4.5. With the explicitly measured residuals below 10⁻⁶ eV, this gives an estimated upper limit of 2.25 × 10⁻⁶ eV in total or 2.813 × 10⁻⁷ eV per cell **on this span**. This uses the exact algebra applied to the numerically reconstructed doublet. Its tiny parity and orthogonality errors are reported separately. It does not bound a missing copy or a finite-field minimum.
