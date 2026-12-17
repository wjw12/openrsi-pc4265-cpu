# Selected tool records, multiplicity test

These UTC excerpts are from the private Codex research session of 17 December 2026. D denotes the PC-4265 folder, J denotes the multiplicity test, and F is the scratch folder holding the pinned dependency bundle. Wrappers, private identifiers, unrelated work and long outputs are omitted. Timestamps include asynchronous launches and later log reads.

**2026-12-17T06:41:01.861Z**

```
cat >"$J/README.md" <<'EOF'
# Multiplicity test at Δ = 0.5 eV

## Registered checks

In the pinned data the unrestricted Γ and X sector minima coincide to much better than 10⁻⁵ eV. The lower Γ level is odd under inversion. Preserve the first CPU addendum and replay its odd Γ tridiagonal on the full 56,455,938-dimensional space. Require the reconstructed unit vector to have norm before normalization within 10⁻⁵ of one, odd-parity error below 10⁻¹⁰, energy within 2 × 10⁻⁶ eV of the reported Γ minimum and explicit residual below 2 × 10⁻⁶ eV. Obtain its partner by signed orbital quarter turn. Require the square of this transformation to give inversion, orthogonality and commutation with H to 10⁻¹⁰ in Euclidean norm. Check the signed one-body and density symmetries to 10⁻¹² eV.

Remove both vectors and solve the remaining odd Γ problem with independent Gaussian seed 36791. Project after each multiplication. Target terminal Lanczos residual estimate <10⁻⁵ eV. The extra-copy hypothesis is disfavoured numerically if the lowest remaining energy is more than 10⁻⁴ eV above the unrestricted odd energy and projection leakage stays below 10⁻¹⁰. An unresolved or missed state precludes any unconditional multiplicity claim. There is no measurement-model uncertainty. The exact conditional interpretation uses the min–max principle, followed by the finite-torus symmetry relating Γ to X and Y.
```

**2026-12-17T06:41:06.608Z**

```
$D/multiplicity/rebuild.py $F/base $D/raw/multiplicity/psi.npy > $D/raw/multiplicity/rebuild.txt
```

**2026-12-17T06:42:41.050Z**

```
cat >$J/deflate.py <<'PY'
"""Remove a quarter-turn pair from the odd Γ block and minimize the complement."""
```

**2026-12-17T06:44:05.336Z**

```
cat >> $D/multiplicity/README.md <<'EOF'

### Conditional overlap diagnostic

Before starting the independent deflation seed, register a separate sensitivity test. If an exact extra Γ ground vector exists, choose one orthogonal to the removed pair. Test the actual three-term recurrence against this vector. Bound its overlap with the initial Lanczos vector from the first row of the inverse of T − λI, uniformly for λ ≤ −15.250688095198711 + 10⁻⁴ eV. Treat a per-step scalar defect bound of 10⁻⁸ eV as an explicit assumption, and show the dependence on the assumed defect instead of giving an unconditional confidence level. Require terminal norm ≤ 1.00001 and initial Gaussian normalization ≤ 15000. Report whether a maximum start overlap below 10⁻⁶ follows. The overlap test is secondary. The gap and convergence requirements remain unchanged.
```

**2026-12-17T06:45:28.950Z**

```
$D/multiplicity/deflate.py $F/base $D/raw/multiplicity/psi.npy > $D/raw/multiplicity/complement.txt
```

**2026-12-17T06:45:33.365Z**

```
tail -2 $D/raw/multiplicity/rebuild.txt
```

**2026-12-17T06:45:35.903Z**

```
step 160 189.48
{"steps": 169, "norm": 0.9999999999997389, "odd_error": 2.718773519101005e-19, "energy": -15.250688095198589, "residual": 9.993870738215884e-07, "estimate": 9.993870049576705e-07, "seconds": 210.71}
```

**2026-12-17T06:47:35.801Z**

```
head -2 "$D/raw/multiplicity/complement.txt"
```

**2026-12-17T06:47:35.911Z**

```
{"E": -15.250688095198589, "residual": 9.993870738224463e-07, "rotation_error": 2.718773519101005e-19, "orthogonality": 6.627075550821063e-15, "commutator": 3.0558067735329467e-15}
```

**2026-12-17T06:47:58.603Z**

```
cat >$D/multiplicity/overlap.py <<'PY'
"""Upper bound on a hypothetical omitted eigenvector's starting overlap."""
```

**2026-12-17T06:49:14.309Z**

```
python3 $D/multiplicity/overlap.py $D/raw/multiplicity/complement.txt --prefix
```

**2026-12-17T06:49:14.530Z**

```
steps 69 threshold -15.250588095198711 complete False
terminal multiplier upper 0.000026524378230207926272864616177667690583144604473717648253374346823 row sum upper 0.10742814341174126176827621528473735716274759494755844708189460599
defect 0 start overlap <= 0.000026524643473990228352127344823829467260050435919763 two-direction Gaussian event bound 0.10083727073345949120323193196194586356561443442155
defect 1e-10 start overlap <= 0.000026524654216804569526253521651450995733786152194523 two-direction Gaussian event bound 0.10083735241420075099183620936726220480849598311351
defect 1e-8 start overlap <= 0.000026525717755424345764745027585982314633622063395713 two-direction Gaussian event bound 0.10084543897133998599463309277719447308989627802186
```

**2026-12-17T06:52:09.739Z**

```
tail -3 "$J/complement.txt"; python3 -I "$J/overlap.py"
```

**2026-12-17T06:52:09.827Z**

```
207 17.455792885954665 16.284686734877873 -15.117068597233628 1.0964220246072269e-05 263.422
208 17.82726136280742 16.4901733794419 -15.117068597240195 9.863197294136786e-06 264.643
{"seed": 36791, "E": -15.117068597240195, "residual": 9.863197294136786e-06, "iterations": 208, "leakage": 3.2650748424400966e-16, "startnorm": 5313.49352842422, "endnorm": 1.0000000000000144, "separation": 0.133619497958394, "seconds": 264.67}
steps 208 threshold -15.250588095198711 complete True
terminal multiplier upper 3.4811302704601942061651405528787003855236795280299538969263715244E-12 row sum upper 0.10759465580460852913942498163939316789870487722952165187685792033
```

**2026-12-17T06:52:57.601Z**

```
python3 -IB "$J/overlap.py"
```

**2026-12-17T06:52:57.765Z**

```
independent energy -15.117068597240191 residual 9.86319729414E-6
steps 208 threshold -15.250588095198711 complete True
terminal multiplier upper 3.4811302704601942061651405528787003855236795280299538969263715244E-12 row sum upper 0.10759465580460852913942498163939316789870487722952165187685792033
defect 0 start overlap <= 3.4811650817628988081072022042842291725275347648253E-12 two-direction Gaussian event bound 2.4658361396683941434273793725584572824474208789008E-15
defect 1e-10 start overlap <= 1.4240630662223751722049700368223545962398022487779E-11 two-direction Gaussian event bound 3.1850758394164788223311207516301196072116639133400E-14
defect 1e-8 start overlap <= 1.0794277231278481902023570185982159081595763070602E-9 two-direction Gaussian event bound 1.6720350265831002736814433889459029164296082863605E-10
defect 1e-6 start overlap <= 1.0759813696969029203823308884159745212787740476430E-7 two-direction Gaussian event bound 0.0000016593455521152603712259195215873357389441397144661
```
