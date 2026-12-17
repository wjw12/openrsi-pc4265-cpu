# Selected tool calls, CPU addendum to #1972

Excerpts in UTC on 17 December 2026 from the Codex session. The published issue, verification report and source were fetched read-only. J is the addendum folder, F is private scratch, and D is the research unit. Async commands can have later completion timestamps. Wrappers, identifiers, private context, long outputs and unrelated tasks are omitted. The original submission has its own separate record.

**2026-12-17T06:18:02.000Z**

```
base=https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues/1972; curl -fsSL "$base" >"$D/raw/followup/issue.json"; curl -fsSL "$base/comments" >"$D/raw/followup/comments.json"
```

**2026-12-17T06:18:07.547Z**

```
curl -fsSL https://openrsi.foundation/openrsi-physics/data/commons_contributions.json -o $F/contributions.json
```

**2026-12-17T06:18:28.039Z**

```
curl -fsSL 'https://codeload.github.com/wjw12/openrsi-pc4265/tar.gz/7c7783091eed10d4ef0d29114662b60e93476254' -o $F/pinned.tgz
```

**2026-12-17T06:19:03.376Z**

```
cat >$D/followup/README.md <<'EOF'
# CPU replay for [PC-4265, #1972](https://github.com/OpenRSI-Foundation/physics-commons/issues/1972)

## Registered checks
```

**2026-12-17T06:19:10.098Z**

```
$J/first.py $F/base > $F/first.txt
```

**2026-12-17T06:21:21.951Z**

```
cat >$D/followup/cpu.py <<'PY'
"""Nine-hole replay with the NumPy/SciPy/Numba modules from accepted #1972."""
```

**2026-12-17T06:21:54.558Z**

```
cat >$D/followup/check.py <<'PY'
"""CPU controls for the complex action, inversion and bond conventions."""
```

**2026-12-17T06:22:00.490Z**

```
$J/check.py $F/base > $F/check.jsonl
```

**2026-12-17T06:25:18.293Z**

```
tail -3 $D/raw/followup/first.txt; head -3 $D/raw/followup/check.jsonl
```

**2026-12-17T06:25:18.372Z**

```
194 17.7546505845684 16.41751354728593 -15.250688095198665 1.0871386398669243e-06 289.81
195 17.75983309549916 16.4087316096939 -15.250688095198726 9.89972674535644e-07 291.161
{"energy": -15.250688095198726, "residual": 9.89972674535644e-07, "iterations": 195}
{"inversion_and_source_error": 0.0, "east_part_norms": [3.9597979746446663, 3.9597979746446663]}
{"k": "G", "h": 0.0, "embedding_error": 0.0}
{"k": "G", "eta": -1, "rank": 30, "inversion_error": 1.1102230246251565e-16, "energy_error": 8.881784197001252e-16, "residual": 9.587248494991093e-14}
```

**2026-12-17T06:25:24.534Z**

```
python3 -I $D/followup/recheck.py
```

**2026-12-17T06:25:28.512Z**

```
5 -6.753915037036328 5.188677527078E+0
20 -14.470146534756566 1.260134772318E+0
50 -15.135977457900493 3.284498406265E-1
100 -15.250650600222255 1.102918005307E-2
195 -15.250688095198729 9.899726745356E-7
Tridiagonal arithmetic passed. No spectral completeness certificate.
```

**2026-12-17T06:26:53.856Z**

```
$J/cpu.py $F/base parity .5 G --eta -1 --seed 97531 > $F/odd.txt
```

**2026-12-17T06:31:40.671Z**

```
python3 -I $J/recheck.py $J/gamma_half_odd.txt; tail -3 $J/gamma_half_odd.txt
```

**2026-12-17T06:31:43.337Z**

```
1 10.410453654893828 8.367366188038E+0
5 -6.749371893476081 5.192170485316E+0
20 -14.437092451702798 1.279902449485E+0
50 -15.245238346258793 1.142302280666E-1
100 -15.250687358686654 1.703672399155E-3
169 -15.250688095198805 9.993870049577E-7
Tridiagonal arithmetic passed. No spectral completeness certificate.
168 17.456275548806897 16.168322210075896 -15.250688095198731 1.150523191829193e-06 246.437
169 17.418325477439105 16.142957920127262 -15.250688095198802 9.993870049576705e-07 247.545
{"energy": -15.250688095198802, "residual": 9.993870049576705e-07, "iterations": 169, "reference": -15.25068809519891, "difference": 1.0835776720341528e-13}
```
