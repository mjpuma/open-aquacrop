# AGENTS.md: guidance for AI coding agents

This repository is a clean-room implementation of the FAO-66 AquaCrop daily
crop-water productivity model. The equations are specified in
[`docs/FORMULATION.md`](docs/FORMULATION.md); `open_aquacrop/engine.py` is the
reference implementation and `index.html` holds a JavaScript port of the same
physics. Read both before changing either.

## Physical invariants (must never be broken)

1. **Daily soil-water mass-balance closure.** On every timestep $`t`$,

   ```math
   \Delta S_t = P_t + I_t - RO_t - DP_t - E_t - T_{r,t}
   ```

   must hold to within **`1e-6 mm`**, where $`S_t`$ is total profile storage,
   $`P`$ rainfall, $`I`$ irrigation, $`RO`$ runoff (curve-number plus
   infiltration-excess), $`DP`$ deep percolation from the bottom compartment,
   $`E`$ soil evaporation and $`T_r`$ crop transpiration. Every new water flux must
   enter this identity and the per-day `balance_error_mm` diagnostic.
2. **Compartment water-content bounds.** For every compartment $`l`$ and day $`t`$,

   ```math
   0.5\,\theta_{\mathrm{PWP}} \le \theta_{l,t} \le \theta_{\mathrm{SAT}}
   ```

   Transpiration may only extract water above $`\theta_{\mathrm{PWP}}`$; soil
   evaporation may dry the evaporating layer down to $`0.5\,\theta_{\mathrm{PWP}}`$
   (air-dry); drainage never pushes a compartment above $`\theta_{\mathrm{SAT}}`$.
3. **Stress coefficients** ($`K_{s,\mathrm{exp}}, K_{s,\mathrm{sto}}, K_{s,\mathrm{sen}}, K_{s,\mathrm{cold}}, K_{s,\mathrm{salt}}, K_{s,\mathrm{pol}}`$)
   lie in $`[0, 1]`$, and canopy cover satisfies $`0 \le CC_t \le CC_x`$.

## Rules

- `open_aquacrop/engine.py` must import **only the Python 3.9+ standard library**.
  No NumPy, pandas or other third-party packages in the core engine.
- Keep Python and JavaScript physics identical. Any change to an equation must be
  made in `engine.py`, in the `BEGIN OAC ENGINE` block of `index.html`, and in
  `docs/FORMULATION.md`, in the same commit. `tests/test_js_parity.py` checks the
  two implementations agree (it runs when Node.js is installed).
- Synthetic weather uses the `Mulberry32` generator so both languages produce
  identical forcing from the same seed. Do not replace it with `random`.
- Do not claim agreement with official FAO AquaCrop output unless a benchmark test
  against FAO `.OUT` files has been added and passes. The validation status is
  **alpha / unverified**.
- Keep the `fsc-shock-v1` output keys stable; add fields rather than renaming them.

## Verification command

```bash
python3 -m unittest discover -s tests -v
```

All tests must pass with zero failures and zero errors before committing.
