# Math walkthrough

> **Scope note (2026-11-29).** `main` now implements only the WoDS paper. These
> documents were written for the wider solver and are kept as-is, so parts of
> them describe code that lives on the `extensions` branch:
>
> | Part | On `main`? |
> |---|---|
> | 1. The Walk on Stars estimator | yes, except the `f`/`h` terms it defers to part 2 |
> | 2. The source and wall-flux terms | no — branch only |
> | 3. Interface equations and cubic interpolation | the interface system, yes; cubic interpolation was reverted to the paper's piecewise-constant panels |
> | 4. Error bars from replicates | no — branch only |
> | 5. The gradient estimator and mirror balls | no — branch only |
> | 6. The disturbance split | no — branch only |
>
> `docs/paper-map.md` describes what `main` actually does.

Six short documents deriving the solver step by step. Each separates what is
derived, assumed, cited or only observed in tests, compares with the WoDS paper
(`wods.pdf` in the repo root), and lists open gaps and findings.

| Part | PDF |
|---|---|
| 1. The Walk on Stars estimator | [pdf/part1-walk-on-stars.pdf](pdf/part1-walk-on-stars.pdf) |
| 2. The source and wall-flux terms | [pdf/part2-source-and-flux.pdf](pdf/part2-source-and-flux.pdf) |
| 3. Interface equations and cubic interpolation | [pdf/part3-interfaces.pdf](pdf/part3-interfaces.pdf) |
| 4. Error bars from replicates | [pdf/part4-error-bars.pdf](pdf/part4-error-bars.pdf) |
| 5. The gradient estimator and mirror balls | [pdf/part5-gradients.pdf](pdf/part5-gradients.pdf) |
| 6. The disturbance split φ = U·x + ψ | [pdf/part6-disturbance.pdf](pdf/part6-disturbance.pdf) |

Rebuild with `./build.sh` (pdflatex and latexmk). The `flux_visibility`
example that part 2 refers to is on the `extensions` branch.
