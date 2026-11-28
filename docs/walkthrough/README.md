# Math walkthrough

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

Rebuild with `./build.sh` (pdflatex and latexmk). The evidence for finding F1
(part 2) is reproduced by
`cargo run --release -p wods-mc --example flux_visibility`.
