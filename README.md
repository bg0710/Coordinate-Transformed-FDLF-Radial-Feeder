# Coordinate-Transformed Fast Decoupled Load Flow for an 11 kV Radial Feeder

The coordinate-transformed fast decoupled load flow (FDLF) of Ochi et al. (2013) is applied to a published 28-bus, 11 kV radial distribution feeder whose mean R/X is 2.09 (Gupta & Brar, 2010). Everything is in MATLAB.

| Stage | Question | Result |
|---|---|---|
| 1 | Does standard FDLF work on this feeder? | **No.** The mismatch grows every iteration, and the solve stops at iteration 6 with an invalid voltage update. |
| 2 | Does the coordinate transformation fix it? | **Yes.** It converges in 9 iterations with φ = −90°. |
| 3 | Is the answer right? | Newton–Raphson (4 iterations) and backward/forward sweep (10) give the same voltages to about 3×10⁻⁹ p.u. |
| 4 | Where does it work? | For any R/X tested (0.2–4.2), for φ between −110° and −35°, and up to 3.25× load. |

- **Project page:** https://bg0710.github.io/projects/ct-fdlf.html
- **Technical report:** [`docs/CT_FDLF_Technical_Report.pdf`](docs/CT_FDLF_Technical_Report.pdf)

> Stages 1–2 were group coursework (Analysis of Smart Electric Grid Systems, NIT Warangal) with Eslavath Mahesh and Golkonda Sai Siddu. I led the work and wrote the MATLAB implementation. Stages 3–4 (the NR and BFS solvers and the sensitivity studies) are my own additions.

## Key results

| Method | Iterations | V<sub>min</sub> (p.u.) | P loss (kW) | Q loss (kVAr) | max \|ΔV\| vs NR |
|---|---|---|---|---|---|
| Standard FDLF | 6, diverged | — | — | — | — |
| **Coordinate-transformed FDLF (φ = −90°)** | **9** | **0.912459 (bus 25)** | **68.8282** | **46.0578** | 3.6×10⁻⁹ |
| Newton–Raphson | 4 | 0.912459 | 68.8282 | 46.0578 | reference |
| Backward/forward sweep | 10 | 0.912459 | 68.8282 | 46.0578 | 3.3×10⁻⁹ |

Settings: 100 MVA / 11 kV base (Z<sub>base</sub> = 1.21 Ω), flat start, tolerance 10⁻¹⁰ p.u.

## Repository structure

```
matlab/
  run_study.m          runs all four stages, prints tables, saves figures
  feeder28.m           feeder data -> Ybus, specified injections (load and R scaling)
  lf_fdlf.m            standard and coordinate-transformed FDLF
  lf_nr.m              Newton–Raphson (polar), reference solution
  lf_bfs.m             backward/forward sweep for radial feeders
  feeder_losses.m      series losses from bus voltages (physical branch data)
  standard_FDLF.m      original standalone scripts (Stages 1–2)
  transformed_FDLF.m
figures/               all result figures
docs/                  technical report (PDF) and LaTeX source
```

## How to run

Open MATLAB in `matlab/` and run `run_study`. It needs R2020a or later, for `exportgraphics`. Figures are written to `matlab/figures/`. The two standalone scripts also run on their own and print the full iteration history and bus voltages.

## Method in brief

**Standard FDLF:**

B′Δθ = ΔP/|V| and B″Δ|V| = ΔQ/|V|, with B′ = B″ = −Im(Y<sub>bus</sub>) reduced to the PQ buses.

**Coordinate-transformed FDLF** (Ochi et al.):

- γ<sub>i</sub> = φ − ∠Y<sub>ii</sub>
- each PQ row of Y<sub>bus</sub> is rotated: Y′<sub>ij</sub> = e<sup>jγ<sub>i</sub></sup>Y<sub>ij</sub>
- the specified power is rotated: S′<sub>i</sub> = S<sub>i</sub>e<sup>−jγ<sub>i</sub></sup>
- B′<sub>ij</sub> = −B′<sub>ij,rot</sub> − 0.4G′<sub>ij</sub> − 0.3G′<sub>ij</sub>²/B′<sub>ij,rot</sub>, with B′<sub>ii</sub> = −Σ<sub>j≠i</sub>B′<sub>ij</sub>
- B″ = G′ − B′<sub>rot</sub>

## Sensitivity studies (Stage 4)

- **R/X sweep:** standard FDLF needs 13, 24, 51 and 315 iterations at mean R/X 0.21, 0.42, 0.63 and 0.84, and diverges from 0.94 upwards. The transformed method needs 8–12 iterations throughout.
- **φ sweep:** the method converges for φ ∈ [−110°, −35°] (and +180°), with the minimum of 9 iterations at −90°. Elsewhere it diverges.
- **Load sweep:** it converges up to 3.25× load (V<sub>min</sub> 0.58 p.u.). At 3.5× no method converges, Newton–Raphson included, because the feeder's loadability limit has been passed.

## References

1. T. Ochi, D. Yamashita, K. Koyanagi and R. Yokoyama, "The development and the application of fast decoupled load flow method for distribution systems with high R/X ratio lines," *IEEE PES ISGT*, 2013.
2. S. Gupta and G. S. Brar, "An efficient GA method for optimal capacitor placement in radial distribution system," *Acta Electrotechnica*, 51(4), pp. 243–247, 2010. (Feeder data, Appendix A.)

## Author

**Bhargab Gogoi**, M.Tech Smart Electric Grid, NIT Warangal · [Portfolio](https://bg0710.github.io) · [LinkedIn](https://www.linkedin.com/in/bg07/)

MIT License.
