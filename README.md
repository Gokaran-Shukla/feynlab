# feynlab — a Feynman-diagram laboratory

📘 **Complete manual (PDF):** [docs/feynlab_manual.pdf](docs/feynlab_manual.pdf) — documentation, tutorials and quizzes in one file.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24334635.svg)](https://doi.org/10.5281/zenodo.24334635)

Companion software to R. D. Mattuck, *A Guide to Feynman Diagrams in the Many-Body Problem* (2nd ed.),
extended to research-level tools for correlated electrons and Hall transport.

**Status v1.3.0** — every check in `benchmarks/RESULTS.md` (102 core rows), `benchmarks/RESULTS_v1.md` (54 rows), `benchmarks/RESULTS_v11.md` (43 rows, 43/43 pass) , `benchmarks/qe_csc/RESULTS.md` (first-principles CSC) and the v1.3 benchmark folders (`lambda_dga`, `cthyb_5orb`, `vertex_cthyb`, `finite_range_kubo`, `ctint_sign`) compares against an exact result, an independent solver or a published formula (PRL, PRB, RMP, EPL, Phys. Rep.).

📑 **Slides:** [`docs/slides/feynlab_slides.pdf`](docs/slides/feynlab_slides.pdf) — a 56-page Beamer deck covering every module, equation (colour-coded by physical quantity), benchmark and limitation.

## What it does

| capability | method | validated against |
|---|---|---|
| Diagram enumeration & analysis | bijection representation; connected / proper / skeleton / tadpole / loops / sign / topology / drawing | Mohr (2, 10, 74, 706); Molinari PRB 71, 113102 (loop-resolved) |
| Diagrammatic Monte Carlo (bare series) | MC over internal imaginary times, Feynman rules (−U)ⁿ(−1)^F∏G₀ | Hubbard atom (orders 3, 4 cancel); ED |
| **Polaron DiagMC** (v0.2) | Prokof'ev–Svistunov all-order sampling of G(p=0,τ); Feynman variational energy | Hahn et al. PRB 97, 134305 (2018); Feynman 1955 |
| **Bold-line / skeleton series** (v0.2) | skeleton diagrams with dressed G, self-consistent bold scheme | Kozik, Ferrero, Georges PRL 114, 156402 (2015) |
| CT-INT quantum Monte Carlo | determinant (all-diagrams-per-order) sampling, Rubtsov/Gull | exact diagonalization, sign = 1 |
| Self-energy, **weak** | Hartree–Fock, 2nd order (impurity & 2D lattice), RPA/FLEX spin+charge fluctuations, GF2 | Yamada–Yosida; exact tail moment |
| Self-energy, **moderate** | DMFT + IPT (Mott hysteresis); **T = 0 Lanczos ED-DMFT** (5–9 bath sites; U_c2 = 2.955D, U_c1 = 2.375D); any lattice (`LatticeDMFT`); MaxEnt | U_c1, U_c2 consensus (Bulla PRL 1999; Karski et al. PRB 2005) |
| Self-energy, **strong** | Hubbard-I, atomic limit, DMFT + CT-INT | atomic limit; IPT at weak U |
| Electron gas | Lindhard (iω & real ω), plasmons, RPA ring-sum correlation energy, Friedel | Mattuck Ex. 13.6 (3/5); Gell-Mann–Brueckner |
| Superconductivity | BCS gap equation, T_c | 1.764, 1.134 |
| **Hall transport** (charge, spin, orbital, orbital-quadrupole) | Berry / operator curvature; Kubo–Středa NCA (Born Σ + ladder + V₁³ skew vertex); **crossed X/Ψ diagrams** (v0.2); Boltzmann (side jump, anomalous distribution, skew) | Sinitsyn et al. PRB 75, 045315 (all 6 mechanism terms, ≤1e-5); Ado et al. EPL 111, 37004 (X, Ψ, full σ_xy); Inoue–Bauer–Molenkamp; QWZ/Haldane Chern; Rashba e/8π |
| Models | massive Dirac (+tilt, +quadratic mass), Rashba(+exchange), QWZ, Haldane, p-orbital square lattice with SOC/orbital Rashba/exchange, **Wannier90 hr.dat (2D and 3D)** | — |

### New in v1.3 (every v1.2 limitation addressed)
| capability | module | validated against |
|---|---|---|
| **Cluster CT-INT sign management**: pooled jackknife under the sign, δ optimisation, cost model ⟨s⟩ = e^{−βN_cΔf} | `qmc.ctint_cluster` | 2×2 plaquette sign scan; jackknife ≈ run-to-run spread |
| **Finite-range disorder in Kubo–Středa** (k-dependent SCBA + ladder via FFT convolution, GMRES) | `transport.finite_range.FiniteRangeHall` | δ limit = DisorderedHall 1e-9; σ_xx vs Boltzmann ≤ 0.4%; extrinsic AHE vs semiclassical ≤ 0.6% |
| **Vertex for continuous baths**: G2 from segment CT-HYB (removal estimator) → F, Γ, λ-DΓA | `CTHYBSolver.solve(g2=...)` | vs ED at the statistical level; Schwinger–Dyson 1–2%; box-32 λ-DΓA |
| **5-orbital full-Kanamori CT-HYB** (sector-blocked, bound-screened, lazy trace, optional truncation) | `qmc.cthyb_sector.SectorCTHYB` | trace = dense to 1e-10; vs exact ED (2²⁰ states) ⟨S_z²⟩ 0.2%; 15× faster at 3 orbitals |
| **λ-corrected ladder DΓA** (Moriya λ_m, triangular vertices, bubble tail, exact or box sum rule) | `vertex.lambda_dga` | λ = 0 → plain ladder 4e-15; sum rule exact; Mermin–Wagner below T_N^DMFT; TPSC within 25% at U = 4t |

### New in v1.2 (first-principles charge self-consistency)
| capability | module | validated against |
|---|---|---|
| **Fully charge self-consistent DFT+DMFT with Quantum ESPRESSO + Wannier90** (QE ≥ 7.0 DMFT hook, ΔN(k) HDF5 archive) | `dft.qe_csc.QEDMFT`, `feynlab qe-csc` | U = 0: ΔN ≤ 1.5e-7, QE energy unchanged to 1e-8 Ry; SrVO₃ CSC run |
| **Multi-orbital Lanczos ED** (9+ sites, finite T) as DFT+DMFT solver | `qmc.multiorbital_lanczos`, `DFTDMFT(solver='lanczos')` | full ED 7e-12; CT-HYB Z within 1% |
| Bug fix: ED bath levels in `DFTDMFT` were shifted by −μ twice | `dmft.dftdmft` | regression test |

### New in v1.1 (every v1.0 limitation closed)
| capability | module | validated against |
|---|---|---|
| **Matrix CT-HYB** (full Kanamori: spin flip, pair hopping) | `qmc.cthyb_matrix` | 2-orbital ED within 1σ |
| **Cluster CT-INT**; exact DCA | `qmc.ctint_cluster`, `DCA2D(solver='ctint')` | dimer+bath ED; N_c = 1 = DMFT |
| **Charge self-consistent DFT+DMFT** (Wannier level), N(k) export, CT-HYB solver | `dmft.dftdmft` | Hartree mean field 6e-6 |
| **Two-particle vertex from ED**, Schwinger–Dyson, DMFT χ(q), **ladder DΓA**, **TPSC** | `vertex` | Wick 1e-15; EOM 0.05%; χ_m(0) = dm/dh 0.04% |
| **SAC** and **Nevanlinna + Hardy** continuation | `continuation` | L1 0.075 / 0.04–0.06 |
| **Polaron m\*** (momentum-fluctuation estimator); **Holstein/SSH** (variational ED) | `qmc.polaron`, `qmc.lattice_polaron` | 1.0340 vs 1.0343; −2.46968472393287 |
| **Gaussian skew from w⁽⁴ᵃ⁾**, **finite-range impurities** | `transport.boltzmann` | Sinitsyn 1e-6; Bessel formula 1e-10 |
| **Crossed X/Ψ for any 2D/3D Wannier lattice** | `transport.crossed.LatticeCrossed` | oblique cell, 3D stacking |
| **MPI / process-parallel chains** | `utils.parallel` | identical across backends |

### New in v1.0 (all ROADMAP items)
| capability | module | validated against |
|---|---|---|
| **CT-HYB** (segment picture) | `qmc.cthyb`, `BetheDMFT.solve('cthyb')` | ED: n, ⟨n↑n↓⟩, Σ(iω₀) at U = 3, 4 |
| **Kanamori multi-orbital** atom, Hubbard-I, sparse ED | `qmc.multiorbital` | multiplets U−3J, U+J, t₂g³ 3U−9J (Georges et al. 2013) |
| **DFT+DMFT** from Wannier90 (FLL / AMF / occupation dc) | `dmft.dftdmft` | U = 0 limit; Mott insulator |
| **DCA** (2×2 clusters) | `dmft.dca` | N_c = 1 ≡ DMFT to 6e-6; antinodal suppression |
| **Two-particle**: bubble, RPA χ_s, χ_c | `twoparticle` | compressibility sum rule 1e-8 |
| **NRG** (Wilson chain), Kondo thermodynamics | `qmc.nrg` | resonant level; ln 2 plateau; Haldane slope −0.993 |
| **Nevanlinna** and **stochastic** continuation | `continuation` | exact interpolation; sum rules (Fei, Yeh, Gull 2021) |
| **Connected-determinant DiagMC** | `qmc.cdet` | Hubbard atom (exact), Anderson vs ED |
| **Resummation** (Domb–Sykes, Padé, conformal), misleading-convergence check | `diagrams.resum` | exact series |
| **Polaron Z and m\*** | `qmc.polaron` | 1 − α/2; 1 + α/6 + 0.0236α² |
| **Matrix impurities and T-matrix** | `transport.kubo_streda` | Born + skew (Sinitsyn 2007) |
| **Lattice crossed X/Ψ** (BZ FFT) | `transport.crossed` | k·p continuum limit |
| **Modern orbital moment**, orbital magnetisation, **Berry-curvature dipole**, **Edelstein/SOT**, **finite-T Kubo–Bastin** | `transport.response` | Xiao–Yao–Niu 2007; Sodemann–Fu 2015; Edelstein 1990 |
| **3D Wannier** AHC/SHC/OHC with adaptive k refinement | `transport.wannier3d` | quantised Chern stacks (Halperin 1987) |
| Γ-method / jackknife, Anderson/Broyden mixing, HDF5 checkpoints, TOML CLI, CuPy backend, units, weekly CI, CITATION.cff | `utils`, `cli` | AR(1) τ_int; same fixed point |

## Quick start
```bash
pip install -e .
pytest -q tests
python benchmarks/run_benchmarks.py          # core suite
python benchmarks/run_v1_benchmarks.py       # v1.0 modules (~10 min)
python benchmarks/run_v11_benchmarks.py      # v1.1 closures (~1 h)
feynlab bench --suite all                    # both, via the CLI
feynlab hall --model dirac                   # AHE mechanisms from the command line
open quizzes/quiz.html                        # 38 quizzes, 202 questions
open docs/slides/feynlab_slides.pdf           # presentation
```

```python
from feynlab.transport.models import MassiveDirac
from feynlab.transport.mechanisms import anomalous_hall_mechanisms
print(anomalous_hall_mechanisms(MassiveDirac(1.0, 0.5), mu=1.0, band=1, V1_over_V0=0.3))
```

## Documentation
* `docs/software_tutorials/01…16` — using the package (09–14: v1.0 modules, 15–16: v1.1)
* `docs/slides/feynlab_slides.pdf` — presentation slides (source `feynlab_slides.tex`, figures via `make_figures.py`)
* `docs/book_tutorials/ch00…ch19, appendices` — one tutorial per chapter of Mattuck: goals, key ideas, guide to the book's exercises, feynlab hands-on, self-check
* `quizzes/quiz.html` (interactive), `quizzes/QUIZZES.md` (printable with answer keys), `quizzes/quizzes.json`

## Roadmap
`docs/ROADMAP.md` lists the 22 roadmap items with their v1.0 status (all implemented; partial items are marked) and the next steps.

## Known limitations
All v1.0 limitations are addressed in v1.1 (`docs/software_tutorials/07_benchmarks_and_limitations.md`). What remains:
ab-initio CSC needs an external DFT code (an N(k) export is provided); the vertex for continuous baths comes from CT-HYB (v1.3; single orbital);
ladder DΓA now has the λ_m correction (v1.3; λ_dm is not implemented); 5-orbital CT-HYB via `SectorCTHYB` (v1.3; no tree caching, G estimator noisy at low order); the cluster CT-INT
sign problem is measured, optimised and priced, but not removable (NP-hard); finite-range disorder in Kubo–Středa covers the Gaussian (NCA) diagrams (v1.3).

## Citing feynlab

If feynlab helps your work, please cite the software, together with the original papers of the methods you use (listed in each module docstring):

> G. Shukla, *feynlab: a Feynman-diagram laboratory for many-body physics and Hall transport*, version 1.3.0 (2026). Zenodo. https://doi.org/10.5281/zenodo.24334635

```bibtex
@software{shukla_feynlab_2026,
  author    = {Shukla, Gokaran},
  title     = {feynlab: a Feynman-diagram laboratory for many-body physics and Hall transport},
  version   = {1.3.0},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24334635},
  url       = {https://github.com/Gokaran-Shukla/feynlab}
}
```

GitHub's **"Cite this repository"** button (from `CITATION.cff`) gives the same reference in APA and BibTeX.

## Author

**Gokaran Shukla** — computational condensed matter physicist

[GitHub](https://github.com/Gokaran-Shukla) · [Website](https://gokaran-shukla.github.io) · [Google Scholar](https://scholar.google.com/citations?user=ChR9ktYAAAAJ) · [ORCID](https://orcid.org/0000-0001-9332-3332)
