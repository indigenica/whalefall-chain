# Changelog

## 1.4.0 — 20 December 2026

Accompanies version 5 of the WHALEFALL preprint (`paper/zenodo_whale/main-v5.tex`), which adds a minimal dark layer
that does not need the Goldstone mass, without changing any result of version 4.1.

- U71 and U75: a stable scalar produced only by gravity on the chain's background, with the specification, code,
  result files (every computed mode in `results/u75/` and `results/u75b/`) and report of each test; U75 with its dated
  amendment 1 (second-order adiabatic vacuum and projection).
- Chain stage S4w (`chain/s4w_gravitatoria.py`): recomputes the two rows that bracket the crossing and writes
  `results/s4w_gravitatoria.json`; the contract lists both dark layers (`dark_layers`). `check_reproduction.py` compares
  that file at rtol 1e-4 (scipy versions move its modes by ~5e-6); every other file stays at 1e-6.
- U76 (9 December 2026): the layer with minimal coupling (ξ = 0) and with ξ = 1/12, with its specification, code,
  result files and report. Both close (3.84 and 3.64 m_χ); by the author's decision the layer's condition on ξ widens to
  [0, 1/6 + 0.02] in S4w and in the contract. The computed mass, at ξ = 1/6, does not change.
- The contract reads `results/u74/U74_RESULT.json` (the canonical vacuum of Q), which is exported alone.
- `paper_numbers_v5.py`; `make numbers` checks v5, v4.1 and v3, and `make paper` builds v5.
- v5.1 (13–20 December 2026): the preprint cites the Q sector, so U72 (Q orders from its linear seed and leaves persistent
  ℤ₂ contours), U73 (resolved string cores; ξ_H = 0.055 at birth) and U74 (the canonical vacuum of Q) are exported with
  their specifications, reports, result files and code (`audit/puente_mappa/` excluding the unused prototype `holonomia.py`,
  and `chain/u74_q_vacio.py`). The superseded `results/u70/_superseded/` folder is removed from the export, and the preprint
  adds a chain roadmap table, the mode equation of the minimal dark layer, cleaner figure labels and visible arXiv/DOI links
  in the bibliography.

## 1.3.0 — 26 November 2026 (recorded on 8 December 2026)

Accompanies version 4.1 of the preprint (`main-v4.tex`; doi:10.5281/zenodo.24560035): U66–U68, U67c and U70 with their
codes, preregistrations, reports and networks, and the exploratory count of the symmetries that would protect m_G
(`chain/explora_uv_mg_modelo.py`).

## 1.2.0 — November 2026 (unreleased)

Accompanies version 4 of the WHALEFALL preprint (`paper/zenodo_whale/main-v4.tex`), which adds a second realisation of
the birth with Einstein gravity and a cuscuton and narrows the wording of several statements, without changing any
result of version 3.

- U57–U65: the cuscuton birth (background, inflation, linear scalars, anisotropy, curvature and imprint, Bogoliubov
  coefficients, the CMB against Planck 2018, cubic order, tensors and vectors), with the specification, code, result
  file and report of each test; `chain/explora_cuscuton.py`, the background integrator they import; the reference
  result of the exploratory run C1 (`data/explorador/cuscuton_c1/`) and the Planck 2018 TT spectrum
  (`data/planck2018/`). The intermediate rows of the long runs are not exported.
- `paper_numbers_v4.py` and `figures/make_figures_v4.py` (fig_cuscuton); `make numbers` checks v4 and v3, and
  `make paper` builds v4. Version 3 (`main-v3.tex`) stays.

## 1.1.0 — 26 October 2026

Accompanies version 3 of the WHALEFALL preprint (`paper/zenodo_whale/main-v3.tex`), which adds the coherence of the birth.

- U27: coherence of the direct (non-eternal) children with the pole plateau, in the dust model of the parent, with the
  original code of that model (`components/c45j_ltb/`).
- U28: the parent evolved through its bounce with dust and an inhomogeneous inflaton (`chain/u28_comoving.py`,
  `chain/u28_c45k.py`), with its validation gates and the 780 runs (`results/u28_runs/`); the double-null code its
  equations come from is in `components/c45b_dn/`.
- The contract's link 2 (D11) carries the verdicts of U27 and U28.
- Version 2 of the preprint (`main-v2.tex`, `paper_numbers_v2.py`) is no longer exported; it stays in 1.0.0 and on Zenodo.

## 1.0.0 — 25 October 2026

Initial public release, accompanying version 2 of the WHALEFALL preprint (`paper/zenodo_whale/main-v2.tex`).

- Chain S1–S6 and its contract, with the pole plateau (default) and the ten-level hierarchy of version 1.
- String–wall collapse on the lattice (U19–U19d) with every network; summaries of the emission tests (U2–U25).
- CLASS and Lyman-α pipelines, and the full-likelihood harness (U15b–U15d) with its summaries.
- Preregistered specification and report of each test.
- Scripts that recompute every result number of the preprint and its figures from the stored results.
