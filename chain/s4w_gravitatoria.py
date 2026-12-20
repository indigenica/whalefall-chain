"""S4w · the W-grav dark layer (ESPEC_U75 §5, after W_GRAV_CAPA_CONDICIONADA with amendment 1).

A stable real scalar with xi = 1/6 whose only source is gravity, on the chain's background.  Re-computes, with the U75b integrator
(chain/u75b_proyeccion.py: second-order adiabatic vacuum and projection, start at k/aH = 800), the two rows that bracket the
crossing at delta = 0 for the plateau of this run, interpolates m* (Omega h^2 = 0.12, T_eff from the comoving entropy as in U71b)
and checks the rows against the archived results/u75b_proyeccion.json.  Pole: 3.1 and 3.4 m_chi; sum: 2.8 and 3.1 m_chi.

The conditions of the layer (INFORME_U75, enmienda 1) travel with it: valid only with the pole plateau (the sum gives m* 35 % lower,
MESETA_SENSIBLE) and with xi chosen in [0, 1/6 + 0.02]: the layer closes throughout and xi sets m* between 3.2 and 3.8 m_chi
(U75b, XI_MODERADO, and U76, XI0_CIERRA_FUERA_DE_BANDA; the window was widened from [1/6 - 0.05, 1/6 + 0.02] by the author's decision of
9 Dec 2026, see the note in INFORME_U76).  The computed m* stays the one at xi = 1/6.  ~1 min with 4 processes (pole), ~2 min (sum)."""
import json, math, os, time
from multiprocessing import Pool
import numpy as np
from ucommon import ROOT, PLATEAU, save, provenance
import u75_wgrav_capa as M
import u75b_proyeccion as B
import u71b_entropia as E

BRACKET = dict(pole=[3.1, 3.4], sum=[2.8, 3.1])
CONDITIONS = dict(plateau="pole", xi_window=[0.0, 1 / 6 + 0.02],
                  assumed=["estabilidad por una paridad Z2 gauge", "ningún acoplo no gravitatorio (ni con χ, ni con el portal, ni con el Modelo Estándar)"],
                  chosen=["especie escalar real", "ξ en [0, 1/6 + 0.02]: la capa cierra en todo el intervalo y ξ fija m* entre 3.2 y 3.8 m_χ (U75b, U76); m* se calcula en ξ = 1/6"])


def _setup(plateau):
    """Fill M.PLAT for the pole (always: it sets the band) and, if asked, the sum.  Also the Pool initializer: with `spawn`
    (Windows, macOS) the workers import u75_wgrav_capa with an empty PLAT and do not inherit the parent's."""
    s2p, parp, x0p = M.setup_pole()
    M.PLAT["pole"] = dict(par=parp, after=M.U71_AFTER, x0=x0p, s2=s2p)
    if plateau == "sum":
        s2s, pars, x0s = M.setup_sum()
        M.PLAT["sum"] = dict(par=pars, after=M.U71_AFTER * parp["m_chi"] / pars["m_chi"], x0=x0s, s2=s2s)


def main(procs=None):
    t0 = time.time(); procs = procs or min(4, os.cpu_count() or 1)
    _setup(PLATEAU); parp = M.PLAT["pole"]["par"]
    p = M.PLAT[PLATEAU]; M.bg(PLATEAU, "main")
    teff = E.t_eff_chain(p["s2"]); mc = p["par"]["m_chi"] * M.MPL
    tasks = [t for m in BRACKET[PLATEAU] for t in M.row_tasks(PLATEAU, 0.0, m, ratio=B.RATIO)]
    with Pool(procs, initializer=_setup, initargs=(PLATEAU,)) as pool:
        res = {tuple(t): b2 for t, b2, _ in pool.map(B.mode, tasks, chunksize=1)}
    rows = []
    for m in BRACKET[PLATEAU]:
        b2 = np.array([res[tuple(t)] for t in M.row_tasks(PLATEAU, 0.0, m, ratio=B.RATIO)])
        nr = M.n_over_rho(M.bg(PLATEAU, "main"), m, b2, 32, 0.02, 4., p["par"]["m_chi"])
        rows.append(dict(m_over_mchi=m, m_GeV=m * mc, n_over_rho=nr, omega_h2=M.W.OMEGA_H2_PER_GEV_Y * m * mc * (nr / M.MPL * 0.75 * teff)))
    c = M.crossing(np.array([r["m_GeV"] for r in rows]), np.array([r["omega_h2"] for r in rows]), mc)
    arch = json.loads((ROOT / "results" / "u75b_proyeccion.json").read_text())
    arch_rows = {r["m_over_mchi"]: r for r in (arch["A"]["0.0"]["rows"] if PLATEAU == "pole" else arch["B"]["rows"])}
    rep = max(abs(r["n_over_rho"] / arch_rows[r["m_over_mchi"]]["n_over_rho"] - 1) for r in rows)
    lo, hi = M.BAND[0] * parp["m_chi"] * M.MPL, M.BAND[1] * parp["m_chi"] * M.MPL
    in_band = bool(c and lo <= c["m_star_GeV"] <= hi)
    status = ("CAPA_CONDICIONADA" if PLATEAU == "pole" and in_band else
              "FUERA_DE_BANDA (MESETA_SENSIBLE: la capa vale solo con el polo)" if c and PLATEAU != "pole" else
              "FUERA_DE_BANDA (con el polo: m* fuera de la banda de U75)" if c else "SIN_CRUCE")
    out = dict(stage="S4w_gravitational_layer", plateau=PLATEAU, provenance=provenance(), espec="docs/preregistros/ESPEC_U75.md (enmienda 1)",
               verdict_U75b=arch["verdict_U75b"], T_eff_GeV=teff, m_chi_GeV=mc, rows=rows,
               m_star_GeV=c["m_star_GeV"] if c else None, m_star_over_mchi=c["m_star_over_mchi"] if c else None,
               dlnOmega_dlnm=c["dlnOmega_dlnm"] if c else None, band_pole_GeV=[lo, hi], in_band=in_band,
               reproduce_u75b_max_rel=rep, reproduce_status="PASS" if rep < 1e-4 else "FAIL", status=status, conditions=CONDITIONS,
               runtime_s=time.time() - t0)
    if out["reproduce_status"] == "FAIL": out["status"] = "FAIL"
    save("s4w_gravitatoria.json", out)
    print("S4w:", status, f"m* = {out['m_star_GeV']:.4e} GeV" if c else "", f"reproduce {rep:.1e}")


if __name__ == "__main__":
    main()
