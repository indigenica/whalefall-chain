"""U71b (enmienda del 2026-12-08 en docs/preregistros/ESPEC_U71.md): la conversión de U71 a abundancia, corregida.

U71 usó Y = (n/rho_chi)(3/4) T_rh con el T_rh de s2_pole, que es la temperatura en el punto donde se detiene la integración
térmica de la cadena (rho_chi/rho_r = 1e-10), no la del recalentamiento.  Con un número comóvil congelado antes del
recalentamiento,

    Y = (n/rho_chi) rho_chi,i (a_i/a_f)^3 / s_f = (n/rho_chi)(3/4) T_eff,   T_eff = T_f rho_chi,i (a_i/a_f)^3 / rho_r,f.

T_eff se obtiene por dos vías: (a) la historia térmica de la cadena (thermal_history de s2_pole) y (b) un integrador
independiente en tiempo cósmico, con variables comóviles.  Las filas de results/u71_wgrav.json (n/rho_chi de los modos) no
se recalculan: Omega h^2 es lineal en T.  Las filas marcadas por los controles de U71 siguen sin contar.

    python3 -B chain/u71b_entropia.py   ->  results/u71b_entropia.json   (~1 min, sobre todo s2_pole)"""
import json, math
import numpy as np
from scipy.integrate import solve_ivp
from ucommon import ROOT, save
import u22_pole as U

MPL = 2.435e18                    # el mismo que chain/u71_wgrav.py
G_STAR = 106.75
M_STAR_GRAVITAS = 2.8436667812064464
LABELS = (("central", 1.), ("Teff/3", 1 / 3), ("3Teff", 3.))


def t_of_rho(rho_gev4): return (30 * rho_gev4 / (math.pi ** 2 * G_STAR)) ** 0.25


def t_eff_chain(s2):
    th = s2["thermal_history"]
    rho0 = s2["rho_end"] * MPL ** 4
    return th["T_final_GeV"] * rho0 * math.exp(-3 * th["N_final"]) / (th["rho_rad_final"] * MPL ** 4)


def t_eff_independent(rho0_gev4, gamma_gev, gamma_t_max=60.0, stop_ratio=None):
    """X = rho_chi a^3 = rho0 e^{-Gamma t} (analítico), R = rho_r a^4; se integra (ln a, ln R) en u = ln t."""
    def state(t, y):
        a = math.exp(y[0]); x = rho0_gev4 * math.exp(-gamma_gev * t); r = math.exp(y[1])
        return a, x, r

    def rhs(u, y):
        t = math.exp(u); a, x, r = state(t, y)
        h = math.sqrt((x / a ** 3 + r / a ** 4) / 3) / MPL
        return [t * h, t * gamma_gev * x * a / r]

    events = None
    if stop_ratio is not None:
        def stop(u, y):
            a, x, r = state(math.exp(u), y); return math.log(x * a / r) - math.log(stop_ratio)
        stop.terminal = True; stop.direction = -1; events = stop
    t0 = 1e-3 * MPL / math.sqrt(rho0_gev4 / 3)
    sol = solve_ivp(rhs, (math.log(t0), math.log(gamma_t_max / gamma_gev)), [0.0, math.log(rho0_gev4 * 1e-30)],
                    method="LSODA", rtol=1e-11, atol=1e-13, events=events)
    a, x, r = state(math.exp(sol.t[-1]), sol.y[:, -1])
    rho_r = r / a ** 4; tf = t_of_rho(rho_r)
    return dict(T_eff_GeV=tf * rho0_gev4 / a ** 3 / rho_r, T_final_GeV=tf, Gamma_t=gamma_gev * math.exp(sol.t[-1]))


def crossing(rows, marked, key, m_chi_gev):
    good = [r for r in rows if r["m_over_mchi"] not in marked]
    ms = np.array([r["m_GeV"] for r in good]); lo = np.log([r[key] for r in good]) - math.log(0.12)
    for i in range(len(ms) - 1):
        if lo[i] * lo[i + 1] <= 0:
            f = lo[i] / (lo[i] - lo[i + 1]); lm = math.log(ms[i]) + f * (math.log(ms[i + 1]) - math.log(ms[i]))
            return dict(m_star_GeV=math.exp(lm), m_star_over_mchi=math.exp(lm) / m_chi_gev,
                        dlnOmega_dlnm=float((lo[i + 1] - lo[i]) / (math.log(ms[i + 1]) - math.log(ms[i]))))
    return None


def main():
    old = json.loads((ROOT / "results" / "u71_wgrav.json").read_text())
    s2 = U.s2_pole(U.C_FIT)
    t_rh = float(s2["T_rh_GeV"]); gamma = float(s2["Gamma_GeV"]); rho0 = float(s2["rho_end"]) * MPL ** 4
    assert abs(t_rh / old["T_rh_GeV"] - 1) < 1e-8, "el T_rh de s2_pole no coincide con el de U71"
    a = t_eff_chain(s2)
    b = t_eff_independent(rho0, gamma)
    b_stop = t_eff_independent(rho0, gamma, stop_ratio=1e-10)
    b_rho = [t_eff_independent(rho0 * f, gamma)["T_eff_GeV"] for f in (0.1, 10.)]
    agree = abs(a / b["T_eff_GeV"] - 1)
    out = dict(espec="docs/preregistros/ESPEC_U71.md (enmienda del 2026-12-08)", T_rh_chain_GeV=t_rh,
               T_eff_chain_GeV=a, T_eff_independent_GeV=b["T_eff_GeV"], T_eff_agreement=agree,
               independent_checks=dict(T_final_at_stop_1em10_GeV=b_stop["T_final_GeV"],
                                       T_final_at_stop_vs_chain=b_stop["T_final_GeV"] / t_rh - 1,
                                       T_eff_at_stop_GeV=b_stop["T_eff_GeV"], T_eff_rho_end_x0p1_x10_GeV=b_rho),
               T_Gamma_GeV=float(s2["T_Gamma_convention_GeV"]), pass_T_eff=bool(agree < 1e-4))
    factor = a / t_rh
    out["factor_Omega"] = factor
    out["species"] = {}
    m_chi_gev = old["m_chi_GeV"]; h_star = old["H_star_GeV"]
    for sp, v in old["species"].items():
        marked = set(v["marked_rows"]); rows = []
        for r in v["rows"]:
            row = dict(m_over_mchi=r["m_over_mchi"], m_GeV=r["m_GeV"], n_over_rho=r["n_over_rho"],
                       omega_h2_U71=r["omega_h2"]["central"])
            for lab, f in LABELS: row[lab] = r["omega_h2"]["central"] * factor * f
            rows.append(row)
        cross = {lab: crossing(rows, marked, lab, m_chi_gev) for lab, _ in LABELS}
        oms = [r["central"] for r in rows if r["m_over_mchi"] not in marked]; cc = cross["central"]
        verdict = ("CIERRA" if cc and cc["m_star_GeV"] >= 1.5 * h_star else "NO_ADMISIBLE" if cc else
                   "SOBREPRODUCE" if min(oms) > 0.12 else "INFRAPRODUCE" if max(oms) < 0.12 else "NO_ADMISIBLE")
        out["species"][sp] = dict(rows=rows, marked_rows=sorted(marked), crossing=cross, verdict=verdict,
                                  verdict_U71=v["verdict"])
    s1 = out["species"]["S1"]
    if s1["verdict"] != "CIERRA": g = "W_GRAV_NO_REPRODUCE"
    else:
        d = s1["crossing"]["central"]["m_star_over_mchi"] / M_STAR_GRAVITAS - 1
        out["m_star_vs_GRAVITAS01_archived"] = d
        g = "W_GRAV_REPRODUCE" if abs(d) < 0.02 else "W_GRAV_CIERRA_DIFIERE"
    out["verdict_U71_corrected"] = g
    # Comprobación externa, informativa: la fila directa de Codex cerca del cruce (audit/u71_wgrav_codex/cruce.json).
    cx = ROOT / "audit" / "u71_wgrav_codex" / "cruce.json"
    if cx.exists():
        row = json.loads(cx.read_text())["new_rows"][0]
        om = OMEGA_H2_PER_GEV_Y * row["m_over_mchi"] * m_chi_gev * row["n_over_rho"] / MPL * 0.75 * a
        out["codex_direct_row"] = dict(m_over_mchi=row["m_over_mchi"], omega_h2_with_T_eff=om, codex_value=row["continuo"])
    # Otras cifras de U71 que usaban T_rh, rehechas con la historia térmica (informativas).
    th = s2["thermal_history"]
    # Qué épocas y temperaturas tiene el recalentamiento de la cadena (informativo, para nombrar bien T_rh_GeV).
    n_g, rc, rr = th["N_grid"], th["rho_chi"], th["rho_rad"]
    i_eq = int(np.argmax(rr >= rc)); i_hg = int(np.argmax(np.sqrt((rc + rr) / 3) <= s2["Gamma_MPl"]))
    out["reheating_epochs"] = dict(
        N_rho_chi_eq_rho_r=float(n_g[i_eq]), T_at_rho_chi_eq_rho_r_GeV=t_of_rho(rr[i_eq] * MPL ** 4),
        N_H_eq_Gamma=float(n_g[i_hg]), T_at_H_eq_Gamma_GeV=t_of_rho(rr[i_hg] * MPL ** 4),
        N_stop=float(th["N_final"]), T_stop_GeV=float(th["T_final_GeV"]),
        T_Gamma_instantaneous_GeV=float(s2["T_Gamma_convention_GeV"]), T_eff_entropy_GeV=a)
    out["coldness_v0_corrected"] = (math.exp(-th["N_final"]) * (2.725 * 8.617e-14 / th["T_final_GeV"]) * (3.91 / G_STAR) ** (1 / 3))
    out["thermal_gravitational_Y_estimate_T_eff"] = 1.9e-4 * (a / MPL) ** 3
    save("u71b_entropia.json", out)
    print(json.dumps(dict(T_eff_chain=a, T_eff_independent=b["T_eff_GeV"], factor=factor, verdict=g,
                          S1=s1["crossing"]["central"], species={k: v["verdict"] for k, v in out["species"].items()},
                          codex=out.get("codex_direct_row")), indent=1))


OMEGA_H2_PER_GEV_Y = 2.744e8

if __name__ == "__main__":
    main()
