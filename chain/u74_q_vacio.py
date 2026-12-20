"""U74 (docs/preregistros/ESPEC_U74.md): Q's initial state from the canonical vacuum during inflation, replacing the inherited
eps = 1e-3 of q_bridge (data/cadena_cierre/q_bridge.json; original code in components/cadena_cierre/q_bridge_original.py).

Background: the make_background recipe of q_bridge (chi from the pivot to eps_H = 1, then the reheating fluid with Gamma), for the
sum plateau (thermal.json, reproduces q_bridge) and the pole plateau (thermal_pole.json, the chain default since U26).  Code time
t_code = t_chain / S with S = sqrt(-MT2) / (0.30 sqrt(V*/3)), so that the tachyon is mu = 0.30 H_*.
Modes: the 9 traceless directions of D = Q - X0 I, u'' + 3H u' + (k^2/a^2 + xi R + MT2) u = 0 (c32b, xi = 0.25, R = 4V - chi'^2).
  q_bridge state: u = eps / sqrt(2 w) at the end of inflation (a = 1), u' = -i w u.
  canonical vacuum: each k starts during inflation when k/(aH) = K_ini, u = 1/sqrt(2 Z_Q a^3 w), u' = (-i w - 3H/2) u; the 1/sqrt(Z_Q)
  is the normalisation implied by thermal.py's F = sqrt(2 Z_Q) E_code (ESPEC_U74 section 0).
N_Q: first time after eps_H = 1 with 9 int k^2 |u|^2 dk / (2 pi^2) over k <= k_max equal to 0.01 (c32b SWITCH_VAR).

    python3 -B chain/u74_q_vacio.py            # linear rows + gates (~minutes)
    python3 -B chain/u74_q_vacio.py --lattice  # also the informative row L (two 24^3 lattices, numpy)
writes results/u74/U74_RESULT.json (independent of WHALEFALL_PLATEAU: both plateaus are rows)."""
import json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
for p in (ROOT / "action" / "vendor", ROOT / "components" / "cadena_cierre", ROOT / "components", ROOT / "chain"):
    sys.path.insert(0, str(p))
import c32b_scars_kibble as B                                    # MT2, ZQ, X0, SWITCH_VAR, forces (identical to the campaign's)
from common import Potential                                    # the 10-level sum of the campaign
from pole_potential import PolePotential
from c44i_hierarchy_universality import predict

OUT = ROOT / "results" / "u74"
XI, MU_OVER_HSTAR = 0.25, 0.30
SWITCH = B.SWITCH_VAR
EPS_CAN = 1 / math.sqrt(B.ZQ)
A4B_NQ = 2.1103                                                  # data/explorador/a4_resumen.json


# ------------------------------------------------------------------ background (q_bridge.make_background, with the inflationary part kept)
def background(plateau):
    if plateau == "sum":
        nr = json.loads((ROOT / "data" / "cadena_cierre" / "thermal.json").read_text())["continuous"]; p = Potential(1.)
        vstar = predict(.5, 2., .5, 10, nr.get("N_SR_label", nr["N_star"]))["V_star_over_V0"]
    else:
        nr = json.loads((ROOT / "data" / "cadena_cierre" / "thermal_pole.json").read_text())["continuous"]; p = PolePotential(1.)
        vstar = float(p.V(nr["chi_star"]))
    xstar = nr["chi_star"]
    v, dv, _ = p.values(xstar); H2 = (v + np.sqrt(v * v + 2 * dv * dv / 3)) / 6
    vel = -dv / (3 * np.sqrt(H2)); gamma = nr["Gamma_MPl"] / np.sqrt(nr["V0"])
    def rhs(t, z):
        x, xd, N, rr = z; v, dv, _ = p.values(x); H = np.sqrt((.5 * xd * xd + v + max(rr, 0)) / 3)
        return [xd, -(3 * H + gamma) * xd - dv, H, gamma * xd * xd - 4 * H * rr]
    def end(t, z):
        x, xd, N, rr = z; H2 = (.5 * xd * xd + p.V(x) + max(rr, 0)) / 3
        return (xd * xd + 4 * rr / 3) / (2 * H2) - 1
    end.terminal = True; end.direction = 1
    before = solve_ivp(rhs, (0, 300), [xstar, vel, 0, 0], events=end, method="DOP853", rtol=1e-10, atol=1e-12, max_step=.1, dense_output=True)
    z = before.y[:, -1].copy(); Nend = z[2]; tend = before.t[-1]; z[2] = 0.
    S = np.sqrt(-B.MT2) / (MU_OVER_HSTAR * np.sqrt(vstar / 3))
    after = solve_ivp(rhs, (0, 450 * S), z, method="DOP853", rtol=2e-10, atol=1e-12, max_step=.025, dense_output=True)

    def parts(tc):
        """a (=1 at eps_H = 1), H, xi R, chain N after the end; code time tc (negative: inflation)"""
        if tc >= 0: chi, xd, N, rr = after.sol(tc * S)
        else: chi, xd, N, rr = before.sol(tend + tc * S); N = N - Nend
        v = p.V(chi); H = np.sqrt((.5 * xd * xd + v + max(rr, 0)) / 3) * S
        return math.exp(N), float(H), float(XI * (4 * v - xd * xd) * S * S), float(N)
    info = dict(plateau=plateau, scale_S=float(S), V_star_over_V0=float(vstar), chi_star=xstar, N_infl_available=float(Nend),
                chi_end=float(z[0]), H_end_code=parts(0.0)[1], m2_start=parts(0.0)[2] + B.MT2)
    return parts, tend / S, info


def kgrid(kmax, dense=1):
    return np.concatenate([np.linspace(0.002, 3.0, 700 * dense), np.linspace(3.0, kmax, 200 * dense)[1:]])


# ------------------------------------------------------------------ inflationary stage: per-mode canonical vacuum up to the end
def vacuum_at_end(parts, t_infl, ks, K_ini, rtol):
    def aH(tc): a, H, _, _ = parts(tc); return a * H
    u0 = np.zeros(len(ks), complex); ud0 = np.zeros(len(ks), complex); starts = []
    for i, k in enumerate(ks):
        f = lambda tc: math.log(k / (K_ini * aH(tc)))
        lo = -t_infl * 0.999
        if f(lo) < 0: raise RuntimeError(f"mode k={k} cannot start at K_ini={K_ini}: not enough inflation")
        ts = brentq(f, lo, 0.0, xtol=1e-12) if f(0.0) < 0 else 0.0
        a, H, m2, N = parts(ts); w = math.sqrt(k * k / a ** 2 + m2 + B.MT2)
        u = 1 / math.sqrt(2 * B.ZQ * a ** 3 * w); ud = (-1j * w - 1.5 * H) * u
        starts.append(N)
        if ts == 0.0: u0[i], ud0[i] = u, ud; continue
        def rhs(t, y):
            a, H, m2, _ = parts(t); W = k * k / a ** 2 + m2 + B.MT2
            return [y[2], y[3], -3 * H * y[2] - W * y[0], -3 * H * y[3] - W * y[1]]
        s = solve_ivp(rhs, (ts, 0.0), [u.real, u.imag, ud.real, ud.imag], method="DOP853", rtol=rtol, atol=1e-18)
        y = s.y[:, -1]; u0[i] = y[0] + 1j * y[1]; ud0[i] = y[2] + 1j * y[3]
    return u0, ud0, float(min(starts))


# ------------------------------------------------------------------ post-inflation stage (c32b.linear_stage, with the cut as a parameter)
def evolve(parts, ks, u0, ud0, kcut, rtol=1e-7):
    n = len(ks)
    def mask(t):
        if kcut == "dyn": return ks <= 2 * parts(t)[0] * math.sqrt(-B.MT2)
        return ks <= kcut + 1e-12
    def var(t, y):
        m = mask(t); kk = ks[m]
        return 9 * np.trapezoid(kk ** 2 * (y[:n][m] ** 2 + y[n:2 * n][m] ** 2), kk) / (2 * np.pi ** 2) if m.sum() > 1 else 0.0
    def rhs(t, y):
        a, H, m2, _ = parts(t); W = ks ** 2 / a ** 2 + m2 + B.MT2
        return np.concatenate([y[2 * n:3 * n], y[3 * n:], -3 * H * y[2 * n:3 * n] - W * y[:n], -3 * H * y[3 * n:] - W * y[n:2 * n]])
    ev = lambda t, y: var(t, y) - SWITCH; ev.terminal = True; ev.direction = 1
    y0 = np.concatenate([u0.real, u0.imag, ud0.real, ud0.imag])
    var0 = var(0.0, y0)
    sol = solve_ivp(rhs, (0, 400.0), y0, events=ev, rtol=rtol, atol=1e-16, max_step=0.1 / 0.98)
    if not len(sol.t_events[0]): return dict(reached=False, var_at_end_of_inflation=var0)
    y = sol.y[:, -1]; tsw = float(sol.t[-1]); u = y[:n] + 1j * y[n:2 * n]; ud = y[2 * n:3 * n] + 1j * y[3 * n:]
    m = mask(tsw); kp = float(ks[m][np.argmax(ks[m] ** 2 * np.abs(u[m]) ** 2)])
    a, H, m2, N = parts(tsw)
    return dict(reached=True, t_switch=tsw, a_switch=a, N_Q=N, H_switch=H, k_peak_com=kp, Lc_com=2 * np.pi / kp,
                Lc_over_hubble=2 * np.pi / kp * a * H, var_at_end_of_inflation=var0, _u=u, _ud=ud)


def row(name, bgs, plateau, state, kcut, K_ini=100.0, dense=1, rtol=1e-7):
    parts, t_infl, info = bgs[plateau]
    kmax = 8.0 if kcut == 8 else 4.0
    ks = kgrid(kmax, dense)
    t0 = time.time()
    if state == "eps":
        w0 = np.sqrt(ks ** 2 + info["m2_start"]); u0 = 1e-3 / np.sqrt(2 * w0) + 0j; ud0 = -1j * w0 * u0; extra = dict(eps=1e-3)
    elif state == "eps_can_end":
        w0 = np.sqrt(ks ** 2 + info["m2_start"]); u0 = EPS_CAN / np.sqrt(2 * w0) + 0j; ud0 = -1j * w0 * u0; extra = dict(eps=EPS_CAN)
    else:
        u0, ud0, Nst = vacuum_at_end(parts, t_infl, ks, K_ini, rtol * 1e-2); extra = dict(K_ini=K_ini, earliest_start_N=Nst)
    r = evolve(parts, ks, u0, ud0, kcut, rtol)
    out = dict(row=name, plateau=plateau, state=state, k_cut=kcut, n_k=len(ks), rtol=rtol, seconds=round(time.time() - t0, 1), **extra,
               **{k: v for k, v in r.items() if not k.startswith("_")})
    print("U74_ROW", name, {k: out[k] for k in out if k in ("N_Q", "a_switch", "var_at_end_of_inflation", "seconds", "reached")}, flush=True)
    return out, (ks, r.get("_u"), r.get("_ud"))


# ------------------------------------------------------------------ G1: massless mode in exact de Sitter, same initial-state recipe
def gate_g1(H=0.3, K_ini=100.0):
    errs = []
    for k in (0.01, 0.1, 1.0):
        ts = math.log(k / (K_ini * H)) / H; a = math.exp(H * ts); w = k / a
        u = 1 / math.sqrt(2 * B.ZQ * a ** 3 * w); ud = (-1j * w - 1.5 * H) * u
        rhs = lambda t, y: [y[2], y[3], -3 * H * y[2] - k * k * math.exp(-2 * H * t) * y[0], -3 * H * y[3] - k * k * math.exp(-2 * H * t) * y[1]]
        t1 = math.log(k / (1e-3 * H)) / H
        s = solve_ivp(rhs, (ts, t1), [u.real, u.imag, ud.real, ud.imag], method="DOP853", rtol=1e-10, atol=1e-20)
        P = k ** 3 * (s.y[0, -1] ** 2 + s.y[1, -1] ** 2) / (2 * math.pi ** 2)
        errs.append(abs(P / (H ** 2 / (4 * math.pi ** 2 * B.ZQ)) - 1))
    return dict(rel_errors=errs, passed=bool(max(errs) < 0.01))


# ------------------------------------------------------------------ row L: q_bridge's lattice(), unchanged, on the V1 spectrum
def lattice_row(parts_pole, ks, u, ud, info, N, dt, seed, start="restored", T=60.):
    import c32c_scars_mechanism as C
    pq = lambda t: parts_pole(t)
    box = 1.5 * info["Lc_com"]; dx = box / N; tsw = info["t_switch"]; a_sw = info["a_switch"]
    Q, Pi = C.lattice_ic_paired(ks, u, ud, N, box, a_sw, start, seed=seed, nmax=48)
    Q = Q.astype(float); Pi = Pi.astype(float); I = B.X0 * np.eye(4)
    filt = [C.gauss_filter(N, box, info["Lc_com"] / 4, np)]
    nsub = round(1 / dt); rows = []
    def force(q, t):
        a, H, mr, _ = pq(t)
        return a * B.ZQ * B.lap(q, dx) - a ** 3 * (B.grad_U(q) + B.ZQ * mr * (q - I))
    for it in range(round(T) + 1):
        t = tsw + it; a, H, mr, Nn = pq(t); c = C.counts(Q, filt, np)
        D = Q - I; order = float(np.mean(np.sum(D * D, axis=(-2, -1))) / .75)
        rows.append(dict(time=t, N=Nn, order=order, a=a, H=H, lambda_s=c["seg_s0"] * dx * info["Lc_com"] ** 2 / box ** 3, **c))
        if it == round(T): break
        for j in range(nsub):
            tc = t + j * dt; Pi += .5 * dt * force(Q, tc)
            amid = pq(tc + .5 * dt)[0]
            Q = B.sym(Q + dt * Pi / (amid ** 3 * B.ZQ)); Pi += .5 * dt * force(Q, tc + dt)
        if not np.all(np.isfinite(Q)): raise RuntimeError("lattice diverged")
    first = next((r for r in rows if r["ordered_frac"] >= .9), None)
    window = [r["lambda_s"] for r in rows if first is not None and first["time"] + 10 <= r["time"] <= first["time"] + 20]
    return dict(N=N, dt=dt, seed=seed, start=start, box_lc=1.5, t_order=first["time"] if first else None, N_order=first["N"] if first else None,
                ordered_90=first is not None, lambda_s_window=float(np.mean(window)) if window else None,
                rows=[{k: (float(v) if isinstance(v, (np.floating, np.integer)) else v) for k, v in r.items()} for r in rows])


def main(with_lattice):
    OUT.mkdir(parents=True, exist_ok=True)
    bgs = {pl: background(pl) for pl in ("sum", "pole")}
    R = {}; spec = {}
    plan = [("R0", "sum", "eps", 4.0, {}), ("R0p", "pole", "eps", 4.0, {}), ("V1", "pole", "vac", 4.0, {}), ("V1s", "sum", "vac", 4.0, {}),
            ("V2", "pole", "vac", 4.0, dict(K_ini=300.0)), ("V3a", "pole", "vac", 2.0, {}), ("V3b", "pole", "vac", 8, {}),
            ("V3c", "pole", "vac", "dyn", {}), ("V6", "pole", "eps_can_end", 4.0, {}), ("N1", "pole", "vac", 4.0, dict(dense=2, rtol=1e-8))]
    for name, pl, st, kc, kw in plan:
        R[name], spec[name] = row(name, bgs, pl, st, kc, **kw)
    g1 = gate_g1()
    ok = lambda n: R[n].get("reached", False)
    G = dict(G0=dict(N=R["R0"].get("N_Q"), a=R["R0"].get("a_switch"),
                     passed=bool(ok("R0") and abs(R["R0"]["N_Q"] - 2.3727423749323204) <= 0.005 and abs(R["R0"]["a_switch"] - 10.726768806861187) <= 0.05)),
             G1=g1,
             G2=dict(diff=abs(R["N1"]["N_Q"] - R["V1"]["N_Q"]) if ok("N1") and ok("V1") else None,
                     passed=bool(ok("N1") and ok("V1") and abs(R["N1"]["N_Q"] - R["V1"]["N_Q"]) < 0.01)),
             G3=dict(passed=all(ok(n) for n in R), not_reached=[n for n in R if not ok(n)]))
    gates_ok = all(g["passed"] for g in G.values())
    verdict = "INCONCLUSO"; dN = s = None
    if gates_ok:
        dN = R["V1s"]["N_Q"] - R["R0"]["N_Q"]
        s = max(abs(R[x]["N_Q"] - R["V1"]["N_Q"]) for x in ("V2", "V3a", "V3b", "V3c"))
        verdict = "SUSTITUYE" if s <= 0.10 else ("SUSTITUYE CON DEPENDENCIA" if s <= abs(dN) else "NO SUSTITUYE")
    info_ = dict(plateau_effect=R["R0p"]["N_Q"] - R["R0"]["N_Q"] if ok("R0p") and ok("R0") else None,
                 history_effect_V6_minus_V1=R["V6"]["N_Q"] - R["V1"]["N_Q"] if ok("V6") and ok("V1") else None,
                 A4b_minus=dict(V1s=R["V1s"].get("N_Q", float("nan")) - A4B_NQ, V1=R["V1"].get("N_Q", float("nan")) - A4B_NQ),
                 N_eq_minus_N_Q_hint="see receta_universo after adoption")
    res = dict(espec="docs/preregistros/ESPEC_U74.md", eps_canonical=EPS_CAN, backgrounds={k: v[2] for k, v in bgs.items()}, rows=R, gates=G,
               delta_N_vacuum=dN, s_hand_choices=s, verdict=verdict, informative=info_)
    if with_lattice and ok("V1"):
        ks, u, ud = spec["V1"]
        res["L"] = [lattice_row(bgs["pole"][0], ks, u, ud, R["V1"], 24, .05, sd) for sd in (3203, 3204)]
        print("U74_L", [(x["seed"], x["t_order"], x["N_order"], x["lambda_s_window"]) for x in res["L"]], flush=True)
    (OUT / "U74_RESULT.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print("U74", verdict, "dN", dN, "s", s, {k: g["passed"] for k, g in G.items()}, flush=True)


if __name__ == "__main__":
    main("--lattice" in sys.argv)
