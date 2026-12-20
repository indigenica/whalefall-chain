"""U73. Núcleos resueltos de las cuerdas de Q en parches causales (ESPEC_U73).

Fases, en este orden:
  python -B audit/puente_mappa/u73.py controles
  python -B audit/puente_mappa/u73.py grueso            # cajas 128 y 192 de las dos semillas hasta 5,5 (y 5,0)
  python -B audit/puente_mappa/u73.py g1                # elige tau_s y escribe la lista de parches
  python -B audit/puente_mappa/u73.py parches           # productor: salta los parches ya hechos
  python -B audit/puente_mappa/leer_u73.py

El modelo, la semilla y el integrador son los de u72.py, sin cambios.
"""
import argparse
import json
from pathlib import Path
import time

import numpy as np
import torch
from scipy import ndimage
from scipy.signal import resample

from seed import Semilla, L, M_R, X0, fondo
from u72 import TensorQ
from contornos import sintetico

RES = Path(__file__).absolute().parents[2] / "results/u73"
GRUESO = RES / "grueso"          # campos de la caja gruesa (npz, no se versionan)
SEMILLAS = (1049, 2081)
N_GRUESO = (128, 192)
TAU_S = (5.5, 5.0)               # escalera de G1: el primero que pasa
TAU_E = 6.5
SALIDAS = (6.0, 6.25, 6.5)
MARGEN_EXTRA = .5                # margen sobre el cono de luz (S2)
G1_UMBRAL = .05
REFINAMIENTOS = (1.0, .5)        # cota de a m_r dx en tau_e
SEL_SEMILLA = 20261208           # generador de la selección de parches (se fija al congelar)
TESELA = 8.                      # interior de las teselas T, T2 y Z
CARA = 4.                        # lado de las caras de U72


def guardar(nombre, info):
    path = RES / (nombre + ".json")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def cargar(nombre):
    p = RES / (nombre + ".json")
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


# ---------------------------------------------------------------- integrador

@torch.no_grad()
def evolucionar(motor, q, p, tau0, tau1, dt, al_llegar=None, salidas=()):
    """Leapfrog de u72.py desde tau0 hasta tau1, con paradas exactas en 'salidas'."""
    paradas = sorted({round(t, 6) for t in (*salidas, tau1) if tau0 < t <= tau1 + 1e-9})
    tau = tau0
    fuerza = motor.fuerza(q, tau)
    for parada in paradas:
        n = max(1, round((parada - tau) / dt))
        h = (parada - tau) / n
        for j in range(n):
            t = tau + j*h
            p.add_(fuerza, alpha=.5*h)
            q.add_(p, alpha=h/fondo(t+.5*h)[0]**2)
            fuerza = motor.fuerza(q, t+h)
            p.add_(fuerza, alpha=.5*h)
        tau = parada
        if not (torch.isfinite(q).all() and torch.isfinite(p).all()):
            raise FloatingPointError(f"Campo no finito en tau={tau}")
        if al_llegar is not None:
            al_llegar(tau, q, p)
    return q, p


class Malla(TensorQ):
    """TensorQ con paso de malla arbitrario (el parche no tiene lado L)."""
    def __init__(self, dx):
        self.id = torch.eye(4)
        self.dx = dx


# ---------------------------------------------------------------- caja gruesa

def sym10(q):
    i, j = np.triu_indices(4)
    return np.ascontiguousarray(q[..., i, j])


def desde10(c):
    i, j = np.triu_indices(4)
    q = np.zeros((*c.shape[:-1], 4, 4), dtype=c.dtype)
    q[..., i, j] = c
    q[..., j, i] = c
    return q


def grueso(seed, N):
    destino = {t: GRUESO / f"s{seed}_N{N}_t{t:.2f}.npz" for t in TAU_S}
    if all(d.exists() for d in destino.values()):
        print(f"grueso s{seed} N{N}: hecho", flush=True)
        return
    GRUESO.mkdir(parents=True, exist_ok=True)
    s = Semilla(seed, [4.])
    q = torch.from_numpy(s.construir(N, 0))
    p = torch.from_numpy(s.construir(N, 0, momento=True))
    t0 = time.perf_counter()

    def al_llegar(tau, q, p):
        if round(tau, 6) in destino:
            np.savez(destino[round(tau, 6)], q=sym10(q.numpy()), p=sym10(p.numpy()), tau=tau, N=N, L=L)
            print(f"grueso s{seed} N{N} tau={tau:.2f} guardado ({time.perf_counter()-t0:.0f} s)", flush=True)

    evolucionar(TensorQ(N), q, p, 4., max(TAU_S), .025, al_llegar, salidas=TAU_S)


def g1():
    """Convergencia del arranque grueso y elección de tau_s (escalera)."""
    out = {"umbral": G1_UMBRAL, "escalera": []}
    elegido = None
    for ts in TAU_S:
        fila = {"tau_s": ts}
        for seed in SEMILLAS:
            a = desde10(np.load(GRUESO / f"s{seed}_N192_t{ts:.2f}.npz")["q"]).astype(np.float64)
            b = desde10(np.load(GRUESO / f"s{seed}_N128_t{ts:.2f}.npz")["q"]).astype(np.float64)
            for ax in range(3):
                a = resample(a, 128, axis=ax)
            ref = a - X0*np.eye(4)
            fila[str(seed)] = float(np.sqrt(np.sum((a-b)**2)/np.sum(ref**2)))
        fila["pasa"] = all(fila[str(s)] < G1_UMBRAL for s in SEMILLAS)
        out["escalera"].append(fila)
        print(fila, flush=True)
        if fila["pasa"]:
            elegido = ts
            break
    out["tau_s"] = elegido
    guardar("g1", out)
    if elegido is not None:
        lista_de_parches(elegido)


# ---------------------------------------------------------------- parches

def n_fino(r):
    """Nodos por unidad de 4 (lado de cara) con a m_r dx <= r en tau_e; múltiplo de 8 (caras en nodos)."""
    a_mr = fondo(TAU_E)[0]*M_R
    return int(8*np.ceil(CARA*a_mr/(8*r)))


def caras_persistentes():
    lect = json.loads((RES.parent / "u72/lectura.json").read_text(encoding="utf-8"))
    v = [w for w in lect["ventanas_comunes"] if w["tau"] == [6.5, 6.75, 7.0]]
    return v[0]["caras"]


def lista_de_parches(tau_s):
    """Escribe la lista de parches antes de evolucionar ninguno (S5)."""
    buf = (TAU_E - tau_s) + MARGEN_EXTRA
    rng = np.random.default_rng(SEL_SEMILLA)
    teselas = np.array([(i, j, k) for i in range(8) for j in range(8) for k in range(8)], float) * TESELA
    parches = []
    elegidas = {}
    for fila, seed, n in (("T", 1049, 32), ("T2", 2081, 16)):
        idx = rng.choice(len(teselas), n, replace=False)
        elegidas[fila] = idx
        for m, i in enumerate(idx):
            for r in REFINAMIENTOS:
                parches.append({"id": f"{fila}_{m:02d}_r{r}", "fila": fila, "semilla": seed, "r": r,
                                "interior0": teselas[i].tolist(), "interior": TESELA, "buffer": buf})
    for m, i in enumerate(elegidas["T"][:4]):
        parches.append({"id": f"Z_{m:02d}_r{REFINAMIENTOS[-1]}", "fila": "Z", "semilla": 1049, "r": REFINAMIENTOS[-1],
                        "interior0": teselas[i].tolist(), "interior": TESELA, "buffer": buf + 1})
    G = 16
    caras = rng.choice(caras_persistentes(), 8, replace=False)
    for m, c in enumerate(caras):
        plano, x, y, z = np.unravel_index(int(c), (3, G, G, G))
        i, j = ((0, 1), (1, 2), (2, 0))[plano]
        k = 3 - i - j
        esquina = np.array((x, y, z), float) * (L/G)
        o = esquina.copy()
        o[k] -= CARA/2          # el interior de lado 4 contiene la cara en su plano medio
        for r in REFINAMIENTOS:
            parches.append({"id": f"K_{m:02d}_r{r}", "fila": "K", "semilla": 1049, "r": r,
                            "interior0": o.tolist(), "interior": CARA, "buffer": buf,
                            "cara": {"indice": int(c), "esquina": esquina.tolist(), "ejes": [int(i), int(j)]}})
    guardar("parches", {"tau_s": tau_s, "tau_e": TAU_E, "sel_semilla": SEL_SEMILLA,
                        "n_fino": {str(r): n_fino(r) for r in REFINAMIENTOS}, "parches": parches})
    print(f"{len(parches)} parches escritos (tau_s={tau_s}).", flush=True)


def kernel_periodico(x, N, Lc):
    """Interpolante trigonométrico exacto de una malla periódica par (sinc periódico, Nyquist partido)."""
    h = Lc/N
    d = (x[:, None] - np.arange(N)[None, :]*h) / h
    d = (d + N/2) % N - N/2
    with np.errstate(divide="ignore", invalid="ignore"):
        k = np.sin(np.pi*d) / (N*np.tan(np.pi*d/N))
    k[np.isclose(d, 0)] = 1.
    return k


def interpolar(c, origen, n, dx, Lc=L):
    """Campo grueso periódico (N,N,N,C) evaluado en n^3 nodos desde 'origen' con paso dx."""
    N = c.shape[0]
    out = c.astype(np.float64)
    for ax in range(3):
        K = kernel_periodico(origen[ax] + np.arange(n)*dx, N, Lc)
        out = np.moveaxis(np.tensordot(K, np.moveaxis(out, ax, 0), axes=(1, 0)), 0, ax)
    return out


# ---------------------------------------------------------------- medidas en malla fina

def director_y_brecha(q, trozo=1 << 21):
    flat = q.reshape(-1, 4, 4)
    gap = torch.empty(flat.shape[0])
    n = torch.empty(flat.shape[0], 4)
    for s in range(0, flat.shape[0], trozo):
        w, v = torch.linalg.eigh(flat[s:s+trozo].double())
        gap[s:s+trozo] = (w[:, -1] - w[:, -2]).float()
        n[s:s+trozo] = v[:, :, -1].float()
    return n.reshape(*q.shape[:3], 4).numpy(), gap.reshape(q.shape[:3]).numpy()


def plaquetas(n):
    """Signo Z2 de cada plaqueta (i,j), indexada por su esquina, sin envolver el borde del parche."""
    enl = []
    for ax in range(3):
        x0 = [slice(None)]*3
        x1 = [slice(None)]*3
        x0[ax] = slice(0, -1)
        x1[ax] = slice(1, None)
        enl.append(np.sign(np.einsum("...a,...a->...", n[tuple(x0)], n[tuple(x1)])))

    def corte(e, ax, desplazado):
        sl = [slice(None)]*3
        sl[ax] = slice(1, None) if desplazado else slice(0, -1)
        return e[tuple(sl)]

    out = {}
    for i, j in ((0, 1), (1, 2), (2, 0)):
        out[(i, j)] = (corte(enl[i], j, False) * corte(enl[j], i, True)
                       * corte(enl[i], j, True) * corte(enl[j], i, False))
    return out


def medir_parche(q, p, dx, tau, info, tau_s):
    """Longitud en el interior causal, caras de U72 (fila K) y energías cerca/lejos de núcleos."""
    a = fondo(tau)[0]
    n, gap = director_y_brecha(q)
    N = gap.shape[0]
    margen = info["buffer"] - (TAU_E - tau)      # margen causal (S2): buffer en tau_e, mayor antes
    lo = int(np.ceil(margen/dx - 1e-9))
    hi = N - lo
    pl = plaquetas(n)
    cnt = 0
    perforada = np.zeros((N, N, N), bool)
    for (i, j), s in pl.items():
        # plaquetas con las cuatro esquinas en el interior [lo, hi)
        sl = [slice(lo, hi)]*3
        sl[i] = slice(lo, hi-1)
        sl[j] = slice(lo, hi-1)
        neg = s[tuple(sl)] == -1
        cnt += int(neg.sum())
        idx = np.argwhere(s == -1)
        if len(idx):
            perforada[tuple(idx.T)] = True
    Vc = ((hi-lo-1)*dx)**3
    Lc = (2./3.)*cnt*dx
    out = {"tau": tau, "a": a, "ell": float(np.log(M_R*a**1.5)), "a_mr_dx": a*M_R*dx,
           "interior_nodos": [lo, hi], "V_c": Vc, "n_plaq": cnt, "L_c": Lc,
           "xi_H": Lc*tau*tau/(16*Vc), "xi_t": Lc*tau*tau/(9*Vc),
           "brecha_mediana": float(np.median(gap[lo:hi, lo:hi, lo:hi]))}
    # O4 · energías físicas (dQ/dt = p/a^3, gradiente / a dx), total y de Goldstone, cerca/lejos de núcleos.
    # Se calcula solo en el interior y por lonchas, en float64, para acotar la memoria.
    # Goldstone: G = w n^T + n w^T con w = (1 - n n^T) X n, como network/kern.c:tangent_velocity.
    dist = ndimage.distance_transform_edt(~perforada)[lo:hi, lo:hi, lo:hi] * dx * a * M_R
    lejos = dist > 4
    qt, pt = q.numpy(), p.numpy()
    m_int = hi - lo
    w_lejos = np.zeros((m_int, m_int, m_int, 4), np.float32)
    n_int = n[lo:hi, lo:hi, lo:hi]
    sumas = {k: 0. for k in ("total_cerca", "total_lejos", "goldstone_cerca", "goldstone_lejos")}

    def tangente(X, nv):
        u = np.einsum("...ab,...b->...a", X, nv)
        return u - np.einsum("...a,...a->...", nv, u)[..., None] * nv

    for x0 in range(lo, hi, 8):
        x1 = min(x0 + 8, hi)
        nv = n[x0:x1, lo:hi, lo:hi].astype(np.float64)
        qs = qt[x0:x1+1, lo:hi+1, lo:hi+1].astype(np.float64)   # una capa más para el gradiente
        ps = pt[x0:x1, lo:hi, lo:hi].astype(np.float64)
        q0 = qs[:-1, :-1, :-1]
        w = tangente(ps, nv) / a**3
        w_lejos[x0-lo:x1-lo] = w
        e_tot = 0.5*np.sum(ps**2, axis=(-1, -2)) / a**6
        e_gol = np.sum(w**2, axis=-1)
        for d in (qs[1:, :-1, :-1] - q0, qs[:-1, 1:, :-1] - q0, qs[:-1, :-1, 1:] - q0):
            e_tot += 0.5*np.sum(d**2, axis=(-1, -2)) / (a*dx)**2
            e_gol += np.sum(tangente(d, nv)**2, axis=-1) / (a*dx)**2
        lj = lejos[x0-lo:x1-lo]
        sumas["total_cerca"] += float(e_tot[~lj].sum())
        sumas["total_lejos"] += float(e_tot[lj].sum())
        sumas["goldstone_cerca"] += float(e_gol[~lj].sum())
        sumas["goldstone_lejos"] += float(e_gol[lj].sum())
    out["energia"] = {**sumas, "nodos_cerca": int((~lejos).sum()), "nodos_lejos": int(lejos.sum()),
                      "unidades": "suma de densidades físicas por nodo (multiplicar por dx^3 para volumen comóvil)"}
    # espectro de la velocidad de Goldstone lejos de los núcleos (informativo, O4). Se transforma el tensor
    # G = w n^T + n w^T, invariante bajo n -> -n, componente a componente (|G|^2 de Frobenius).
    w_lejos *= lejos[..., None]
    k = 2*np.pi*np.sqrt(np.fft.fftfreq(m_int, dx)[:, None, None]**2 + np.fft.fftfreq(m_int, dx)[None, :, None]**2
                        + np.fft.rfftfreq(m_int, dx)[None, None, :]**2)
    P = np.zeros(k.shape)
    for r_, c_ in zip(*np.triu_indices(4)):
        g = w_lejos[..., r_]*n_int[..., c_] + n_int[..., r_]*w_lejos[..., c_]
        P += (1. if r_ == c_ else 2.) * np.abs(np.fft.rfftn(g.astype(np.float64)))**2
    del w_lejos
    bordes = np.geomspace(2*np.pi/(m_int*dx), np.pi/dx, 16)
    hist = np.histogram(k, bordes, weights=P)[0]
    out["espectro_goldstone_lejos"] = {"k_bordes": bordes.tolist(), "potencia": hist.tolist()}
    if abs(tau - TAU_E) < 1e-9:
        # plaquetas negativas del interior en coordenadas globales (G2: comparar T con Z)
        base = np.rint((np.array(info["interior0"]) - info["buffer"])/dx).astype(int)
        lista = []
        for plano, ((i, j), s) in enumerate(pl.items()):
            sl = [slice(lo, hi)]*3
            sl[i] = slice(lo, hi-1)
            sl[j] = slice(lo, hi-1)
            for c in np.argwhere(s[tuple(sl)] == -1):
                lista.append([plano, *(int(v) for v in c + lo + base)])
        out["negativas_globales"] = sorted(lista)
    if "cara" in info and abs(tau - TAU_E) < 1e-9:
        out["cara"] = medir_cara(n, gap, dx, info, a)
    return out


def medir_cara(n, gap, dx, info, a):
    """Cruces finos a través de la cara de lado 4 de U72 y radio de media brecha del núcleo."""
    c = info["cara"]
    i, j = c["ejes"]
    k = 3 - i - j
    o = np.array(info["interior0"]) - info["buffer"]
    e = np.array(c["esquina"])
    m = int(round(CARA/dx))
    ii = [int(round(((e[ax] - o[ax]) % L)/dx)) for ax in range(3)]
    sl = [slice(None)]*3
    sl[i] = slice(ii[i], ii[i]+m+1)
    sl[j] = slice(ii[j], ii[j]+m+1)
    sl[k] = ii[k]
    nf = n[tuple(sl)]
    gf = gap[tuple(sl)]
    if i > j:
        nf, gf = nf.swapaxes(0, 1), gf.swapaxes(0, 1)
    e0 = np.sign(np.einsum("...a,...a->...", nf[:-1], nf[1:]))
    e1 = np.sign(np.einsum("...a,...a->...", nf[:, :-1], nf[:, 1:]))
    plaq = e0[:, :-1]*e1[1:, :]*e0[:, 1:]*e1[:-1, :]
    cruces = np.argwhere(plaq == -1)
    lazo = np.prod(e0[:, 0])*np.prod(e1[-1, :])*np.prod(e0[:, -1])*np.prod(e1[0, :])
    med = float(np.median(gap))
    lleno = gf >= med/2
    radios = []
    if lleno.any():
        dist = ndimage.distance_transform_edt(~lleno) * dx * a * M_R
        for x, y in cruces:
            radios.append(float(dist[x:x+2, y:y+2].max()))
    return {"cruces": int(len(cruces)), "impar": bool(len(cruces) % 2), "holonomia_borde_fino": int(lazo),
            "brecha_min": float(gf.min()), "r_media_brecha_amr": radios}


@torch.no_grad()
def parche(info, tau_s, cache):
    r = info["r"]
    dx = CARA/n_fino(r)
    S = info["interior"] + 2*info["buffer"]
    n = int(round(S/dx))
    origen = np.array(info["interior0"]) - info["buffer"]
    clave = (info["semilla"], tau_s)
    if clave not in cache:
        cache.clear()
        z = np.load(GRUESO / f"s{info['semilla']}_N192_t{tau_s:.2f}.npz")
        cache[clave] = (z["q"], z["p"])
    cq, cp = cache[clave]
    t0 = time.perf_counter()
    q = torch.from_numpy(desde10(interpolar(cq, origen, n, dx).astype(np.float32)))
    p = torch.from_numpy(desde10(interpolar(cp, origen, n, dx).astype(np.float32)))
    filas = []

    def al_llegar(tau, q, p):
        filas.append(medir_parche(q, p, dx, tau, info, tau_s))
        f = filas[-1]
        print(f"  {info['id']} tau={tau:.2f} n_plaq={f['n_plaq']} xi_H={f['xi_H']:.4f} "
              f"({time.perf_counter()-t0:.0f} s)", flush=True)

    evolucionar(Malla(dx), q, p, tau_s, TAU_E, min(dx/5, .025), al_llegar, salidas=SALIDAS)
    guardar(f"parches/{info['id']}", {**info, "dx": dx, "n": n, "tau_s": tau_s, "filas": filas,
                                       "segundos": time.perf_counter()-t0, "completo": True})


def producir(solo=None):
    lista = cargar("parches")
    if lista is None:
        raise SystemExit("Falta results/u73/parches.json: ejecuta antes 'g1'.")
    cache = {}
    orden = sorted(lista["parches"], key=lambda x: (x["semilla"], x["r"] != 1.0, x["id"]))
    for info in orden:
        if solo and not info["id"].startswith(solo):
            continue
        hecho = cargar(f"parches/{info['id']}")
        if hecho and hecho.get("completo"):
            continue
        print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} parche {info['id']}", flush=True)
        parche(info, lista["tau_s"], cache)


# ---------------------------------------------------------------- controles (G0)

def controles():
    out = {}
    # interpolación exacta en los nodos gruesos y de un modo de Fourier entre nodos
    N = 16
    x = np.arange(N)*L/N
    modo = np.cos(2*np.pi*3*x/L)[:, None, None, None] * np.sin(2*np.pi*2*x/L)[None, :, None, None] \
        * np.cos(2*np.pi*5*x/L)[None, None, :, None]
    o = np.array([1.3, 2.1, .7])
    fino = interpolar(modo, o, 10, .37)
    xs = [o[ax] + np.arange(10)*.37 for ax in range(3)]
    exacto = (np.cos(2*np.pi*3*xs[0]/L)[:, None, None] * np.sin(2*np.pi*2*xs[1]/L)[None, :, None]
              * np.cos(2*np.pi*5*xs[2]/L)[None, None, :])
    out["interpolacion_error"] = float(np.abs(fino[..., 0] - exacto).max())
    assert out["interpolacion_error"] < 1e-10, out
    # vacío perturbado y par de cuerdas rectas a lo largo de z
    for par in (False, True):
        q = torch.from_numpy(sintetico(96, par))
        n, _ = director_y_brecha(q)
        cnt = sum(int((s == -1).sum()) for s in plaquetas(n).values())
        out["par" if par else "vacio"] = cnt
    assert out["vacio"] == 0, out
    assert out["par"] == 2*96, out          # dos cuerdas a lo largo de z, una plaqueta xy por capa
    # anillo de radio 2 con orientación al azar
    R, Lb, Nb = 2., 8., 160
    dx = Lb/Nb
    g = (np.arange(Nb) + .5)*dx - Lb/2
    X = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1)
    rot, _ = np.linalg.qr(np.random.default_rng(7).standard_normal((3, 3)))
    u, v, w = np.moveaxis(X @ rot, -1, 0)
    s = np.sqrt(u*u + v*v) - R
    phi = np.arctan2(w, s)
    nvec = np.stack((np.cos(phi/2), np.sin(phi/2), 0*phi, 0*phi), -1)
    f = np.tanh(np.sqrt(s*s + w*w)/.1)[..., None, None]
    q = f*nvec[..., :, None]*nvec[..., None, :] + (1-f)*np.eye(4)/4
    n, _ = director_y_brecha(torch.from_numpy(q.astype(np.float32)))
    cnt = sum(int((s_ == -1).sum()) for s_ in plaquetas(n).values())
    out["anillo"] = {"L_c": (2/3)*cnt*dx, "2piR": 2*np.pi*R, "rel": (2/3)*cnt*dx/(2*np.pi*R) - 1}
    out["pasa"] = abs(out["anillo"]["rel"]) <= .15
    guardar("controles", out)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fase", choices=("controles", "grueso", "g1", "parches"))
    ap.add_argument("--hilos", type=int, default=22)
    ap.add_argument("--solo", default=None, help="prefijo de id de parche (T_, K_, Z_, T2_)")
    o = ap.parse_args()
    torch.set_num_threads(o.hilos)
    torch.set_num_interop_threads(1)
    if o.fase == "controles":
        controles()
    elif o.fase == "grueso":
        for seed in SEMILLAS:
            for N in N_GRUESO:
                grueso(seed, N)
    elif o.fase == "g1":
        g1()
    else:
        producir(o.solo)
