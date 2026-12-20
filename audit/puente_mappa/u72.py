"""U72. Piloto de ordenamiento de Q en el fondo de materia y sonda de contornos."""
import argparse
import json
from pathlib import Path
import time

import numpy as np
import torch

from seed import Semilla, HSTAR, L, LAMBDA, LAMBDA_P, M_R, X0, XI, fondo
from contornos import medir, sintetico

RES = Path(__file__).absolute().parents[2] / "results/u72"
TAUS = np.linspace(4., 7., 13)
FILAS = {"A": (64, 1049, .025), "B": (96, 1049, .025), "C": (64, 1049, .0125),
         "D": (64, 2081, .025), "L": (64, 1049, None)}


def guardar(tag, info):
    RES.mkdir(parents=True, exist_ok=True)
    path = RES / (tag + ".json")
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


class TensorQ:
    def __init__(self, N):
        self.id = torch.eye(4)
        self.dx = L/N

    def potencial(self, q):
        m = (q @ q) - q
        tr = q.diagonal(dim1=-1, dim2=-2).sum(dim=-1) - 1
        g = (.5*LAMBDA_P) * (m @ (2*q-self.id))
        return g.add_((.5*LAMBDA) * tr[..., None, None] * self.id)

    def fuerza(self, q, tau):
        a, H = fondo(tau)
        curva = 3*XI*H**2
        g = self.potencial(q)
        g.mul_(1/HSTAR**2).add_(q-X0*self.id, alpha=curva)
        lap = -6*q
        for axis in range(3):
            lap.add_(torch.roll(q, 1, axis)).add_(torch.roll(q, -1, axis))
        return lap.mul_(a*a/self.dx**2).add_(g, alpha=-a**4)


def cuantificar(q, tau, N):
    t = time.perf_counter()
    a, H = fondo(tau)
    campos = {str(G): medir(q, G) for G in (16, 8)}
    g = campos["16"]
    rms = np.sqrt(np.mean(np.sum((q-X0*np.eye(4, dtype=q.dtype))**2, axis=(-1,-2))))
    c = g["por_brecha"]["0.05"]
    print(f"tau={tau:4.2f} gap={g['gap_mean']:.4f} orden={g['orden']:.3f} "
          f"brutas={g['negativas_brutas']} resueltas={c['negativas']} "
          f"dudosas={c['indeterminadas']} ({time.perf_counter()-t:.1f} s)", flush=True)
    return {"tau": float(tau), "a": a, "ell": float(np.log(M_R/H)), "rms": float(rms),
            "a_mr_dx": a*M_R*L/N, "contornos": campos}


@torch.no_grad()
def correr(tag):
    N, seed, dt = FILAS[tag]
    s = Semilla(seed, TAUS)
    q = torch.from_numpy(s.construir(N, 0))
    p = torch.from_numpy(s.construir(N, 0, momento=True))
    motor = TensorQ(N)
    filas = []
    out = {"malla": N, "L": L, "semilla": seed, "dt": dt, "Hstar_kernel": HSTAR,
           "m_r_Hstar": M_R, "X0": X0, "filas": filas, "completo": False}
    for i, tau in enumerate(TAUS):
        if tag == "L":
            campo = s.construir(N, i)
        else:
            campo = q.numpy()
        if not np.isfinite(campo).all():
            raise FloatingPointError(f"Campo no finito en tau={tau}")
        filas.append(cuantificar(campo, tau, N))
        out["completo"] = i == len(TAUS)-1
        guardar(tag, out)
        if i+1 == len(TAUS) or dt is None:
            continue
        fuerza = motor.fuerza(q, tau)
        for j in range(round(.25/dt)):
            t = tau + j*dt
            p.add_(fuerza, alpha=.5*dt)
            q.add_(p, alpha=dt/fondo(t+.5*dt)[0]**2)
            fuerza = motor.fuerza(q, t+dt)
            p.add_(fuerza, alpha=.5*dt)


def controles():
    q = torch.tensor([[[[.25, .02, 0., 0.], [.02, .3, 0., 0.],
                        [0., 0., .2, 0.], [0., 0., 0., .27]]]], dtype=torch.float64)
    e = torch.tensor([[[[0., .3, 0., 0.], [.3, .1, 0., 0.],
                        [0., 0., -.2, 0.], [0., 0., 0., .2]]]], dtype=torch.float64)

    def V(u):
        m = u @ u - u
        return .25*LAMBDA*(u.diagonal(dim1=-1, dim2=-2).sum()-1)**2 + .25*LAMBDA_P*(m*m).sum()

    dh = 1e-6
    err = abs(float((V(q+dh*e)-V(q-dh*e))/(2*dh)-(TensorQ(64).potencial(q)*e).sum()))
    assert err < 1e-8, err
    out = {"error_gradiente": err}
    for es_par in (False, True):
        for N in (64, 96):
            for G in (16, 8):
                r = medir(sintetico(N, es_par), G)
                n = r["por_brecha"]["0.05"]["negativas"]
                assert n == (2*G if es_par else 0), (es_par, N, G, n)
                out[f"{'par' if es_par else 'vacio'}_N{N}_G{G}"] = r
    out["par_cerca_arista_N64_G16"] = medir(sintetico(64, True, cerca_arista=True), 16)
    guardar("controles", out)
    print("Controles de cuerda doble, vacío y gradiente verificados.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fila", choices=(*FILAS, "controles"))
    parser.add_argument("--hilos", type=int, default=5)
    opts = parser.parse_args()
    torch.set_num_threads(opts.hilos)
    torch.set_num_interop_threads(1)
    controles() if opts.fila == "controles" else correr(opts.fila)
