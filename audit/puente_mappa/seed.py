"""Semilla lineal U67c y escalas del campo Q en unidades de H_*."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import resample
from scipy.optimize import brentq

L = 64.
MU, XI = .30, .25
HSTAR_GEV, F = 1.75e13, .5 * 1.07e15
LAMBDA, LAMBDA_P = .8, .48
X0 = brentq(lambda x: 1.6 * (4*x-1) + .96*(x*x-x)*(2*x-1), .1, .4)
HSTAR = np.sqrt(-.5 * LAMBDA_P * (6 * X0**2 - 6 * X0 + 1)) / MU
M_R = np.sqrt(.24) / HSTAR
EXPO = 3 - 2*np.sqrt(9/4 - 3*XI + MU**2)
SQRT2 = np.sqrt(2.)


def fondo(tau):
    a = (tau / 2)**2
    return a, a**(-1.5)


def transferencia(k, taus):
    """Evolución lineal de U67c, derivada respecto a ln a."""
    k = np.asarray(k)
    n = len(k)

    def funcion(loga, y):
        g, dg = y.reshape(2, n)
        freq = k**2 * np.exp(loga) + 3*XI - MU**2 * np.exp(3*loga)
        return np.concatenate((dg, -1.5*dg - freq*g))

    tiempos = np.log(fondo(np.asarray(taus))[0])
    sol = solve_ivp(funcion, (0, tiempos[-1]), np.r_[np.ones(n), np.zeros(n)],
                    t_eval=tiempos, rtol=2e-8, atol=1e-10, method="DOP853")
    if not sol.success:
        raise RuntimeError(sol.message)
    g, v = sol.y.reshape(2, n, len(tiempos))
    return g, v


def matriz_traceless(f):
    b = np.zeros((9, 4, 4))
    for j in range(3):
        peso = np.sqrt((j+1)*(j+2))
        b[j, range(j+1), range(j+1)] = 1/peso
        b[j, j+1, j+1] = -(j+1)/peso
    for i, (x, y) in enumerate(zip(*np.triu_indices(4, 1)), 3):
        b[i, x, y] = b[i, y, x] = 1/SQRT2
    return (f @ b.reshape(9, 16)).reshape(*f.shape[:3], 4, 4)


class Semilla:
    def __init__(self, seed, taus):
        self.M = 32
        self.taus = np.asarray(taus)
        k = 2*np.pi*np.fft.fftfreq(self.M, d=L/self.M)
        k_r = 2*np.pi*np.fft.rfftfreq(self.M, d=L/self.M)
        magnitudes = np.sqrt(k[:, None, None]**2 + k[None, :, None]**2 + k_r[None, None, :]**2)
        self.mascara = (magnitudes > 0) & (magnitudes <= 1)
        ks, self.indices = np.unique(magnitudes[self.mascara], return_inverse=True)
        self.modos, self.velocidades = transferencia(ks, self.taus)
        a = fondo(self.taus)[0]
        self.velocidades *= a[None, :]**1.5
        ruido = np.random.default_rng(seed).standard_normal((self.M, self.M, self.M, 9))
        z = np.fft.rfftn(ruido, axes=(0, 1, 2))
        p = 2*np.pi**2 * (HSTAR_GEV / (2*np.pi*F))**2 * ks**(EXPO-3)
        self.inicial = z[self.mascara] * np.sqrt(p[self.indices, None] * (self.M/L)**3)

    def construir(self, N, i, momento=False):
        z = np.zeros((*self.mascara.shape, 9), dtype=complex)
        factores = self.velocidades if momento else self.modos
        z[self.mascara] = self.inicial * factores[self.indices, i, None]
        campo = np.fft.irfftn(z, (self.M,)*3, axes=(0, 1, 2)).astype(np.float32)
        for ax in range(3):
            campo = resample(campo, N, axis=ax)
        q = matriz_traceless(campo).astype(np.float32)
        if not momento:
            q += X0 * np.eye(4, dtype=np.float32)
        return np.ascontiguousarray(q)
