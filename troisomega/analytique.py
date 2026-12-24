"""Solution de reference de Cahill, pour valider le calcul numerique.

Ruban de largeur w a la surface d'un solide semi-infini, puissance
P(t) = Prms cos(2 omega t) :

  dT = Prms / (pi L k) * integrale_0^inf sin^2(x b) / ((x b)^2 sqrt(x^2 + q^2)) dx

avec b = w/2 et q^2 = 2 i omega / D (Cahill, Rev. Sci. Instrum. 61, 802, 1990).
La capacite thermique du ruban, presente dans le modele elements finis, est
ajoutee ensuite ; sa conduction laterale est negligee.
"""
from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np
from scipy.integrate import quad


def delta_T(p: SimpleNamespace, f: float, capacite_ruban: bool = True) -> complex:
    """Amplitude complexe (K) de l'oscillation de temperature moyenne a 2f."""
    b, omega = p.w / 2, 2 * math.pi * f
    q2b2 = 2j * omega / p.D_nano * b**2

    # Variables : x b = exp(u), l'integrande est alors lisse sur toutes les echelles
    def integrande(u):
        s = math.exp(u)
        return np.sinc(s / math.pi) ** 2 * s / np.sqrt(s * s + q2b2)

    bas = math.log(abs(q2b2)) / 2 - 25
    bornes = np.concatenate([np.linspace(bas, 0, 12), np.linspace(0, 9, 19)[1:]])
    integrale = sum(quad(integrande, a, c, complex_func=True, limit=2000)[0]
                    for a, c in zip(bornes[:-1], bornes[1:]))
    dT = p.Prms / (math.pi * p.L * p.k_nano) * integrale
    if capacite_ruban:
        C = p.rho_cu * p.Cp_cu * p.w * p.th * p.L
        dT = dT / (1 + 2j * omega * C * dT / p.Prms)
    return complex(dT)


def V3omega(p: SimpleNamespace, f: float) -> complex:
    """V3w = V0 beta dT / 2 (amplitude complexe, en V)."""
    return 0.5 * p.V0 * p.beta * delta_T(p, f)
