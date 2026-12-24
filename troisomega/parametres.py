"""Lecture de la configuration et grandeurs derivees."""
from __future__ import annotations

import math
import tomllib
from pathlib import Path
from types import SimpleNamespace

import numpy as np


def lire(chemin: str | Path) -> SimpleNamespace:
    """Lit un fichier TOML et renvoie cfg.physique, cfg.maillage, cfg.temps, ..."""
    with open(chemin, "rb") as f:
        brut = tomllib.load(f)
    cfg = SimpleNamespace(**{nom: SimpleNamespace(**bloc) for nom, bloc in brut.items()})
    _deriver(cfg.physique)
    _verifier(cfg)
    return cfg


def _deriver(p: SimpleNamespace) -> None:
    p.J0 = p.I0 / (p.w * p.th)               # A/m2, amplitude de la densite de courant
    p.R0 = p.rho_ref * p.L / (p.w * p.th)    # ohm, resistance nominale
    p.V0 = p.I0 * p.R0                       # V, tension nominale
    p.Prms = p.I0**2 * p.R0 / 2              # W, puissance moyenne
    p.D_nano = p.k_nano / (p.rho_nano * p.Cp_nano)   # m2/s


def _verifier(cfg: SimpleNamespace) -> None:
    p, m, t, b = cfg.physique, cfg.maillage, cfg.temps, cfg.balayage
    if not 0 <= t.debut_fft < t.N or int(t.N) != t.N or int(t.debut_fft) != t.debut_fft:
        raise ValueError("temps : il faut des entiers 0 <= debut_fft < N")
    if t.pas_par_periode < 16:
        raise ValueError("temps : pas_par_periode doit valoir au moins 16")
    if m.ordre not in (1, 2):
        raise ValueError("maillage : ordre vaut 1 ou 2")
    if cfg.calcul.solveur not in ("direct", "iteratif"):
        raise ValueError('calcul : solveur vaut "direct" ou "iteratif"')
    if p.d <= p.w / 2:
        raise ValueError("physique : d doit depasser w/2 (epaisseur de la couche infinie)")
    if m.rayon_infini <= max(3 * p.w, p.d):
        raise ValueError("maillage : rayon_infini doit depasser la taille de l'echantillon")
    if t.pas_par_periode % cfg.paraview.images_par_periode:
        raise ValueError("paraview : images_par_periode doit diviser pas_par_periode")
    freqs = frequences(cfg)
    for nom in ("f1", "f2"):
        if not np.any(np.isclose(freqs, getattr(b, nom), rtol=1e-6, atol=0)):
            raise ValueError(f"balayage : {nom} ne fait pas partie des frequences calculees")


def frequences(cfg: SimpleNamespace) -> np.ndarray:
    """Equivalent de 10^{range(-6,1,4)}."""
    b = cfg.balayage
    n = round((b.exposant_max - b.exposant_min) * b.points_par_decade) + 1
    return 10.0 ** np.linspace(b.exposant_min, b.exposant_max, n)


def profondeur_penetration(p: SimpleNamespace, f: float) -> float:
    """Longueur de diffusion |1/q| = sqrt(D / 2w) pour une source a 2f."""
    return math.sqrt(p.D_nano / (2 * 2 * math.pi * f))