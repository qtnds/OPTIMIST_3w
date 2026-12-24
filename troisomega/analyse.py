"""Etape 3 : FFT de la tension, extraction de V3w puis de la conductivite."""
from __future__ import annotations

import csv
import math
from pathlib import Path
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from . import calcul


def harmoniques(t: np.ndarray, signal: np.ndarray, cfg: SimpleNamespace, n_max: int = 5) -> np.ndarray:
    """Amplitudes complexes c[n] : signal = somme des Re(c[n] exp(i n w t)).

    La FFT porte sur un nombre entier de periodes, a pas constant : il n'y a
    donc pas de fuite spectrale et aucune fenetre n'est necessaire.
    """
    T = cfg.temps
    n_per = T.N - T.debut_fft
    n = n_per * T.pas_par_periode
    if len(signal) != T.N * T.pas_par_periode:
        raise ValueError(f"{len(signal)} pas de temps lus, {T.N * T.pas_par_periode} attendus")
    # Derniers n points : t = debut + dt ... N/f. On les fait tourner d'un cran pour
    # que le premier echantillon soit celui de phase nulle.
    c = np.fft.rfft(np.roll(signal[-n:], 1)) / n
    c[1:] *= 2
    return c[np.arange(n_max + 1) * n_per]


def conductivite(p: SimpleNamespace, f1: float, f2: float, v1: float, v2: float) -> float:
    """k = -Prms V0 beta / (4 pi L) * ln(f2/f1) / (V3w(f2) - V3w(f1))"""
    return -p.Prms * p.V0 * p.beta / (4 * math.pi * p.L) * math.log(f2 / f1) / (v2 - v1)


def analyser(cfg: SimpleNamespace, freqs: np.ndarray, racine: Path, sortie: Path) -> dict:
    p, b = cfg.physique, cfg.balayage
    lignes, v3 = [], []
    for f in freqs:
        s = calcul.lire_scalaires(racine / calcul.nom_cas(f))
        V = harmoniques(s["t"], s["V"], cfg)
        dT = harmoniques(s["t"], s["dT"], cfg)[2]
        v3.append(V[3])
        lignes.append({
            "f_Hz": f, "V1w_reel_V": V[1].real,
            "V3w_reel_V": V[3].real, "V3w_imag_V": V[3].imag, "V3w_module_V": abs(V[3]),
            "dT2w_reel_K": dT.real, "dT2w_imag_K": dT.imag,
        })
    v3 = np.array(v3)

    sortie.mkdir(parents=True, exist_ok=True)
    with open(sortie / "V3omega.csv", "w", newline="") as fic:
        w = csv.DictWriter(fic, lignes[0].keys())
        w.writeheader()
        w.writerows({c: f"{v:.8e}" for c, v in l.items()} for l in lignes)

    # k vient de la partie reelle (en phase avec le courant)
    i1, i2 = (int(np.argmin(np.abs(np.log(freqs / f)))) for f in (b.f1, b.f2))
    k = conductivite(p, freqs[i1], freqs[i2], v3[i1].real, v3[i2].real)
    res = {"k_impose": p.k_nano, "k_elmer": k, "ecart_pct": 100 * (k / p.k_nano - 1),
           "f1": freqs[i1], "f2": freqs[i2]}
    texte = (f"Conductivite imposee dans le modele : {p.k_nano:.4f} W/(m.K)\n"
             f"Conductivite par la methode 3-omega : {k:.4f} W/(m.K)  ({res['ecart_pct']:+.2f} %)\n"
             f"Frequences utilisees                : f1 = {res['f1']:g} Hz, f2 = {res['f2']:g} Hz\n")
    (sortie / "conductivite.txt").write_text(texte)
    print(texte)

    _figure_v3(cfg, freqs, v3, sortie / "V3omega.png")
    _figure_signaux(cfg, freqs[i2], racine, sortie / "signaux.png")
    return res


BLEU, ORANGE, GRIS = "#1f5fa8", "#c8501e", "#777777"


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(True, color="#e6e6e6", lw=0.7)
    ax.set_axisbelow(True)


def _figure_v3(cfg, freqs, v3, chemin):
    b = cfg.balayage
    fig, ax = plt.subplots(figsize=(7.2, 4.6), layout="constrained")
    _style(ax)
    ax.plot(freqs, 1e4 * v3.real, "o-", color=BLEU, ms=5, lw=1.4)
    ax.axvspan(b.f1, b.f2, color=BLEU, alpha=0.06, lw=0)
    ax.annotate("plage utilisée pour k", (math.sqrt(b.f1 * b.f2), 0.03),
                xycoords=("data", "axes fraction"), ha="center", color=BLEU, fontsize=9)
    ax.set(xscale="log", xlabel="Fréquence du courant f (Hz)",
           ylabel="Tension 3ω en phase, Re V$_{3ω}$ (10$^{-4}$ V)")
    fig.savefig(chemin, dpi=200)
    plt.close(fig)


def _figure_signaux(cfg, f, racine, chemin):
    s = calcul.lire_scalaires(racine / calcul.nom_cas(f))
    t = s["t"] * f
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.4), sharex=True, layout="constrained")
    V = harmoniques(s["t"], s["V"], cfg)
    reste = s["V"] - np.real(V[1] * np.exp(2j * np.pi * t))
    v3 = np.real(V[3] * np.exp(6j * np.pi * t))
    axes[0].plot(t, 1e3 * s["V"], color=BLEU)
    axes[0].set_ylabel("V (mV)")
    axes[1].plot(t, s["dT"], color=ORANGE)
    axes[1].set_ylabel("ΔT moyen\ndu ruban (K)")
    axes[2].plot(t, 1e3 * reste, color=BLEU, label="V sans le fondamental")
    axes[2].plot(t, 1e3 * v3, "--", color=GRIS, label="composante 3ω")
    axes[2].set(xlabel=f"Temps (périodes du courant), f = {f:g} Hz", ylabel="(mV)")
    axes[2].margins(y=0.35)
    axes[2].legend(frameon=False, ncols=2, loc="upper right")
    for ax in axes:
        _style(ax)
        ax.axvspan(cfg.temps.debut_fft, cfg.temps.N, color=GRIS, alpha=0.08, lw=0)
    axes[0].set_title("Zone grisée : périodes utilisées par la FFT", loc="left", fontsize=10)
    fig.savefig(chemin, dpi=200)
    plt.close(fig)