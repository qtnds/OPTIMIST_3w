"""Figures de l'etude : A (S_kx et S_kz selon f), B (courbe de choix), C (conductivites)."""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["figure.max_open_warning"] = 0
BLEU, ROUGE, GRIS = "#1f5fa8", "#c8371e", "#777777"
TITRE = {"etroit": "ruban étroit", "large": "ruban large"}


def tracer(couche, res, extr, ctx, dossier: Path, garder=False, dpi=150) -> None:
    figs = {}
    for ruban, r in res.items():
        figs[f"A_{ruban}_sensibilites"] = _figure_a(couche, ruban, r)
        figs[f"B_{ruban}_choix"] = _figure_b(couche, ruban, r)
    if extr:
        figs["C_conductivites"] = _figure_c(couche, extr, ctx)
    for nom, fig in figs.items():
        fig.canvas.manager.set_window_title(f"{couche} - {nom}")
        fig.savefig(dossier / f"{nom}.png", dpi=dpi)
        if not garder:
            plt.close(fig)


def afficher() -> None:
    if plt.get_backend().lower() == "agg":
        print("Aucune fenetre possible (sudo apt install python3-tk) : ouvrir les PNG.")
    else:
        plt.show()


def _style(ax):
    ax.grid(True, which="both", color="#e6e6e6", lw=0.6)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)


def _figure_a(couche, ruban, r):
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.8), layout="constrained")
    couleurs = plt.cm.viridis(np.linspace(0, 0.88, len(r["points"])))
    f = r["freqs"]
    for p, c in zip(r["points"], couleurs):
        nom = f"{p.w * 1e6:.3g} µm" + ("" if p.tenu else "  (critère non tenu)")
        for ax, S in ((a, p.S_kx), (b, p.S_kz)):
            ax.semilogx(f, S, "-" if p.tenu else "--", color=c, lw=1.6, label=nom)
    if r["retenu"]:
        a.semilogx(f, r["retenu"].S_kx, color=ROUGE, lw=2.4, label=f"{r['retenu'].w * 1e6:.3g} µm  (retenue)")
        b.semilogx(f, r["retenu"].S_kz, color=ROUGE, lw=2.4)
    seuil = r["points"][0].seuil
    a.axhline(seuil, color="k", lw=1.2, ls=":", label=f"seuil {seuil:g}")
    if ruban == "large":
        a.axhline(-seuil, color="k", lw=1.2, ls=":")
    b.axhline(0.5, color="k", lw=1.2, ls=":")
    b.set_ylim(*(np.array([-0.06, 0.06]) + 0.5 if all(abs(p.S_kz - .5).max() < .055 for p in r["points"])
                 else (0, 0.8)))
    a.set(ylabel="S$_{kx}$", title=f"{couche}, {TITRE[ruban]} : sensibilité à k$_x$")
    b.set(ylabel="S$_{kz}$", title="Contrôle : S$_{kz}$ reste proche de 1/2")
    for ax in (a, b):
        ax.set_xlabel("Fréquence de la puissance f (Hz)")
        _style(ax)
    fig.legend(*a.get_legend_handles_labels(), title="Largeur 2b", loc="outside right upper", fontsize=9)
    return fig


def _figure_b(couche, ruban, r):
    fig, ax = plt.subplots(figsize=(7.4, 4.8), layout="constrained")
    w = np.array([p.w for p in r["points"]]) * 1e6
    s = np.array([p.s for p in r["points"]])
    seuil, nom = r["points"][0].seuil, "min" if ruban == "etroit" else "max"
    ax.semilogx(w, s, "o-", color=BLEU, lw=1.6, label=f"S$_{{kx,{nom}}}$ sur la bande de fréquence")
    ax.axhline(seuil, color="k", ls=":", lw=1.3, label=f"seuil {seuil:g}")
    if r["retenu"]:
        d = r["retenu"]
        bornes = (w[0], d.w * 1e6) if ruban == "etroit" else (d.w * 1e6, w[-1])
        ax.axvspan(*bornes, color=BLEU, alpha=0.08, lw=0, label="largeurs qui tiennent le critère")
        ax.plot(d.w * 1e6, d.s, "o", color=ROUGE, ms=10, label=f"retenue : 2b = {d.w * 1e6:.3g} µm")
    if ruban == "large":
        ax.set_yscale("log")
    ax.set_xticks(w, [f"{v:.3g}" for v in w], rotation=45)
    ax.minorticks_off()
    ax.set(xlabel="Largeur du ruban 2b (µm)", ylabel=f"S$_{{kx,{nom}}}$",
           title=f"{couche}, {TITRE[ruban]} : choix de la largeur")
    ax.legend(frameon=False)
    _style(ax)
    return fig


def _figure_c(couche, e, ctx):
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(14, 4.6), layout="constrained")
    if e["f"] is not None:
        f, T = e["f"], e["T"].real * 1e3
        i1, i2 = (int(np.argmin(abs(f - e[k]))) for k in ("f1", "f2"))
        droite = T[i1] + (T[i2] - T[i1]) * np.log(f / f[i1]) / np.log(f[i2] / f[i1])
        a.semilogx(f, droite, "--", color=GRIS, lw=1.3, label="droite passant par f1 et f2")
        a.semilogx(f, T, "o-", color=BLEU, ms=4, lw=1.5, label="Re(ΔT), éléments finis")
        a.plot(f[[i1, i2]], T[[i1, i2]], "o", color=ROUGE, ms=9, label="f1 et f2")
        a.axvspan(e["f_bas"], e["f_haut"], color=BLEU, alpha=0.08, lw=0, label="domaine linéaire")
        a.set_title(f"{couche}, ruban étroit : k$_{{eff}}$ = {e['k_eff']:.4g} W/m/K")
        a.legend(frameon=False, fontsize=9)
    a.set_ylabel("Re(ΔT) (mK)")
    fw = e["bande"]
    b.semilogx(fw, e["kz_reel"], "o-", color=BLEU, ms=4, label="partie réelle")
    b.semilogx(fw, e["kz_module"], "s--", color=ROUGE, ms=4, label="module")
    b.axhline(ctx.ech.kz, color="k", ls=":", lw=1.3, label="valeur imposée")
    b.set(ylabel="k$_z$ (W/m/K)", title="Ruban large : k$_z$ sur la bande")
    b.legend(frameon=False, fontsize=9)
    c.semilogx(fw, e["phase"], "o-", color=BLEU, ms=4, label="éléments finis")
    c.axhline(-45, color="k", ls=":", lw=1.3, label="conduction 1D : −45°")
    c.set(ylabel="phase de ΔT (°)", title="Ruban large : phase")
    c.legend(frameon=False, fontsize=9)
    for ax in (a, b, c):
        ax.set_xlabel("Fréquence de la puissance f (Hz)")
        _style(ax)
    return fig
