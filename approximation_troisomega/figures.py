"""Les 6 figures de dimensionnement_3omega.m, une par etape du calcul."""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

plt.rcParams["figure.max_open_warning"] = 0      # 6 figures par couche
ROSE, BLEU_CLAIR = (1, .75, .75), (.75, .8, 1)
NOMS = ["1_onde_thermique", "2_sensibilites", "3_masse_du_ruban", "4_epaisseur_or",
        "5_carte_dimensionnement", "6_epaisseur_finie"]


def tracer(couche: str, g: dict, dossier: Path, garder: bool = False) -> list:
    """Trace et enregistre les 6 figures ; garder=True les laisse ouvertes pour afficher()."""
    dossier.mkdir(parents=True, exist_ok=True)
    c = g["interne"]
    f = np.geomspace(c.opt.fmin, c.opt.fmax, 300)
    figs = [_onde(c, f), _sensibilites(c), _masse(c, f), _epaisseur(c, g), _carte(c, g, f), _finie(c)]
    for fig, nom in zip(figs, NOMS):
        fig.canvas.manager.set_window_title(f"{couche} - {nom}")
        fig.savefig(dossier / f"{nom}.png", dpi=150)
        if not garder:
            plt.close(fig)
    return figs


def afficher() -> None:
    """Ouvre toutes les figures ; bloque jusqu'a la fermeture des fenetres."""
    if plt.get_backend().lower() == "agg":
        print("Aucune fenetre possible (sudo apt install python3-tk) : ouvrir les PNG.")
    else:
        plt.show()


def _figure(titre, taille=(8, 5.4)):
    fig, ax = plt.subplots(figsize=taille, layout="constrained")
    ax.set_title(titre, fontsize=11)
    ax.grid(True, which="both", color="#e4e4e4", lw=0.6)
    ax.set_axisbelow(True)
    return fig, ax


def _onde(c, f):
    fig, ax = _figure("Étape 1 : la fréquence fixe la profondeur sondée λ = (D/ω$_H$)$^{1/2}$")
    ax.loglog(f, c.lam(c.Dz, f) * 1e6, "b-", lw=1.6, label="λ$_z$ (profondeur)")
    ax.loglog(f, c.lam(c.Dx, f) * 1e6, "r-", lw=1.6, label="λ$_x$ (latéral)",
              dashes=(6, 3) if c.Dx == c.Dz else (None, None))     # courbes confondues si isotrope
    ax.loglog(f, np.full_like(f, c.ech.d / c.opt.r_d * 1e6), "b--", lw=1, label=f"d / {c.opt.r_d:.3g}")
    ax.loglog(f, np.full_like(f, c.L / 2 / c.opt.r_L * 1e6), "r--", lw=1, label=f"(L/2) / {c.opt.r_L:.3g}")
    ax.axvline(c.f_lo, color="k", lw=1.2, label=f"f$_{{bas}}$ = {c.f_lo / 1e3:.3g} kHz")
    ax.axvspan(c.opt.fmin, c.f_lo, color=(.85, .85, .85), alpha=.5, lw=0, label="zone exclue")
    ax.set(xlabel="Fréquence de la puissance f (Hz)", ylabel="λ (µm)", xlim=(c.opt.fmin, c.opt.fmax))
    ax.legend(loc="lower left", fontsize=9)
    return fig


def _sensibilites(c):
    fig, ax = _figure(f"Étape 2 : régimes du ruban (signal {c.opt.signal}, substrat semi-infini)")
    ax.semilogx(c.xi, np.full_like(c.xi, .5), "b-", lw=1.6, label="S$_{kz}$ = 1/2")
    ax.semilogx(c.xi, c.S_kx, "r-", lw=1.6, label="S$_{kx}$")
    ax.semilogx(c.xi, c.S_C, "g-", lw=1.6, label="S$_C$ (capacité volumique)")
    ax.axvline(c.xi_n, color="r", ls="--", lw=1, label=f"ruban étroit : ξ ≤ {c.xi_n:.3g}")
    ax.axvline(c.xi_w, color="b", ls="--", lw=1, label=f"ruban large : ξ ≥ {c.xi_w:.3g}")
    ax.set(xlabel="ξ = b / λ$_x$", ylabel="sensibilité réduite  −∂ ln(signal) / ∂ ln p",
           xlim=(c.xi[0], c.xi[-1]), ylim=(-.05, .55))
    ax.legend(loc="center right", fontsize=9)
    return fig


def _masse(c, f):
    fig, ax = _figure("Étape 3 : la masse de l'or borne la fréquence par le haut")
    for h, coul in zip(sorted({c.rub.dH[0], np.mean(c.rub.dH), c.rub.dH[-1]}),
                       ("#0072BD", "#D95319", "#EDB120")):
        large = c.rub.CH * h / (c.C * c.lam(c.Dz, f))
        etroit = 2 * np.pi * f * c.rub.CH * h * 2 * c.xi_n * c.lam(c.Dx, f) * c.Fn / (np.pi * c.keff)
        ax.loglog(f, 100 * large, "-", color=coul, lw=1.5, label=f"large, d$_H$ = {h * 1e9:.0f} nm")
        ax.loglog(f, 100 * etroit, "--", color=coul, lw=1.5, label=f"étroit, d$_H$ = {h * 1e9:.0f} nm")
    ax.loglog(f, np.full_like(f, 100 * c.opt.err_masse), "k-", lw=1.2, label="erreur tolérée")
    ax.set(xlabel="Fréquence de la puissance f (Hz)", ylabel="erreur due à la masse de l'or (%)",
           xlim=(c.opt.fmin, c.opt.fmax))
    ax.legend(loc="upper left", fontsize=9)
    return fig


def _epaisseur(c, g):
    h, rub = c.epaisseurs, c.rub
    x, retenue = h * 1e9, g["epaisseur_or_retenue"] * 1e9
    r, bas, haut = c.resistivite(h)
    # incertitude sur R0 : dispersion de (p, R) et depot (dH +/- u_dH)
    epais, mince = h + rub.u_dH, np.maximum(h - rub.u_dH, 1e-9)
    r_bas = c.resistivite(epais)[1] / epais / (r / h)
    r_haut = c.resistivite(mince)[2] / mince / (r / h)
    u_R = (r_haut - r_bas) / 2
    col = lambda ruban, nom: np.array([getattr(p, ruban)[nom] for p in c.essais])

    fig, (a, b, d) = plt.subplots(1, 3, figsize=(13, 4.6), layout="constrained")
    a.fill_between(x, bas / rub.rho_e, haut / rub.rho_e, color=(.9, .75, .4), alpha=.5, lw=0)
    a.plot(x, r / rub.rho_e, "k-", lw=1.5, label="ρ / ρ$_0$ (bande : p, R)")
    a.plot(x, rub.rho_e / r, "m--", lw=1.5, label="α / α$_0$ (Matthiessen)")
    a.set(ylim=(0, 1.05 * np.max(haut / rub.rho_e)), ylabel="rapport à l'or massif",
          title=f"Effets de taille (λ$_e$ = {rub.lambda_e * 1e9:.1f} nm)")
    a.legend(loc="center right", fontsize=8)

    for ruban, coul, bande, nom in (("el_e", "r", ROSE, "étroit"), ("el_l", "b", BLEU_CLAIR, "large")):
        R0 = col(ruban, "R0")
        b.fill_between(x, R0 * r_bas, R0 * r_haut, color=bande, alpha=.5, lw=0)
        b.semilogy(x, R0, coul + "-", lw=1.5, label=f"{nom} (bande : incertitude)")
        b.semilogy(x, c.opt.Vmax**2 / col(ruban, "Q0"), coul + "--", lw=1.5,
                   label=f"{nom} : R$_0$ max admis par V$_{{max}}$")
        d.fill_between(x, col(ruban, "V1w"), col(ruban, "V_pire"), color=bande, alpha=.5, lw=0)
        d.plot(x, col(ruban, "V1w"), coul + "-", lw=1.5, label=f"{nom} (bande : pire cas)")
    b.set(ylabel="R$_0$ (Ω)", title="Résistance des rubans")
    b.legend(loc="upper right", fontsize=8)
    d.axhline(c.opt.Vmax, color="k", ls="--", lw=1.5, label="V$_{max}$")
    d.set(ylabel="V$_{1ω}$ efficace (V)",
          title=f"Choix : plus fine épaisseur sûre, d$_H$ = {retenue:.0f} nm" if rub.dH_impose is None
          else f"Épaisseur imposée, d$_H$ = {retenue:.0f} nm")
    d.legend(loc="center right", fontsize=8)
    d.annotate(f"u(R$_0$) = {100 * u_R[0]:.0f} % à {x[0]:.0f} nm,  {100 * u_R[-1]:.0f} % à {x[-1]:.0f} nm",
               (.98, .95), xycoords="axes fraction", ha="right", va="top", fontsize=8)
    for ax in (a, b, d):
        ax.set(xlabel="épaisseur d'or d$_H$ (nm)", xlim=(x[0], x[-1]))
        ax.grid(True, which="both", color="#e4e4e4", lw=0.6)
        ax.set_axisbelow(True)
    for ax in (b, d):
        ax.axvline(retenue, color="k", lw=1.5)
    return fig


def _carte(c, g, f):
    P, h = c.P, g["epaisseur_or_retenue"]
    fig, ax = _figure(f"Étape 5 : carte de dimensionnement (d$_H$ = {h * 1e9:.0f} nm)", (10, 5.4))
    ax.loglog(f, 2 * c.xi_n * c.lam(c.Dx, f) * 1e6, "r-", lw=1.6,
              label=f"2b = 2 × {c.xi_n:.3g} λ$_x$ (étroit en dessous)")
    ax.loglog(f, 2 * c.xi_w * c.lam(c.Dx, f) * 1e6, "b-", lw=1.6,
              label=f"2b = 2 × {c.xi_w:.3g} λ$_x$ (large au-dessus)")
    ax.loglog(f, np.full_like(f, c.rub.w_litho * 1e6), "k:", lw=1.2, label="lithographie")
    ax.axvline(c.f_lo, color="k", ls="--", lw=1.1, label="f$_{bas}$")
    ax.axvline(c.f_haut_large(h), color="k", ls="-.", lw=1.1,
               label=f"f$_{{haut}}$ (masse, d$_H$ = {h * 1e9:.0f} nm)")
    for (f1, f2), (w1, w2), coul, nom in ((P.fe, P.we, (1, .6, .6), "zone ruban étroit"),
                                          (P.fl, P.wl, (.6, .7, 1), "zone ruban large")):
        ax.add_patch(Rectangle((f1, w1 * 1e6), f2 - f1, (w2 - w1) * 1e6, facecolor=(*coul, .45),
                               edgecolor=tuple(.6 * k for k in coul), label=nom))
    ax.set(xlabel="Fréquence de la puissance f (Hz)", ylabel="largeur 2b (µm)",
           xlim=(c.opt.fmin, c.opt.fmax), ylim=(c.rub.w_litho / 3 * 1e6, c.ech.W * 1e6))
    ax.legend(loc="center left", bbox_to_anchor=(1, .5), fontsize=9)
    return fig


def _finie(c):
    ff = np.geomspace(c.f_lo / 3, min(c.opt.fmax, 3 * c.P.fl[1]), 40)
    fig, axes = plt.subplots(2, 1, figsize=(9, 6.6), sharex=True, layout="constrained")
    for ax, nom, w, bande in zip(axes, ("ruban étroit", "ruban large"),
                                 (c.we_max, c.wl_min), (c.P.fe, c.P.fl)):
        ax.axvspan(*bande, color=(.88, .88, .88), alpha=.5, lw=0, label="plage retenue")
        for face, style in (("isotherme", "-"), ("adiabatique", "--")):
            for param, coul in (("kz", "b"), ("kx", "r")):
                ax.semilogx(ff, c.S_fini(ff, w, face, param), coul + style, lw=1.4,
                            label=f"S$_{{{param}}}$ {face}")
        ax.set(ylim=(-.05, .8), xlim=(ff[0], ff[-1]), ylabel="sensibilité",
               title=f"Étape 6 : {nom}, 2b = {w * 1e6:.3g} µm, épaisseur finie")
        ax.grid(True, which="both", color="#e4e4e4", lw=0.6)
        ax.set_axisbelow(True)
    axes[0].legend(loc="center left", bbox_to_anchor=(1, .5), fontsize=9)
    axes[1].set_xlabel("Fréquence de la puissance f (Hz)")
    return fig
