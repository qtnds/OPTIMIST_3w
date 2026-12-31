#!/usr/bin/env python3
"""Etude elements finis des deux rubans 3-omega (etroit et large), couche par couche.

Les plages viennent de approximation_troisomega/approximation_troisomega_result.csv.

    python optimisation_troisomega/main_opti.py SiC4H              une couche
    python optimisation_troisomega/main_opti.py                    toutes les couches
    python optimisation_troisomega/main_opti.py SiC4H --afficher   figures a l'ecran
    python optimisation_troisomega/main_opti.py --fin              maillage et figures plus fins (long)

Pour chaque couche :
  1. balayage de la largeur : S_kx,min (etroit) ou S_kx,max (large) sur la bande ;
  2. largeur retenue, ou le critere est tout juste tenu ;
  3. masse du ruban d'or, a la largeur retenue ;
  4. frequences f1 et f2, puis k_eff, kz et kx ;
  5. motif_3w_<couche>.yml et maillage en 3D (geometrie.py).
"""
from __future__ import annotations

import argparse
import csv
import importlib
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ICI = Path(__file__).resolve().parent
APPROX = ICI.parent / "approximation_troisomega"
sys.path[:0] = [str(ICI), str(APPROX)]
import fem  # noqa: E402
import geometrie  # noqa: E402
import modele  # noqa: E402

PLAGES = APPROX / "approximation_troisomega_result.csv"
RESULTATS = ICI / "resultats"

# ------------------------------------------------------------------- reglages
# Largeurs essayees, en multiples de la borne donnee par le CSV
BALAYAGE = {"etroit": (0.1, 0.25, 0.5, 0.7, 0.85, 1.0, 1.2, 1.5),     # x largeur_max
            "large": (0.6, 0.8, 0.9, 1.0, 1.2, 1.6, 2.4)}             # x largeur_min
N_FREQ = 11              # frequences par bande (impair : le milieu sert de fw)
EPS_MASSE = 0.01         # effet tolere de la masse de l'or
D_LAMBDA = 5.0           # f1 : d/lambda_z  > 5    (face arriere invisible, ~1 %)
L_LAMBDA = 4.7           # f1 : (L/2)/lambda_x > 4,7
XI_LIN = 0.18            # f2 : b/lambda_x <= 0,18 (pente fausse de 1 % au plus)
MARGE = 0.10             # f1 et f2 rentres de 10 % (en log) dans la fenetre lineaire
ALPHA_OR = 3.4e-3        # 1/K, coefficient de temperature de l'or massif
FIN = dict(finesse=120, raison=1.12)      # maillage avec --fin (normal : voir fem.py)
LORENZ = 2.44e-8         # W.ohm/K2, pour la conductivite thermique de l'or


# --------------------------------------------------------------------- calculs
def precision(ctx) -> float:
    """Precision de la largeur retenue."""
    return 5e-4 if ctx.fin else 5e-3


def _tache(args):
    return fem.resoudre(*args[0], **args[1])


def lancer(pool, *taches) -> list:
    return list(pool.map(_tache, taches))


def lire_plages(couche: str) -> dict:
    if not PLAGES.exists():
        raise SystemExit(f"{PLAGES} manque : lancer approximation_troisomega/main_approx.py")
    with open(PLAGES, encoding="utf-8") as f:
        lignes = {l["ruban"]: l for l in csv.DictReader(f) if l["couche"] == couche}
    if set(lignes) != {"etroit", "large"}:
        raise LookupError(f"absente de {PLAGES.name} : relancer main_approx.py sans nom de couche")
    if any(l["statut"] == "aucune solution" for l in lignes.values()):
        raise LookupError(f"aucune solution dans {PLAGES.name} ({lignes['etroit']['remarque']})")
    res = {}
    for nom, l in lignes.items():
        v = lambda c, l=l: float(l[c])
        res[nom] = SimpleNamespace(
            L=v("longueur_mm") * 1e-3, dH=v("epaisseur_or_retenue_nm") * 1e-9,
            w=(v("largeur_min_um") * 1e-6, v("largeur_max_um") * 1e-6),
            f=(v("f_puissance_min_Hz"), v("f_puissance_max_Hz")),
            Q=v("V1w_eff_V") * v("I_eff_mA") * 1e-3)        # W, amplitude de la puissance a 2w
    return res


def critere(ruban: str, S_kx: np.ndarray, opt) -> tuple[float, float, bool]:
    """(nombre qui decide, seuil, critere tenu)"""
    if ruban == "etroit":
        s = float(S_kx.min())
        return s, opt.S_etroit, s >= opt.S_etroit
    s = float(np.abs(S_kx).max())
    return s, opt.S_large, s <= opt.S_large


def etudier_ruban(pool, ruban, pl, ctx, dossier) -> dict:
    """Balaye la largeur, choisit, puis controle la masse de l'or."""
    ech, opt = ctx.ech, ctx.opt
    freqs = np.geomspace(*pl.f, N_FREQ)
    if ruban == "etroit":
        largeurs = sorted({max(pl.w[0], c * pl.w[1]) for c in BALAYAGE[ruban]})
    else:
        largeurs = sorted({min(pl.w[1], c * pl.w[0]) for c in BALAYAGE[ruban]})

    def cas(w, nom, **kw):
        return ((ech, w / 2, pl.L, pl.Q, freqs, opt.face_arriere, dossier / nom), kw)

    def mesurer(w, T):
        S_kx, S_kz = (fem.sensibilite(T, i, opt.signal) for i in (1, 2))
        s, seuil, tenu = critere(ruban, S_kx, opt)
        return SimpleNamespace(w=w, T=T[:, 0], S_kx=S_kx, S_kz=S_kz, s=s, seuil=seuil, tenu=tenu)

    T = lancer(pool, *(cas(w, f"{ruban}_{i}") for i, w in enumerate(largeurs)))
    points = [mesurer(w, t) for w, t in zip(largeurs, T)]
    res = dict(freqs=freqs, points=points, Q=pl.Q, L=pl.L, dH=pl.dH)

    # Etroit : plus grande largeur qui tient ; large : plus petite largeur qui tient
    ordre = points if ruban == "etroit" else points[::-1]
    if not ordre[0].tenu:
        return res | dict(retenu=None)
    k = next((i for i, q in enumerate(ordre) if not q.tenu), None)
    if k is None:
        retenu = ordre[-1]                    # le critere tient partout : bout du balayage
    else:
        bon, rate = ordre[k - 1], ordre[k]
        for _ in range(12):                   # dichotomie calculee, a 0,5 % pres (0,05 % avec --fin)
            if abs(bon.w / rate.w - 1) < precision(ctx):
                break
            t = np.clip((bon.seuil - bon.s) / (rate.s - bon.s), 0.1, 0.9)
            w = bon.w * (rate.w / bon.w) ** t
            essai = mesurer(w, lancer(pool, cas(w, f"{ruban}_retenu"))[0])
            bon, rate = (essai, rate) if essai.tenu else (bon, essai)
        retenu = bon

    # Masse de l'or : ruban maille avec son epaisseur, avec puis sans capacite
    rho = ctx.resistivite(pl.dH)[0]
    k_or = LORENZ * 293.15 / rho
    avec, sans = lancer(pool, *(
        cas(retenu.w, f"{ruban}_or{i}", metal=fem.Or(pl.dH, k_or, C), sensibilites=False)
        for i, C in enumerate((ctx.rub.CH, 1e-6 * ctx.rub.CH))))
    eps_total = np.abs(avec[:, 0] / retenu.T - 1)
    eps_masse = np.abs(avec[:, 0] / sans[:, 0] - 1)
    ok = eps_masse <= EPS_MASSE
    R0 = rho * pl.L / (retenu.w * pl.dH)
    V1 = np.sqrt(pl.Q * R0)
    return res | dict(
        retenu=retenu, eps_m=eps_total.max(), eps_masse=eps_masse.max(),
        f_haut_masse=freqs[-1] if ok.all() else (freqs[np.argmin(ok) - 1] if ok[0] else np.nan),
        T_reel=retenu.T.real.mean(), T_module=np.abs(retenu.T).mean(), R0=R0, V1w=V1,
        V3w=0.5 * ALPHA_OR * ctx.rub.rho_e / rho * V1 * np.abs(retenu.T).mean())


def extraire(pool, etroit, large, ctx, dossier) -> dict:
    """k_eff par la pente du ruban etroit, kz par le ruban large, kx = k_eff^2 / kz."""
    ech, opt = ctx.ech, ctx.opt
    C = ech.rho * ech.cp
    Dx, Dz = ech.kx / C, ech.kz / C
    b, L, Q = etroit["retenu"].w / 2, etroit["L"], etroit["Q"]
    # Fenetre ou Re(dT) est lineaire en ln f
    f_bas = max(Dz / (2 * np.pi * (ech.d / D_LAMBDA) ** 2),
                Dx / (2 * np.pi * (L / 2 / L_LAMBDA) ** 2))
    f_haut = Dx * XI_LIN**2 / (2 * np.pi * b**2)
    res = dict(f_bas=f_bas, f_haut=f_haut)

    # Ruban large : regime 1D, |dT| = Q / (2bL sqrt(w kz C)) et phase -45 deg
    T, fw, Bw = large["retenu"].T, large["freqs"], large["retenu"].w
    A2 = large["Q"] ** 2 / ((Bw * large["L"]) ** 2 * 2 * np.pi * fw * C)
    i = len(fw) // 2
    res |= dict(fw=fw[i], bande=fw, kz_module=A2 / np.abs(T) ** 2, kz_reel=A2 / (2 * T.real**2),
                phase=np.degrees(np.angle(T)), i=i)
    if f_haut <= f_bas:
        return res | dict(k_eff=np.nan, kx_module=np.nan, kx_reel=np.nan, f=None)

    f1, f2 = np.exp(np.log(f_bas) + np.array([MARGE, 1 - MARGE]) * np.log(f_haut / f_bas))
    f = np.unique(np.concatenate([np.geomspace(f_bas / 5, f_haut * 5, 21), [f1, f2]]))
    Tn = lancer(pool, ((ech, b, L, Q, f, opt.face_arriere, dossier / "extraction"),
                       dict(sensibilites=False)))[0][:, 0]
    r1, r2 = (Tn.real[np.argmin(abs(f - x))] for x in (f1, f2))
    k_eff = Q / (2 * np.pi * L) * np.log(f2 / f1) / (r1 - r2)
    return res | dict(f1=f1, f2=f2, f=f, T=Tn, k_eff=k_eff,
                      kx_module=k_eff**2 / res["kz_module"][i], kx_reel=k_eff**2 / res["kz_reel"][i])


# --------------------------------------------------------------------- sorties
def ecrire(chemin: Path, lignes: list[dict]) -> None:
    with open(chemin, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, lignes[0].keys())
        w.writeheader()
        w.writerows({c: f"{v:.5g}" if isinstance(v, float) else v for c, v in l.items()} for l in lignes)


def ligne_ruban(couche, ruban, r) -> dict:
    d = r["retenu"]
    x = lambda v: float(v) if d else ""
    rem = []
    if d is None:
        rem.append("aucune largeur essayee ne tient le critere")
    elif r["eps_masse"] > EPS_MASSE:
        rem.append("masse de l'or > 1 % : baisser la frequence haute" if r["f_haut_masse"] == r["f_haut_masse"]
                   else "masse de l'or > 1 % sur toute la bande")
    if d and r["eps_m"] > EPS_MASSE >= r["eps_masse"]:
        rem.append("eps_m > 1 % du a la conduction laterale de l'or, pas a sa masse")
    return {
        "couche": couche, "ruban": ruban,
        "largeur_retenue_um": x(d and d.w * 1e6), "S_kx_decision": x(d and d.s),
        "critere": ">=" if ruban == "etroit" else "<=", "seuil": float(r["points"][0].seuil),
        "S_kz_min": x(d and d.S_kz.min()), "S_kz_max": x(d and d.S_kz.max()),
        "f_courant_min_Hz": float(r["freqs"][0] / 2), "f_courant_max_Hz": float(r["freqs"][-1] / 2),
        "longueur_mm": r["L"] * 1e3, "epaisseur_or_nm": r["dH"] * 1e9, "puissance_mW": r["Q"] * 1e3,
        "dT_reel_moyen_K": x(d and r["T_reel"]), "dT_module_moyen_K": x(d and r["T_module"]),
        "R0_ohm": x(d and r["R0"]), "V1w_eff_V": x(d and r["V1w"]), "V3w_eff_uV": x(d and r["V3w"] * 1e6),
        "eps_m_pct": x(d and 100 * r["eps_m"]), "eps_masse_seule_pct": x(d and 100 * r["eps_masse"]),
        "f_courant_haute_masse_Hz": x(d and r["f_haut_masse"] / 2), "remarque": " ; ".join(rem),
    }


def ligne_k(couche, e, ech) -> dict:
    i, ok = e["i"], e["f"] is not None
    return {
        "couche": couche,
        "f1_courant_Hz": float(e["f1"] / 2) if ok else "", "f2_courant_Hz": float(e["f2"] / 2) if ok else "",
        "fw_courant_Hz": float(e["fw"] / 2), "phase_large_deg": float(e["phase"][i]),
        "k_eff": float(e["k_eff"]), "k_eff_impose": float(np.sqrt(ech.kx * ech.kz)),
        "kz_reel": float(e["kz_reel"][i]), "kz_module": float(e["kz_module"][i]), "kz_impose": float(ech.kz),
        "kx_reel": float(e["kx_reel"]), "kx_module": float(e["kx_module"]), "kx_impose": float(ech.kx),
        "remarque": "" if ok else "pas de fenetre lineaire (f1 > f2) : ruban plus etroit ou substrat plus epais",
    }


def main() -> int:
    couches = {f.stem.removeprefix("couche_"): f.stem for f in sorted(APPROX.glob("couche_*.py"))}
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("couches", nargs="*", metavar="COUCHE",
                    help="couches a etudier (defaut : toutes) : " + ", ".join(couches))
    ap.add_argument("--afficher", action="store_true", help="ouvre aussi les figures a l'ecran")
    ap.add_argument("--fin", action="store_true",
                    help="maillage 2 fois plus fin, largeur a 0,05 %% pres, figures en 600 dpi")
    args = ap.parse_args()
    choix = args.couches or list(couches)
    if inconnues := [c for c in choix if c not in couches]:
        ap.error(f"couche(s) inconnue(s) : {', '.join(inconnues)} (disponibles : {', '.join(couches)})")
    fem.compiler()
    import figures_opti

    RESULTATS.mkdir(exist_ok=True)
    t_rubans, t_k, echecs = [], [], []
    reglage = (FIN["finesse"], FIN["raison"]) if args.fin else (fem.FINESSE, fem.RAISON)
    with ProcessPoolExecutor(os.cpu_count(), initializer=fem.regler, initargs=reglage) as pool:
        for couche in choix:
            print(f"\n=== {couche} ===", flush=True)
            m = importlib.import_module(couches[couche])
            try:
                plages = lire_plages(couche)
                ctx = modele.dimensionner(m.ECHANTILLON, m.RUBAN, m.REGLAGES)["interne"]
                ctx.fin = args.fin
            except (LookupError, modele.PasDeSolution) as e:
                print(f"    ignoree : {e}")
                echecs.append(couche)
                continue
            dossier = RESULTATS / couche
            res = {}
            for ruban in ("etroit", "large"):
                r = res[ruban] = etudier_ruban(pool, ruban, plages[ruban], ctx, dossier / "calculs")
                nom, signe = ("S_kx,min", ">=") if ruban == "etroit" else ("S_kx,max", "<=")
                print(f"  ruban {ruban}   critere {nom} {signe} {r['points'][0].seuil:g}")
                for p in r["points"]:
                    print(f"    2b = {p.w * 1e6:8.3f} um   {nom} = {p.s:.4f}   {'oui' if p.tenu else 'non'}")
                l = ligne_ruban(couche, ruban, r)
                t_rubans.append(l)
                if r["retenu"]:
                    print(f"    -> 2b retenue = {r['retenu'].w * 1e6:.3f} um, dT = {r['T_module']:.3g} K, "
                          f"V3w = {r['V3w'] * 1e6:.3g} uV, masse de l'or : {100 * r['eps_masse']:.2f} %", flush=True)
                if l["remarque"]:
                    print(f"    ({l['remarque']})")
                ecrire(dossier / f"balayage_{ruban}.csv", [
                    {"largeur_um": p.w * 1e6, f"S_kx_{'min' if ruban == 'etroit' else 'max'}": p.s,
                     "S_kz_min": float(p.S_kz.min()), "S_kz_max": float(p.S_kz.max()),
                     "critere_tenu": "oui" if p.tenu else "non"} for p in r["points"]])
            extr = None
            if res["etroit"]["retenu"] and res["large"]["retenu"]:
                extr = extraire(pool, res["etroit"], res["large"], ctx, dossier / "calculs")
                l = ligne_k(couche, extr, ctx.ech)
                t_k.append(l)
                print("  conductivites (W/m/K)      obtenu   impose")
                for nom, cle in (("k_eff", "k_eff"), ("kz (partie reelle)", "kz_reel"),
                                 ("kz (module)", "kz_module"), ("kx (partie reelle)", "kx_reel"),
                                 ("kx (module)", "kx_module")):
                    print(f"    {nom:<22}{l[cle]:>8.2f} {l[cle.split('_')[0] + '_impose' if cle != 'k_eff' else 'k_eff_impose']:>8.2f}")
                if l["remarque"]:
                    print(f"    ({l['remarque']})")
            dpi = 600 if args.fin else 150
            figures_opti.tracer(couche, res, extr, ctx, dossier, garder=args.afficher, dpi=dpi)
            if extr:
                geometrie.sortir(couche, ctx.ech, *(SimpleNamespace(
                    w=r["retenu"].w, L=r["L"], dH=r["dH"], f=(r["freqs"][0], r["freqs"][-1]))
                    for r in (res["etroit"], res["large"])), dossier, dpi)

    if t_rubans:
        ecrire(ICI / "optimisation_rubans_result.csv", t_rubans)
        print(f"\nRubans retenus : {ICI / 'optimisation_rubans_result.csv'}")
    if t_k:
        ecrire(ICI / "optimisation_conductivites_result.csv", t_k)
        print(f"Conductivites  : {ICI / 'optimisation_conductivites_result.csv'}")
    print(f"Figures        : {RESULTATS}/<couche>/")
    if args.afficher:
        figures_opti.afficher()
    return 1 if echecs else 0


if __name__ == "__main__":
    sys.exit(main())
