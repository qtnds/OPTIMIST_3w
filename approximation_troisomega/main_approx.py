#!/usr/bin/env python3
"""Plages de frequence, largeur, longueur et epaisseur des rubans 3-omega, par couche.

    python approximation_troisomega/main_approx.py              toutes les couches
    python approximation_troisomega/main_approx.py SiC4H AlN    seulement celles-ci
    python approximation_troisomega/main_approx.py SiC4H --figures    + 6 figures (PNG)
    python approximation_troisomega/main_approx.py SiC4H --afficher   + fenetres a l'ecran
"""
import argparse
import csv
import importlib
import sys
from pathlib import Path

ICI = Path(__file__).resolve().parent
sys.path.insert(0, str(ICI))
import modele  # noqa: E402

RESULTAT = ICI / "approximation_troisomega_result.csv"
COLONNES = [
    "couche", "ruban", "statut", "longueur_mm",
    "epaisseur_or_min_nm", "epaisseur_or_max_nm", "epaisseur_or_retenue_nm",
    "largeur_min_um", "largeur_max_um",
    "f_courant_min_Hz", "f_courant_max_Hz", "f_puissance_min_Hz", "f_puissance_max_Hz",
    "R0_ohm", "V1w_eff_V", "I_eff_mA", "remarque",
]


def calculer(couche) -> tuple[list[dict], dict | None]:
    """Deux lignes de resultat (ruban etroit, ruban large) et le detail du calcul."""
    try:
        g = modele.dimensionner(couche.ECHANTILLON, couche.RUBAN, couche.REGLAGES)
    except modele.PasDeSolution as e:
        return [{"couche": couche.NOM, "ruban": r, "statut": "aucune solution", "remarque": str(e)}
                for r in ("etroit", "large")], None
    res = []
    for nom in ("etroit", "large"):
        r = g[nom]
        remarques = [r["remarque"]] if r["remarque"] else []
        if not g["epaisseur_admise"]:
            remarques.append("l'epaisseur imposee ne tient pas tous les criteres")
        nombres = {
            "longueur_mm": g["longueur"] * 1e3,
            "epaisseur_or_min_nm": g["epaisseur_or"][0] * 1e9,
            "epaisseur_or_max_nm": g["epaisseur_or"][1] * 1e9,
            "epaisseur_or_retenue_nm": g["epaisseur_or_retenue"] * 1e9,
            "largeur_min_um": r["largeur"][0] * 1e6, "largeur_max_um": r["largeur"][1] * 1e6,
            "f_courant_min_Hz": r["f_courant"][0], "f_courant_max_Hz": r["f_courant"][1],
            "f_puissance_min_Hz": r["f_puissance"][0], "f_puissance_max_Hz": r["f_puissance"][1],
            "R0_ohm": r["R0"], "V1w_eff_V": r["V1w"], "I_eff_mA": r["I"] * 1e3,
        }
        critere_rate = "non tenu" in r["remarque"] or not g["epaisseur_admise"]
        res.append({"couche": couche.NOM, "ruban": nom,
                    "statut": "a verifier" if critere_rate else "ok",
                    **{c: f"{v:.5g}" for c, v in nombres.items()},
                    "remarque": " ; ".join(remarques)})
    return res, g


def main() -> int:
    disponibles = {f.stem.removeprefix("couche_"): f.stem for f in sorted(ICI.glob("couche_*.py"))}
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("couches", nargs="*", metavar="COUCHE",
                    help="couches a calculer (defaut : toutes) : " + ", ".join(disponibles))
    ap.add_argument("--figures", action="store_true",
                    help="enregistre les 6 figures de chaque couche dans figures/<couche>/")
    ap.add_argument("--afficher", action="store_true", help="ouvre aussi les figures a l'ecran")
    args = ap.parse_args()
    choix = args.couches or list(disponibles)
    if inconnues := [c for c in choix if c not in disponibles]:
        ap.error(f"couche(s) inconnue(s) : {', '.join(inconnues)} (disponibles : {', '.join(disponibles)})")

    resultats, details = [], {}
    for c in choix:
        lignes, details[c] = calculer(importlib.import_module(disponibles[c]))
        resultats += lignes
    with open(RESULTAT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, COLONNES)
        w.writeheader()
        w.writerows(resultats)

    print(f"{'couche':<11}{'ruban':<8}{'largeur (um)':<18}{'f courant (Hz)':<22}"
          f"{'L (mm)':<8}{'or (nm)':<14}")
    for l in resultats:
        if l["statut"] == "aucune solution":
            print(f"{l['couche']:<11}{l['ruban']:<8}aucune solution : {l['remarque']}")
            continue
        largeur = f"{float(l['largeur_min_um']):.3g} - {float(l['largeur_max_um']):.4g}"
        freq = f"{float(l['f_courant_min_Hz']):.4g} - {float(l['f_courant_max_Hz']):.4g}"
        epais = f"{float(l['epaisseur_or_min_nm']):.0f} - {float(l['epaisseur_or_max_nm']):.0f}"
        print(f"{l['couche']:<11}{l['ruban']:<8}{largeur:<18}{freq:<22}{l['longueur_mm']:<8}{epais:<14}{l['remarque']}")
    print(f"\nResultat complet : {RESULTAT}")

    if args.figures or args.afficher:
        import figures
        for c, detail in details.items():
            if detail is not None:
                figures.tracer(c, detail, ICI / "figures" / c, garder=args.afficher)
        print(f"Figures : {ICI / 'figures'}")
        if args.afficher:
            figures.afficher()
    return 0


if __name__ == "__main__":
    sys.exit(main())
