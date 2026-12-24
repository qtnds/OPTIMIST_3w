#!/usr/bin/env python3
"""Methode 3-omega : Gmsh -> Elmer FEM -> FFT -> conductivite thermique.

    python main.py                                calcul complet, 11 frequences
    python main.py --config config/rapide.toml    essai court
    python main.py --etapes analyse               refait seulement FFT et figures
"""
import argparse
import shutil
import sys
import time
from pathlib import Path

from troisomega import analyse, calcul, maillage, parametres

RACINE = Path(__file__).resolve().parent
ETAPES = ("maillage", "calcul", "analyse")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", type=Path, default=RACINE / "config" / "tutoriel.toml")
    ap.add_argument("--sortie", type=Path, help="dossier de sortie (defaut : resultats/<nom de la config>)")
    ap.add_argument("--etapes", default=",".join(ETAPES),
                    help="etapes a executer, separees par des virgules (defaut : toutes)")
    args = ap.parse_args()

    etapes = args.etapes.split(",")
    if inconnues := set(etapes) - set(ETAPES):
        ap.error(f"etape(s) inconnue(s) : {', '.join(sorted(inconnues))}")
    cfg = parametres.lire(args.config)
    sortie = (args.sortie or RACINE / "resultats" / args.config.stem).resolve()
    requis = {"maillage": "ElmerGrid", "calcul": "ElmerSolver"}
    for etape in etapes:
        if etape in requis and not shutil.which(requis[etape]):
            sys.exit(f"{requis[etape]} introuvable : lancer ./setup.sh puis 'source env.sh'")

    freqs = parametres.frequences(cfg)
    dossier_maillage = sortie / "maillage" / "maillage"
    debut = time.perf_counter()

    if "maillage" in etapes:
        print("[1] Geometrie et maillage (Gmsh)", flush=True)
        maillage.generer(cfg, sortie / "maillage")
        print("    {} noeuds, {} elements".format(*maillage.taille(dossier_maillage)), flush=True)
    if "calcul" in etapes:
        print("[2] Resolution electrothermique (Elmer)", flush=True)
        calcul.balayage(cfg, freqs, dossier_maillage, sortie / "calculs")
    if "analyse" in etapes:
        print("[3] FFT et conductivite (Python)\n", flush=True)
        analyse.analyser(cfg, freqs, sortie / "calculs", sortie)
    print(f"Termine en {time.perf_counter() - debut:.0f} s. Resultats : {sortie}")
    return 0


if __name__ == "__main__":
    sys.exit(main())