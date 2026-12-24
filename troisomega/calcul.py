"""Etape 2 : resolution electrothermique avec Elmer FEM, une simulation par frequence."""
from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

import numpy as np

MODELE = Path(__file__).resolve().parent.parent / "elmer" / "case.sif.modele"
BIBLIOTHEQUE = MODELE.with_name("factorisation.so")

SOLVEURS = {
    # Une seule factorisation (UMFPACK), puis une descente-remontee par iteration
    "direct": """Linear System Solver = Direct
  Linear System Direct Method = UMFPACK""",
    # Pour les tres gros maillages, quand la factorisation ne tient plus en memoire
    "iteratif": """Linear System Solver = Iterative
  Linear System Iterative Method = BiCGStabl
  BiCGstabl polynomial degree = 4
  Linear System Preconditioning = ILU0
  Linear System Max Iterations = 2000
  Linear System Convergence Tolerance = 1.0e-8
  Linear System Residual Output = 0""",
}

PARAVIEW = """Solver 5
  Exec Solver = After Timestep
  Exec Intervals = {intervalle}
  Equation = "Champs 3D"
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Output File Name = "champs"
  Vtu Format = Logical True
  Vtu Time Collection = Logical True
  Single Precision = Logical False
  Save Geometry Ids = Logical True
End
"""


def nom_cas(f: float) -> str:
    return f"f_{f:.3e}Hz"


def ecrire_cas(cfg: SimpleNamespace, f: float, maillage: Path, dossier: Path) -> Path:
    """Remplit le modele case.sif pour la frequence f."""
    p, t, f = cfg.physique, cfg.temps, float(f)   # float : pas de np.float64 dans le .sif
    dossier.mkdir(parents=True, exist_ok=True)
    for ancien in [*dossier.glob("maillage/champs*"), *dossier.glob("scalaires.dat*")]:
        ancien.unlink()

    sortie = ""
    if any(math.isclose(f, g, rel_tol=1e-6) for g in cfg.paraview.frequences):
        sortie = PARAVIEW.format(intervalle=t.pas_par_periode // cfg.paraview.images_par_periode)

    champs = {nom: repr(float(v)) for nom, v in vars(p).items()}
    champs |= {
        "dossier_maillage": os.path.relpath(maillage.parent, dossier),
        "nom_maillage": maillage.name,
        "pas_par_periode": t.pas_par_periode,
        "N": t.N,
        "n_pas": t.N * t.pas_par_periode,
        "dt": repr(1.0 / (f * t.pas_par_periode)),
        "omega": repr(2 * math.pi * f),
        # -Prms/2 reparti dans le volume du demi-ruban
        "source_moyenne": repr(-(p.Prms / 2) / (p.w / 2 * p.th * p.L)),
        "solveur_chaleur": SOLVEURS[cfg.calcul.solveur],
        "tolerance": repr(cfg.calcul.tolerance_couplage),
        "sortie_paraview": sortie,
    }
    texte = re.sub(r"@(\w+)@", lambda m: str(champs[m.group(1)]), MODELE.read_text())
    (dossier / "case.sif").write_text(texte)
    return dossier


def lancer(dossier: Path) -> float:
    """Execute ElmerSolver dans `dossier`, renvoie la duree en secondes."""
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    debut = time.perf_counter()
    journal = dossier / "elmer.log"
    with open(journal, "w") as f:
        r = subprocess.run(["ElmerSolver", "case.sif"], cwd=dossier, env=env,
                           stdout=f, stderr=subprocess.STDOUT)
    texte = journal.read_text(errors="replace")
    if r.returncode or "ALL DONE" not in texte:
        fin = "\n".join(texte.splitlines()[-8:])
        raise RuntimeError(f"ElmerSolver a echoue, voir {journal}\n{fin}")
    return time.perf_counter() - debut


def balayage(cfg: SimpleNamespace, freqs: np.ndarray, maillage: Path, racine: Path) -> None:
    """Lance toutes les frequences, plusieurs a la fois (calculs independants)."""
    if not BIBLIOTHEQUE.exists():
        raise FileNotFoundError(f"{BIBLIOTHEQUE} manque : relancer ./setup.sh")
    n = cfg.calcul.processus or os.cpu_count() or 1
    n = min(n, len(freqs))
    print(f"    {len(freqs)} frequences, {n} simulation(s) en parallele", flush=True)
    cas = {f: ecrire_cas(cfg, f, maillage, racine / nom_cas(f)) for f in freqs}
    for d in cas.values():      # copie locale : Elmer n'accepte pas d'espace dans un chemin
        shutil.copy(BIBLIOTHEQUE, d)
    with ThreadPoolExecutor(n) as pool:
        taches = {pool.submit(lancer, d): f for f, d in cas.items()}
        try:
            for i, tache in enumerate(as_completed(taches), 1):
                print(f"    [{i}/{len(freqs)}] f = {taches[tache]:.1e} Hz : "
                      f"{tache.result():.0f} s", flush=True)
        except BaseException:
            pool.shutdown(wait=False, cancel_futures=True)
            raise


def lire_scalaires(dossier: Path) -> dict[str, np.ndarray]:
    """Lit t, V(t) et l'echauffement moyen du ruban dT(t) ecrits par SaveScalars."""
    noms = (dossier / "scalaires.dat.names").read_text().splitlines()
    colonnes = [m.group(2) for l in noms if (m := re.match(r"\s*(\d+):\s*(.+)", l))]
    donnees = np.loadtxt(dossier / "scalaires.dat", ndmin=2)

    def colonne(*mots):
        i = [k for k, c in enumerate(colonnes) if all(m in c for m in mots)]
        if len(i) != 1:
            raise RuntimeError(f"Colonne {mots} introuvable dans {dossier}/scalaires.dat.names")
        return donnees[:, i[0]]

    return {"t": colonne("time"), "V": colonne("boundary int mean", "potential"),
            "dT": colonne("int mean", "temperature")}
