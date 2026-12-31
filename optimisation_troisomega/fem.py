"""Modele elements finis 2D d'un ruban 3-omega : maillage Gmsh, resolution Elmer.

Coupe perpendiculaire au ruban, moitie droite (x = 0 : plan de symetrie) :

    y=dH  +----+                      or, seulement pour le controle de la masse
    y=0   +----+------------------+   flux Q / (2 b L) sur 0 < x < b
          |   substrat (kx, kz)   |   cote droit : bord de l'echantillon, adiabatique
    y=-d  +-----------------------+   face arriere : isotherme ou adiabatique
         0     b                 W/2

La frequence est partout celle de la PUISSANCE (2 x celle du courant).
"""
from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import gmsh
import numpy as np

SOURCE = Path(__file__).resolve().with_name("chaleur_harmonique.F90")
MODULE = SOURCE.with_suffix(".so")
PERT = 0.01                       # perturbation relative de kx puis de kz
RAISON = 1.25                     # croissance des mailles
FINESSE = 60                      # plus petite maille = min(b, lambda) / FINESSE


def regler(finesse: float, raison: float) -> None:
    """Change la finesse du maillage (option --fin de main_opti.py)."""
    global FINESSE, RAISON
    FINESSE, RAISON = finesse, raison


@dataclass
class Or:
    """Ruban d'or maille avec son epaisseur."""
    dH: float
    k: float
    C: float


def compiler() -> None:
    """Compile le solveur Fortran si besoin."""
    for outil in ("ElmerSolver", "ElmerGrid", "elmerf90"):
        if not shutil.which(outil):
            raise SystemExit(f"{outil} introuvable : lancer ./setup.sh puis 'source env.sh'")
    if MODULE.exists() and MODULE.stat().st_mtime >= SOURCE.stat().st_mtime:
        return
    r = subprocess.run(["elmerf90", SOURCE.name, "-o", MODULE.name], cwd=SOURCE.parent,
                       capture_output=True, text=True)
    if r.returncode or not MODULE.exists():
        raise SystemExit(f"Compilation de {SOURCE.name} impossible :\n{r.stdout}{r.stderr}")


def _progression(longueur: float, h: float) -> tuple[int, float]:
    """Nombre de mailles et raison exacte pour partir de h avec une raison <= RAISON."""
    n = max(2, int(np.ceil(np.log(1 + longueur * (RAISON - 1) / h) / np.log(RAISON))))
    if n * h >= longueur:
        return n, 1.0
    a, b = 1 + 1e-9, RAISON * 1.0001
    for _ in range(80):
        q = (a + b) / 2
        a, b = (q, b) if h * (q**n - 1) / (q - 1) < longueur else (a, q)
    return n, q


def mailler(ech, b: float, f_max: float, dossier: Path, metal: Or | None = None) -> None:
    """Maillage quadratique, resserre pres du ruban et de son bord."""
    C = ech.rho * ech.cp
    lx, lz = (np.sqrt(k / C / (2 * np.pi * f_max)) for k in (ech.kx, ech.kz))
    hx, hz = min(b, lx) / FINESSE, min(b * np.sqrt(ech.kz / ech.kx), lz, ech.d) / FINESSE
    xs, ys = [0.0, b, ech.W / 2], [-ech.d, 0.0] + ([metal.dH] if metal else [])
    dossier.mkdir(parents=True, exist_ok=True)

    gmsh.initialize(interruptible=False)
    try:
        gmsh.option.setNumber("General.Verbosity", 1)
        geo = gmsh.model.geo
        P = {(i, j): geo.addPoint(x, y, 0) for i, x in enumerate(xs) for j, y in enumerate(ys)
             if j < 2 or i < 2}
        n1, q1 = _progression(b, hx)                 # fin en x = b
        n2, q2 = _progression(ech.W / 2 - b, hx)
        n3, q3 = _progression(ech.d, hz)             # fin en y = 0
        divx, divy = [(n1, 1 / q1), (n2, q2)], [(n3, 1 / q3), (3, 1.0)]
        H, V = {}, {}
        for (i, j) in P:
            for voisin, ligne, div in (((i + 1, j), H, divx), ((i, j + 1), V, divy)):
                if voisin in P:
                    ligne[i, j] = geo.addLine(P[i, j], P[voisin])
                    n, q = div[i if ligne is H else j]
                    geo.mesh.setTransfiniteCurve(ligne[i, j], n + 1, "Progression", q)
        corps = {1: [], 2: []}
        for i in range(2):
            for j in range(len(ys) - 1):
                if (i, j + 1) in H:
                    s = geo.addPlaneSurface([geo.addCurveLoop(
                        [H[i, j], V[i + 1, j], -H[i, j + 1], -V[i, j]])])
                    geo.mesh.setTransfiniteSurface(s)
                    geo.mesh.setRecombine(2, s)
                    corps[1 if j == 0 else 2].append(s)
        geo.synchronize()
        for etiquette, surfaces in corps.items():
            if surfaces:
                gmsh.model.addPhysicalGroup(2, surfaces, etiquette)
        gmsh.model.addPhysicalGroup(1, [H[0, 1]], 1)              # ruban
        gmsh.model.addPhysicalGroup(1, [H[0, 0], H[1, 0]], 2)     # face arriere
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)
        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.setOrder(2)
        gmsh.write(str(dossier / "ruban.msh"))
    finally:
        gmsh.finalize()
    _executer(["ElmerGrid", "14", "2", "ruban.msh", "-out", "maillage"], dossier, "elmergrid.log")


def _executer(commande: list[str], dossier: Path, journal: str) -> None:
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    with open(dossier / journal, "w") as f:
        r = subprocess.run(commande, cwd=dossier, env=env, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode:
        fin = "\n".join((dossier / journal).read_text(errors="replace").splitlines()[-8:])
        raise RuntimeError(f"{commande[0]} a echoue, voir {dossier / journal}\n{fin}")


def resoudre(ech, b: float, L: float, Q: float, freqs, face: str, dossier: Path,
             metal: Or | None = None, sensibilites: bool = True) -> np.ndarray:
    """Moyenne complexe de l'echauffement sur le ruban (K), tableau [frequence, cas].

    cas : nominal, kx*(1+PERT), kz*(1+PERT)  (nominal seul si sensibilites=False)
    """
    freqs = np.atleast_1d(freqs).astype(float)
    fx, fz = ([1, 1 + PERT, 1], [1, 1, 1 + PERT]) if sensibilites else ([1], [1])
    liste = lambda v: "\n      ".join(f"{float(a)!r}" for a in v)
    lignes_or = "" if metal is None else f"""
Body 2
  Target Bodies(1) = 2
  Equation = 1
  Material = 2
  Body Force = 1
End
Material 2
  Name = "Or"
  Conductivite x = Real {float(metal.k)!r}
  Conductivite y = Real {float(metal.k)!r}
  Capacite = Real {float(metal.C)!r}
End
Body Force 1
  Source = Real {float(Q / (2 * b * L * metal.dH))!r}
End
"""
    sif = f"""! Genere par optimisation_troisomega/fem.py
Header
  Mesh DB "." "maillage"
End
Simulation
  Coordinate System = Cartesian 2D
  Simulation Type = Steady
  Steady State Max Iterations = 1
  Max Output Level = 3
End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
End
Equation 1
  Active Solvers(1) = 1
End
Material 1
  Name = "Substrat"
  Conductivite x = Real {float(ech.kx)!r}
  Conductivite y = Real {float(ech.kz)!r}
  Capacite = Real {float(ech.rho * ech.cp)!r}
  Perturbe = Logical True
End
{lignes_or}
Solver 1
  Equation = "Chaleur harmonique"
  Procedure = "chaleur_harmonique" "ChaleurHarmonique"
  Variable = -dofs 2 "T"
  Frequences({len(freqs)},1) = Real
      {liste(freqs)}
  Facteurs kx({len(fx)},1) = Real
      {liste(fx)}
  Facteurs ky({len(fz)},1) = Real
      {liste(fz)}
  Linear System Solver = Direct
  Linear System Direct Method = UMFPACK
  Optimize Bandwidth = True
End
Boundary Condition 1
  Target Boundaries(1) = 1
  Ruban = Logical True
  {"" if metal else f"Flux = Real {float(Q / (2 * b * L))!r}"}
End
Boundary Condition 2
  Target Boundaries(1) = 2
  {"T 1 = Real 0" if face == "isotherme" else "! adiabatique"}
  {"T 2 = Real 0" if face == "isotherme" else ""}
End
"""
    mailler(ech, b, freqs.max(), dossier, metal)
    (dossier / "case.sif").write_text(sif)
    shutil.copy(MODULE, dossier)
    (dossier / "ruban.dat").unlink(missing_ok=True)
    _executer(["ElmerSolver", "case.sif"], dossier, "elmer.log")
    d = np.loadtxt(dossier / "ruban.dat", ndmin=2)
    if d.shape[0] != len(freqs) * len(fx) or not np.all(np.isfinite(d)):
        raise RuntimeError(f"Resultat incomplet dans {dossier / 'ruban.dat'}")
    return (d[:, 2] + 1j * d[:, 3]).reshape(len(freqs), len(fx))


def sensibilite(T: np.ndarray, cas: int, signal: str) -> np.ndarray:
    """-dln(signal)/dln(k) ; cas 1 : kx, cas 2 : kz ; signal "reel" ou "module"."""
    s = np.abs if signal == "module" else np.real
    return -np.log(s(T[:, cas]) / s(T[:, 0])) / np.log(1 + PERT)
