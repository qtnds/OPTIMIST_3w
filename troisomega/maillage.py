"""Etape 1 : geometrie 3D et maillage hexaedrique avec Gmsh, puis conversion Elmer.

Repere : x = largeur (x=0 : plan de symetrie), y = longueur du ruban,
z = hauteur (z=0 : surface de l'echantillon).

Coupe dans le plan (x, z), extrudee sur L :

        ruban
   z=th +----+
   z=0  +----+-----------+=========================+
        |    |           |                         |
        | echantillon    |    domaine infini       |
        |    |           |                         |
        +----+-----------+=========================+
        | domaine infini |    domaine infini       |
        +================+=========================+
      x=0   w/2        2.5w                  rayon_infini

Le domaine infini represente un echantillon tres grand devant le ruban. Il est
maille avec des elements dont la taille croit geometriquement jusqu'a rayon_infini.
"""
from __future__ import annotations

import subprocess
from pathlib import Path
from types import SimpleNamespace

import gmsh
from scipy.optimize import brentq

CORPS = {"ruban": 1, "echantillon": 2, "infini": 3}
FRONTIERES = {"injection": 1, "masse": 2, "exterieur": 3}


def raison_geometrique(longueur: float, premier: float, n: int) -> float:
    """Raison q telle que premier * (1 + q + ... + q^(n-1)) = longueur."""
    if n * premier >= longueur:
        return 1.0
    somme = lambda q: premier * (q**n - 1) / (q - 1) - longueur
    return brentq(somme, 1 + 1e-9, (longueur / premier) ** (1 / (n - 1)) + 1)


def generer(cfg: SimpleNamespace, dossier: Path) -> Path:
    """Cree echantillon.msh dans `dossier` et le convertit en maillage Elmer.

    Renvoie le dossier du maillage Elmer (mesh.nodes, mesh.elements, ...).
    """
    p, m = cfg.physique, cfg.maillage
    dossier.mkdir(parents=True, exist_ok=True)

    # Abscisses des lignes de la grille de blocs
    xs = [0.0, p.w / 2, 2.5 * p.w, m.rayon_infini]
    zs = [-m.rayon_infini, -(p.d - p.w / 2), 0.0, p.th]

    # Nombre d'elements et raison (vers les coordonnees croissantes) par intervalle
    r_z = m.ratio_profondeur ** (1 / max(m.n_profondeur - 1, 1))   # fin en z=0
    h_x = (xs[2] - xs[1]) / m.n_largeur
    prof = -zs[1]
    h_z = prof / m.n_profondeur if r_z == 1 else \
        prof * (r_z - 1) / (r_z**m.n_profondeur - 1) * r_z ** (m.n_profondeur - 1)
    q_x = raison_geometrique(xs[3] - xs[2], h_x, m.n_infini)
    q_z = raison_geometrique(zs[1] - zs[0], h_z, m.n_infini)
    div_x = [(m.n_demi_ruban, 1.0), (m.n_largeur, 1.0), (m.n_infini, q_x)]
    div_z = [(m.n_infini, 1 / q_z), (m.n_profondeur, 1 / r_z), (m.n_ruban_z, 1.0)]

    gmsh.initialize(interruptible=False)
    try:
        gmsh.option.setNumber("General.Verbosity", 2)
        gmsh.model.add("troisomega")
        geo = gmsh.model.geo

        # Points et lignes de la coupe y = 0
        pt = {}
        for i, x in enumerate(xs):
            for k, z in enumerate(zs):
                if k < 3 or i < 2:               # le ruban n'existe que pour x <= w/2
                    pt[i, k] = geo.addPoint(x, 0.0, z)
        lx, lz = {}, {}
        for (i, k) in pt:
            if (i + 1, k) in pt:
                lx[i, k] = geo.addLine(pt[i, k], pt[i + 1, k])
                geo.mesh.setTransfiniteCurve(lx[i, k], div_x[i][0] + 1, "Progression", div_x[i][1])
            if (i, k + 1) in pt:
                lz[i, k] = geo.addLine(pt[i, k], pt[i, k + 1])
                geo.mesh.setTransfiniteCurve(lz[i, k], div_z[k][0] + 1, "Progression", div_z[k][1])

        # Un bloc par rectangle, extrude sur la longueur L
        blocs = {nom: [] for nom in CORPS}
        faces = {nom: [] for nom in FRONTIERES}
        for i in range(3):
            for k in range(3):
                if (i, k + 1) not in lx:
                    continue
                boucle = geo.addCurveLoop([lx[i, k], lz[i + 1, k], -lx[i, k + 1], -lz[i, k]])
                s = geo.addPlaneSurface([boucle])
                geo.mesh.setTransfiniteSurface(s)
                geo.mesh.setRecombine(2, s)
                ext = geo.extrude([(2, s)], 0, p.L, 0, numElements=[m.n_longueur], recombine=True)
                # ext = [face y=L, volume, bas, droite, haut, gauche]
                fin, volume, bas, droite = (e[1] for e in ext[:4])
                corps = "ruban" if k == 2 else "infini" if (i == 2 or k == 0) else "echantillon"
                blocs[corps].append(volume)
                if corps == "ruban":
                    faces["injection"].append(s)
                    faces["masse"].append(fin)
                if i == 2:
                    faces["exterieur"].append(droite)
                if k == 0:
                    faces["exterieur"].append(bas)
        geo.removeAllDuplicates()
        geo.synchronize()
        for nom, etiquette in CORPS.items():
            gmsh.model.addPhysicalGroup(3, blocs[nom], etiquette, nom)
        for nom, etiquette in FRONTIERES.items():
            gmsh.model.addPhysicalGroup(2, faces[nom], etiquette, nom)

        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)   # hexaedres a 20 noeuds
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.setOrder(m.ordre)
        msh = dossier / "echantillon.msh"
        gmsh.write(str(msh))
    finally:
        gmsh.finalize()

    # Conversion au format Elmer (14 = Gmsh, 2 = Elmer)
    journal = dossier / "elmergrid.log"
    with open(journal, "w") as f:
        r = subprocess.run(["ElmerGrid", "14", "2", msh.name, "-out", "maillage"],
                           cwd=dossier, stdout=f, stderr=subprocess.STDOUT)
    sortie = dossier / "maillage"
    if r.returncode or not (sortie / "mesh.header").exists():
        raise RuntimeError(f"ElmerGrid a echoue, voir {journal}")
    return sortie


def taille(maillage: Path) -> tuple[int, int]:
    """Nombre de noeuds et d'elements volumiques d'un maillage Elmer."""
    noeuds, elements = (maillage / "mesh.header").read_text().split()[:2]
    return int(noeuds), int(elements)