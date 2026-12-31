#!/usr/bin/env python3
"""Geometrie des rubans retenus : fichier motif_3w_<couche>.yml et maillage en 3D.

Appele par main_opti.py a la fin de chaque couche. Peut aussi se lancer seul, sans refaire
les calculs, a partir de optimisation_rubans_result.csv et des dossiers resultats/<couche>/ :

    python optimisation_troisomega/geometrie.py              toutes les couches du CSV
    python optimisation_troisomega/geometrie.py SiC4H        une couche

Le calcul elements finis est 2D (coupe x-z, moitie x > 0). La vue 3D est cette coupe,
extrudee sur la longueur L du ruban : c'est l'hypothese du modele (ruban long).
"""
from __future__ import annotations

import base64
import csv
import importlib
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.special import kv

ICI = Path(__file__).resolve().parent
APPROX = ICI.parent / "approximation_troisomega"

# ------------------------------------------------- dimensions non optimisees (um)
WT = 5.0            # largeur du thermometre
EXTRA_T = 140.0     # longueur du thermometre = longueur des heaters + EXTRA_T
LPAD = WPAD = 200.0 # pads
ESPACE_MIN = 2.0    # espace minimal entre les bords du thermometre et d'un heater
N_LONGUEUR = 10     # tranches de la vue 3D sur la longueur L


# --------------------------------------------------- distance thermometre - heater
def temperature_distante(D, b, bt, lx):
    """Oscillation moyenne vue par le thermometre, divisee par Q / (pi L sqrt(kx kz)).

    Substrat semi-infini : source lineique K0(sqrt(i) r / lambda_x), moyennee sur la
    largeur 2b du heater et la largeur 2bt du thermometre (quadrature de Gauss).
    """
    g, p = np.polynomial.legendre.leggauss(12)
    r = D + bt * g[:, None] - b * g[None, :]
    return np.einsum("i,j,ij->", p / 2, p / 2, kv(0, np.sqrt(1j) * r / lx))


def distance(b, bt, lx) -> tuple[float, float, float]:
    """Distance axe a axe (m), signal relatif au heater le plus faible de la bande, optimum libre.

    Critere : |theta_D| * d(phase)/d(ln kx), l'information sur kx que kz ne peut pas imiter
    (kz ne change que l'amplitude). On retient D qui maximise le cas le plus defavorable de
    la bande, chaque frequence etant rapportee a son propre maximum.
    """
    D_min = b + bt + ESPACE_MIN * 1e-6
    D = np.geomspace(D_min, max(D_min * 1.5, b + bt + 6 * lx.max()), 240)
    e = 1e-3

    def info(d, l):
        t0, t1 = temperature_distante(d, b, bt, l), temperature_distante(d, b, bt, l * (1 + e))
        return abs(t0) * abs(np.angle(t1 / t0)) / (2 * e)       # lambda_x ~ sqrt(kx)

    table = np.array([[info(d, l) for d in D] for l in lx])
    k = int(np.argmax((table / table.max(axis=1, keepdims=True)).min(axis=0)))
    import modele
    signal = min(abs(temperature_distante(D[k], b, bt, l)) / abs(modele.F_semi(b / l)[0]) for l in lx)
    return D[k], signal, k == 0


# ------------------------------------------------------------------ fichier .yml
def ecrire_motif(couche: str, ech, etroit, large, dossier: Path) -> Path:
    """etroit, large : objets avec w, L, dH (m) et f (bande de la puissance, Hz)."""
    bas = lambda v: np.floor(v * 1e8 + 1e-6) / 100         # etroit : arrondi vers le bas, 0,01 um
    haut = lambda v: np.ceil(v * 1e8 - 1e-6) / 100         # large : vers le haut
    lx = lambda r: np.sqrt(ech.kx / (ech.rho * ech.cp) / (2 * np.pi * np.geomspace(*r.f, 5)))
    bt = WT / 2 * 1e-6
    (D1, s1, bute1), (D2, s2, bute2) = (distance(r.w / 2, bt, lx(r)) for r in (large, etroit))
    v = lambda x: f"{x:.10g}"
    note = lambda b: "  (bute sur l'espace minimal)" if b else ""
    texte = f"""# Motif 3w-2w : dimensions en um
# Couche {couche}, genere par optimisation_troisomega/geometrie.py
#
# Issus de l'optimisation elements finis : wh1, wh2 (largeurs) ; du predimensionnement : lh1, lh2.
# Epaisseur d'or a deposer : {large.dH * 1e9:.1f} nm.
# D1, D2 : estimation analytique, PAS optimises par elements finis (2w pas encore code).
# wt1, lt1, lpad, wpad : valeurs par defaut, a adapter.
#
# Frequence du courant : heater 1 de {large.f[0] / 2:.4g} a {large.f[1] / 2:.4g} Hz,
#                        heater 2 de {etroit.f[0] / 2:.4g} a {etroit.f[1] / 2:.4g} Hz.
# Signal minimal du thermometre, en % de l'echauffement du heater : {100 * s1:.0f} % (heater 1), {100 * s2:.0f} % (heater 2).

D: {v(round(D2 * 1e6, 1))}         # distance axe a axe entre le thermometre et chaque heater (remplacee par D1 et D2)
D1: {v(round(D1 * 1e6, 1))}        # distance propre au heater 1{note(bute1)}
D2: {v(round(D2 * 1e6, 1))}        # distance propre au heater 2{note(bute2)}

wt1: {v(WT)}        # largeur du thermometre
lt1: {v(etroit.L * 1e6 + EXTRA_T)}      # longueur du thermometre

wh1: {v(haut(large.w))}    # largeur du heater 1 (ruban large : kz)
lh1: {v(large.L * 1e6)}     # longueur du heater 1 (entre les prises de tension)

wh2: {v(bas(etroit.w))}     # largeur du heater 2 (ruban etroit : sqrt(kx kz))
lh2: {v(etroit.L * 1e6)}     # longueur du heater 2 (entre les prises de tension)

lpad: {v(LPAD)}     # longueur d'un pad (selon x)
wpad: {v(WPAD)}     # largeur d'un pad (selon y)

# --- Options (valeurs par defaut si la ligne reste commentee) ---
# npad_t: 2     # pads du thermometre : 2, ou 4 comme dans l'article
# w_tap: 5      # largeur des prises de tension au contact du ruban
# w_lead: 20    # largeur des pistes a l'arrivee sur les pads
# ext: 20       # ruban entre la prise de tension et l'amenee de courant
# stub: 20      # troncon droit avant l'evasement
# pad_gap: 50   # espace entre pads voisins
# gap_min: 1    # espace minimal verifie entre metaux distincts
# layer: 1
# datatype: 0
# cellule: MOTIF_3W
"""
    chemin = dossier / f"motif_3w_{couche}.yml"
    chemin.write_text(texte, encoding="utf-8")
    return chemin


# ------------------------------------------------------------------ maillage 3D
def lire_maillage(dossier: Path):
    """Coins des quadrangles du maillage Elmer 2D : points (n, 2) en um, elements, materiaux."""
    n = np.loadtxt(dossier / "mesh.nodes")
    e = np.loadtxt(dossier / "mesh.elements", dtype=int)
    if not np.all(np.isin(e[:, 2], (404, 408, 409))):
        raise RuntimeError(f"Elements non quadrangulaires dans {dossier}")
    rang = np.zeros(int(n[:, 0].max()) + 1, int)
    rang[n[:, 0].astype(int)] = np.arange(len(n))
    coins, q = np.unique(rang[e[:, 3:7]], return_inverse=True)
    return n[coins, 2:4] * 1e6, q.reshape(-1, 4), e[:, 1], len(n)


def ecrire_vtu(chemin: Path, pts, quads, mat, L: float) -> None:
    """Extrusion de la coupe sur 0 < y < L (um), hexaedres, format lu par ParaView."""
    y = np.linspace(0, L * 1e6, N_LONGUEUR + 1)
    m = len(pts)
    xyz = np.concatenate([np.c_[pts[:, 0], np.full(m, v), pts[:, 1]] for v in y])
    cel = np.concatenate([np.c_[quads + (j + 1) * m, quads + j * m] for j in range(N_LONGUEUR)])
    n = len(cel)

    def bloc(a, genre, nom, comp=1):
        brut = np.ascontiguousarray(a).tobytes()
        code = base64.b64encode(np.uint64(len(brut)).tobytes() + brut).decode()
        return (f'<DataArray type="{genre}" Name="{nom}" NumberOfComponents="{comp}" '
                f'format="binary">{code}</DataArray>\n')

    chemin.write_text(
        '<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="1.0" '
        'byte_order="LittleEndian" header_type="UInt64">\n<UnstructuredGrid>\n'
        f'<Piece NumberOfPoints="{len(xyz)}" NumberOfCells="{n}">\n'
        '<CellData Scalars="materiau">\n' + bloc(np.tile(mat, N_LONGUEUR).astype("<i4"), "Int32", "materiau")
        + '</CellData>\n<Points>\n' + bloc(xyz.astype("<f8"), "Float64", "Points", 3)
        + '</Points>\n<Cells>\n' + bloc(cel.astype("<i8"), "Int64", "connectivity")
        + bloc((8 * np.arange(1, n + 1)).astype("<i8"), "Int64", "offsets")
        + bloc(np.full(n, 12, "<u1"), "UInt8", "types")
        + '</Cells>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n', encoding="ascii")


def controler(pts, quads, n_noeuds, b, lz) -> dict:
    """Quelques nombres pour juger le maillage (longueurs en um)."""
    p = pts[quads]
    aire = 0.5 * np.sum(p[:, :, 0] * np.roll(p[:, :, 1], -1, 1) - np.roll(p[:, :, 0], -1, 1) * p[:, :, 1], 1)
    x, z = np.unique(pts[:, 0].round(7)), np.unique(pts[:, 1].round(7))
    zs = z[z <= 1e-9]
    dx, dz = np.diff(x), np.diff(zs)
    rap = lambda h: np.maximum(h[1:] / h[:-1], h[:-1] / h[1:]).max()
    return {
        "noeuds": n_noeuds, "elements": len(quads),
        "plus_petite_maille_x_um": dx.min(), "plus_petite_maille_z_um": dz.min(),
        "mailles_sur_demi_largeur": int(np.sum((x > 0) & (x <= b * 1e6 * (1 + 1e-6)))),
        "mailles_dans_lambda_z": int(np.sum(zs > -lz * 1e6)) - 1,
        "croissance_max": max(rap(dx), rap(dz)),
        "elements_retournes": int(min(np.sum(aire <= 0), np.sum(aire >= 0))),
    }


def _vue(ax, x, z, b, longueur, lim, titre, lw):
    """Bloc 3D en perspective cavaliere : faces avant (x-z), dessus et droite."""
    from matplotlib.collections import PolyCollection
    X, Z = lim
    x, zs, zo = x[x <= X * (1 + 1e-9)], z[(z <= 1e-9) & (z >= -Z * (1 + 1e-9))], z[z >= -1e-9]
    x0 = x[0]
    y = np.linspace(0, longueur, 5)
    P = lambda a, u, c: (a + 0.55 * u, c + 0.38 * u)
    face = {"avant": [], "dessus": [], "cote": []}
    or_ = {k: [] for k in face}

    def bloc(dest, xs, zz):
        for i in range(len(xs) - 1):
            for j in range(len(zz) - 1):
                dest["avant"].append([P(xs[i], 0, zz[j]), P(xs[i + 1], 0, zz[j]),
                                      P(xs[i + 1], 0, zz[j + 1]), P(xs[i], 0, zz[j + 1])])
            for u, w in zip(y[:-1], y[1:]):
                dest["dessus"].append([P(xs[i], u, zz[-1]), P(xs[i + 1], u, zz[-1]),
                                       P(xs[i + 1], w, zz[-1]), P(xs[i], w, zz[-1])])
        for j in range(len(zz) - 1):
            for u, w in zip(y[:-1], y[1:]):
                dest["cote"].append([P(xs[-1], u, zz[j]), P(xs[-1], w, zz[j]),
                                     P(xs[-1], w, zz[j + 1]), P(xs[-1], u, zz[j + 1])])

    bloc(face, x, zs)
    xo = x[x <= b * (1 + 1e-6)]
    if len(zo) > 1 and len(xo) > 1:
        bloc(or_, xo, zo)
    for d, teintes in ((face, ("#bfe3a0", "#d9f0c6", "#9ccb78")), (or_, ("#e0ac2b", "#f3cf6d", "#b98713"))):
        for polys, c in zip((d["dessus"], d["cote"], d["avant"]), (teintes[1], teintes[2], teintes[0])):
            ax.add_collection(PolyCollection(polys, facecolors=c, edgecolors="#333333", linewidths=lw))
    ax.set_xlim(x0 - 0.02 * (x[-1] - x0), P(x[-1], longueur, 0)[0] + 0.02 * (x[-1] - x0))
    ax.set_ylim(zs[0] * 1.03, P(0, longueur, max(zo[-1], 0))[1] * 1.03)
    ax.set_aspect("equal")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set(xlabel="x (µm)", ylabel="z (µm)", title=titre)


def figure_maillage(couche, ruban, pts, L):
    import matplotlib.pyplot as plt
    x, z = np.unique(pts[:, 0].round(7)), np.unique(pts[:, 1].round(7))
    b = pts[pts[:, 1] > 1e-6, 0].max()
    h = z.max()
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.6), layout="constrained")
    _vue(axes[0], x, z, b, L * 1e6, (x[-1], -z[0]), f"Demi-échantillon entier, L = {L * 1e3:g} mm", 0.15)
    _vue(axes[1], x, z, b, 1.5 * b, (2.2 * b, 1.5 * b), f"Autour du ruban, 2b = {2 * b:.4g} µm", 0.35)
    v = max(8 * h, 5 * np.diff(x)[np.searchsorted(x, b * (1 - 1e-6)) - 1])
    _vue(axes[2], x[x >= b - v], z, b, v, (b + v, v), f"Bord du ruban, or de {h * 1e3:.3g} nm", 0.6)
    fig.suptitle(f"{couche}, ruban {ruban} : maillage calculé en 2D, extrudé sur la longueur (moitié x > 0)")
    return fig


def maillage_3d(couche, ruban, ech, r, dossier: Path, dpi=150) -> dict:
    source = dossier / "calculs" / f"{ruban}_or0" / "maillage"
    pts, quads, mat, n = lire_maillage(source)
    ecrire_vtu(dossier / f"maillage_3d_{ruban}.vtu", pts, quads, mat, r.L)
    fig = figure_maillage(couche, ruban, pts, r.L)
    fig.savefig(dossier / f"D_{ruban}_maillage_3d.png", dpi=dpi)
    import matplotlib.pyplot as plt
    plt.close(fig)
    lz = np.sqrt(ech.kz / (ech.rho * ech.cp) / (2 * np.pi * r.f[1]))
    return {"ruban": ruban} | controler(pts, quads, n, r.w / 2, lz)


# ------------------------------------------------------------------------ appel
def sortir(couche, ech, etroit, large, dossier: Path, dpi=150) -> None:
    chemin = ecrire_motif(couche, ech, etroit, large, dossier)
    lignes = [maillage_3d(couche, nom, ech, r, dossier, dpi) for nom, r in (("etroit", etroit), ("large", large))]
    with open(dossier / "maillage_controle.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, lignes[0].keys())
        w.writeheader()
        w.writerows({c: f"{v:.4g}" if isinstance(v, float) else v for c, v in l.items()} for l in lignes)
    print(f"  geometrie : {chemin.name}")
    for l in lignes:
        print(f"  maillage {l['ruban']:<6}: {l['elements']} elements, {l['mailles_sur_demi_largeur']} sur b, "
              f"{l['mailles_dans_lambda_z']} dans lambda_z, croissance max {l['croissance_max']:.2f}, "
              f"{l['elements_retournes']} element retourne")


def main() -> int:
    sys.path[:0] = [str(ICI), str(APPROX)]
    import argparse
    import matplotlib
    matplotlib.use("Agg")
    import modele
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("couches", nargs="*", metavar="COUCHE")
    ap.add_argument("--fin", action="store_true", help="figures en 600 dpi")
    args = ap.parse_args()
    table = ICI / "optimisation_rubans_result.csv"
    if not table.exists():
        raise SystemExit(f"{table} manque : lancer d'abord main_opti.py")
    with open(table, encoding="utf-8") as f:
        lignes = {(l["couche"], l["ruban"]): l for l in csv.DictReader(f)}
    connues = sorted({c for c, _ in lignes})
    if inconnues := [c for c in args.couches if c not in connues]:
        ap.error(f"absente(s) de {table.name} : {', '.join(inconnues)} (presentes : {', '.join(connues)})")
    echecs = 0
    for couche in args.couches or connues:
        print(f"\n=== {couche} ===")
        deux = [lignes.get((couche, r)) for r in ("etroit", "large")]
        if any(l is None or not l["largeur_retenue_um"] for l in deux):
            print("    ignoree : pas de largeur retenue pour les deux rubans")
            echecs += 1
            continue
        v = lambda l, c: float(l[c])
        r = [SimpleNamespace(w=v(l, "largeur_retenue_um") * 1e-6, L=v(l, "longueur_mm") * 1e-3,
                             dH=v(l, "epaisseur_or_nm") * 1e-9,
                             f=(2 * v(l, "f_courant_min_Hz"), 2 * v(l, "f_courant_max_Hz"))) for l in deux]
        m = importlib.import_module(f"couche_{couche}")
        ech = modele.dimensionner(m.ECHANTILLON, m.RUBAN, m.REGLAGES)["interne"].ech
        sortir(couche, ech, *r, ICI / "resultats" / couche, 600 if args.fin else 150)
    print(f"\nFichiers : {ICI / 'resultats'}/<couche>/")
    return 1 if echecs else 0


if __name__ == "__main__":
    sys.exit(main())
