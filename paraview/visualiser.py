"""Etape 4 : visualisation des champs avec ParaView.

Images sans ouvrir de fenetre :
    pvbatch --no-mpi paraview/visualiser.py resultats/tutoriel
(sans --no-mpi, pvbatch demarre MPI et peut rester bloque sur certaines machines)
Session interactive, vue deja preparee (mode non teste) :
    paraview --script=paraview/visualiser.py      (autre dossier : variable TROISOMEGA_DOSSIER)
"""
import glob
import os
import re
import sys

print("[1/3] Chargement de ParaView", flush=True)
from paraview.simple import *  # noqa: F403,E402

ICI = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
arguments = [a for a in sys.argv[1:] if not a.startswith("-")]
racine = arguments[0] if arguments else os.environ.get(
    "TROISOMEGA_DOSSIER", os.path.join(ICI, "..", "resultats", "tutoriel"))

series = sorted(glob.glob(os.path.join(racine, "calculs", "f_*", "maillage", "champs_t*.vtu")))
if not series:
    sys.exit(f"Aucun champ 3D dans {racine} : verifier [paraview] frequences dans la configuration")
dossier = os.path.dirname(series[0])
fichiers = [f for f in series if os.path.dirname(f) == dossier]
f_courant = float(re.search(r"f_(.+)Hz", os.path.basename(os.path.dirname(dossier))).group(1))

print(f"[2/3] Lecture de {len(fichiers)} champs 3D, f = {f_courant:g} Hz", flush=True)
VUE = 2.4e-4      # m, taille de la zone montree autour du ruban (w = 1e-4)

champs = XMLUnstructuredGridReader(FileName=fichiers)
champs.UpdatePipeline()
# Le champ "temperature" ecrit par Elmer est deja l'echauffement T - T_ref
dT = Calculator(Input=champs, ResultArrayName="dT (K)", Function="temperature")

# Le domaine infini va jusqu'a rayon_infini : on ne garde que la zone utile
proche = Clip(Input=dT, ClipType="Box")
proche.ClipType.Position = [-VUE, -1.0, -VUE]
proche.ClipType.Length = [2 * VUE, 2.0, 2 * VUE]

vue = GetActiveViewOrCreate("RenderView")
vue.ViewSize = [1400, 900]
vue.UseColorPaletteForBackground = 0
vue.Background = [1, 1, 1]
vue.OrientationAxesVisibility = 1
rep = Show(proche, vue)
ColorBy(rep, ("POINTS", "dT (K)"))
rep.Ambient, rep.Diffuse, rep.Specular = 1.0, 0.0, 0.0   # couleurs fideles a l'echelle
lut = GetColorTransferFunction("dT (K)")
lut.ApplyPreset("Inferno (matplotlib)", True)

temps = GetTimeKeeper().TimestepValues
temps = list(temps) if hasattr(temps, "__len__") else [temps]

# Instant ou la temperature du ruban est maximale dans la derniere periode
debut = max(0, len(temps) - len(temps) // 4)
def maxi(i):
    dT.UpdatePipeline(temps[i])
    return dT.PointData["dT (K)"].GetRange()[1]
i_max = max(range(debut, len(temps)), key=maxi)
vue.ViewTime = temps[i_max]
borne = maxi(i_max)
lut.RescaleTransferFunction(0.0, borne)

barre = GetScalarBar(lut, vue)
barre.Title, barre.ComponentTitle = "dT (K)", ""
barre.TitleColor = barre.LabelColor = [0, 0, 0]
barre.WindowLocation, barre.Position, barre.ScalarBarLength = "Any Location", [0.87, 0.25], 0.5
barre.LabelFormat = barre.RangeLabelFormat = "%.2f"
barre.Visibility = 1

print("[3/3] Rendu des images", flush=True)
Render(vue)       # le premier rendu recadre tout : a faire avant de placer la camera
vue.CameraParallelProjection = 1
def cadrer(position, cible, haut, echelle):
    vue.CameraPosition, vue.CameraFocalPoint = position, cible
    vue.CameraViewUp, vue.CameraParallelScale = haut, echelle
    Render(vue)

# Vue 1 : coupe perpendiculaire au ruban
cadrer([VUE / 2, -0.01, -VUE / 2], [VUE / 2, 0, -VUE / 2], [0, 0, 1], 0.62 * VUE)
if arguments:      # appel par pvbatch : on enregistre les images
    sortie = os.path.join(racine, "paraview")
    os.makedirs(sortie, exist_ok=True)
    SaveScreenshot(os.path.join(sortie, "coupe_temperature.png"), vue)
    # Vue 2 : ensemble 3D, ruban sur le dessus
    L = champs.GetDataInformation().GetBounds()[3]
    cadrer([4 * L, -4 * L, 4 * L], [VUE / 2, L / 2, -VUE / 2], [0, 0, 1], 0.42 * L)
    SaveScreenshot(os.path.join(sortie, "vue_3d.png"), vue)
    print(f"f = {f_courant:g} Hz, dT max = {borne:.4f} K, images dans {sortie}")