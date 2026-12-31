# Optimisation des rubans 3ω par éléments finis

Pour chaque couche, choisit la largeur du ruban étroit et du ruban large, puis vérifie qu'on
retrouve kx et kz à partir du signal simulé. Modèle 2D en régime harmonique : Gmsh pour le
maillage, Elmer pour la résolution. Les plages (largeur, fréquence, longueur, épaisseur d'or)
viennent de `approximation_troisomega/approximation_troisomega_result.csv`, les propriétés des
fichiers `couche_*.py`.

```bash
source env.sh
python approximation_troisomega/main_approx.py                  # d'abord : écrit les plages
python optimisation_troisomega/main_opti.py SiC4H               # une couche, environ 1 min
python optimisation_troisomega/main_opti.py                     # toutes, environ 6 min (2 cœurs)
python optimisation_troisomega/main_opti.py SiC4H --afficher    # figures à l'écran
python optimisation_troisomega/main_opti.py --fin               # maillage 2 fois plus fin, 600 dpi, environ 35 min
python optimisation_troisomega/geometrie.py                     # .yml et maillages 3D seuls, sans recalcul
paraview optimisation_troisomega/resultats/SiC4H/maillage_3d_large.vtu
```

## Ce que fait le programme

1. **Largeur.** Pour chaque largeur, trois calculs sur le même maillage : nominal, kx + 1 %,
   kz + 1 %. On en tire S_kx et S_kz. Le ruban étroit retenu est le plus large qui garde
   S_kx ≥ 0,35 sur toute sa bande ; le ruban large, le plus étroit qui garde |S_kx| ≤ 0,01.
2. **Masse de l'or.** À la largeur retenue, le ruban est maillé avec son épaisseur.
   `eps_m` = |T_or / T − 1| ; `eps_masse_seule` isole l'effet de la capacité thermique, le seul
   que l'on corrige en baissant la fréquence haute.
3. **f1 et f2.** Fenêtre où Re(ΔT) est linéaire en ln f : d/λz > 5 et (L/2)/λx > 4,7 pour f1,
   b/λx < 0,18 pour f2. Les deux sont rentrées de 10 % dans la fenêtre.
4. **Conductivités.** Pente du ruban étroit → k_eff = √(kx·kz) ; ruban large → kz ;
   puis kx = k_eff² / kz.

## Résultats

| Fichier | Contenu |
|---|---|
| `optimisation_rubans_result.csv` | largeur retenue, ΔT, R0, V1ω, V3ω, masse de l'or |
| `optimisation_conductivites_result.csv` | f1, f2, fw, k_eff, kz, kx, valeurs imposées |
| `resultats/<couche>/balayage_*.csv` | tableau de décision, une ligne par largeur |
| `resultats/<couche>/A_*.png` | S_kx et S_kz selon la fréquence, une courbe par largeur |
| `resultats/<couche>/B_*.png` | courbe de choix : S_kx,min ou max selon la largeur |
| `resultats/<couche>/C_*.png` | domaine linéaire, kz et phase sur la bande |
| `resultats/<couche>/motif_3w_<couche>.yml` | dimensions du motif 3ω-2ω, en µm |
| `resultats/<couche>/maillage_3d_*.vtu` | maillage extrudé en 3D, à ouvrir dans ParaView |
| `resultats/<couche>/D_*_maillage_3d.png` | trois vues du maillage : entier, ruban, bord du ruban |
| `resultats/<couche>/maillage_controle.csv` | nombre d'éléments, plus petite maille, croissance |

Les deux premiers CSV sont réécrits à chaque lancement, avec les seules couches demandées.
Les réglages (largeurs essayées, nombre de fréquences, seuils) sont en haut de `main_opti.py`.

## Fichier motif_3w_<couche>.yml

- `wh1` (large) et `wh2` (étroit) viennent des éléments finis, `lh1` et `lh2` du prédimensionnement.
- `D1` et `D2` sont estimées par la solution analytique d'une source linéique (fonction de Bessel K0),
  moyennée sur les largeurs. On maximise |θ_D| × ∂φ/∂ln kx sur le cas le plus défavorable de la bande :
  la phase ne dépend pas de kz, c'est donc l'information propre à kx. À revoir quand la 2ω sera codée.
- `wt1`, `lt1`, `lpad`, `wpad` sont des valeurs par défaut, réglables en haut de `geometrie.py`.

## À savoir

- Le calcul est 2D (moitié x > 0) : la vue 3D est la coupe calculée, extrudée sur la longueur L.

- **kz : prendre `kz_reel`, pas `kz_module`.** Le critère |S_kx| ≤ 0,01 porte sur la partie
  réelle. À la largeur retenue, les bords du ruban faussent encore le module (phase de −40° et
  non −45°) : kz est surestimé de 18 % et kx sous-estimé de 15 %. La partie réelle,
  kz = Q² / (2 (2bL)² ω C Re(ΔT)²), n'est fausse que de 0,3 %. Pour utiliser le module, mettre
  `signal="module"` dans `REGLAGES` de la couche et relancer les deux programmes : le ruban
  large devient environ 5 fois plus large.
- Les fréquences des CSV sont celles du **courant** ; les figures sont tracées selon la
  fréquence de la **puissance**, deux fois plus grande.
- Retrouver kx et kz valide la méthode de dépouillement : ce sont des données d'entrée.
- kz suppose ρ·c_p connu.
- V3ω est une valeur efficace, calculée avec α = 3,4·10⁻³ /K (or massif), corrigé de l'épaisseur.
  À remplacer par le coefficient étalonné (`ALPHA_OR`).
- Chaque couche est une plaquette massive de 300 µm, pas un film de l'empilement HEMT. Il n'y
  a ni résistance d'interface ni couche isolante sous le ruban.
