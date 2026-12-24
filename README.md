# Méthode 3ω avec Gmsh, Elmer FEM et Python

Simulation 3D électrothermique de la méthode 3ω : un ruban de cuivre parcouru par un courant
à la fréquence ω chauffe un échantillon à 2ω ; la tension à 3ω donne la conductivité
thermique de l'échantillon.

## Démarrage

```bash
./setup.sh                                          # une seule fois (sans sudo devant)
source env.sh                                       # dans chaque nouveau terminal
python main.py --config config/rapide.toml          # essai court, 5 fréquences
python main.py                                      # calcul complet, 11 fréquences
pvbatch paraview/visualiser.py resultats/tutoriel   # images des champs 3D
```

Durées mesurées sur 2 cœurs : moins d'une minute pour l'essai court, 17 min pour le calcul complet.
Les fréquences sont calculées en parallèle, une par cœur.

## Résultats obtenus

| Cas | k (W/m/K) |
|---|---|
| Valeur imposée dans le modèle | 1,1100 |
| Méthode 3ω, I0 = 60 mA | 1,0977 (−1,1 %) |
| Méthode 3ω, I0 = 10 mA (maillage de `rapide.toml`) | 1,1138 (+0,3 %) |

**D'où viennent les −1,1 % ?** De la physique du modèle. À 60 mA le ruban s'échauffe
d'environ 2 K à 10⁻⁴ Hz : sa résistance augmente, donc aussi la puissance dissipée, ce que
la formule de k ignore. À 10 mA l'effet disparaît et on retrouve k. Pour une mesure
précise, il faut donc réduire I0 ou corriger la puissance.

## Architecture

```
setup.sh                   installe tout, puis vérifie l'installation
main.py                    enchaîne les étapes
config/tutoriel.toml       tous les paramètres du calcul complet
config/rapide.toml         version courte
troisomega/
  parametres.py            lit la configuration, calcule J0, R0, V0, Prms
  maillage.py              étape 1 : géométrie et maillage Gmsh, conversion ElmerGrid
  calcul.py                étape 2 : écrit les .sif, lance ElmerSolver par fréquence
  analyse.py               étape 3 : FFT, V3ω, conductivité, figures
  analytique.py            solution de Cahill, utilisée seulement par les tests
elmer/
  case.sif.modele          modèle physique Elmer, commenté
  factorisation.F90        module Fortran : ne factorise la matrice que si elle change
paraview/visualiser.py     étape 4 : images ParaView
tests/                     tests rapides, sans Elmer :  python -m pytest tests
```

Créés à l'exécution : `.venv/`, `env.sh`, `elmer/factorisation.so` et

```
resultats/<config>/
  conductivite.txt  V3omega.csv  V3omega.png  signaux.png
  maillage/                   echantillon.msh (Gmsh) et maillage Elmer
  calculs/f_<...>Hz/          case.sif, elmer.log, scalaires.dat (t, V, dT)
      maillage/champs.pvd     champs 3D, à ouvrir dans ParaView
  paraview/                   images
```

## Modèle physique

| Élément | Traitement |
|---|---|
| Effet Joule et chaleur, couplés | `StatCurrentSolve` + `HeatSolve`, itérés à chaque pas de temps |
| Résistivité linéarisée | conductivité électrique fonction de la température |
| Courant `J0*cos(omega*t)` et masse | conditions `injection` et `masse` |
| Puissance `-Prms/2` (retire la moyenne) | source volumique équivalente dans le demi-ruban |
| Domaine infini | maillé jusqu'à 1 m, 12 couches de taille croissante |
| Bord extérieur à T_ref | condition `exterieur` |
| Symétrie, parois isolées | condition naturelle, rien à écrire |
| Maillage | blocs transfinis, hexaèdres quadratiques à 20 nœuds |
| Temps | BDF2 à pas constant, 100 pas par période, 4 périodes |
| FFT | `numpy.fft`, périodes 3 et 4 |
| V3ω | tension moyenne sur `injection`, partie réelle à 3f |

Les propriétés thermiques du cuivre sont des valeurs usuelles (k = 400, ρ = 8960, Cp = 385).

## Trois choix à connaître avant de modifier le modèle

1. **L'inconnue est l'échauffement T − T_ref**, pas la température absolue. Les tolérances
   des solveurs portent ainsi sur le signal (environ 1 K) et non sur 298 K. ParaView affiche
   donc directement ΔT.
2. **La matrice thermique est assemblée une fois et factorisée deux fois** (pas 1 et 2). C'est
   ce qui rend le calcul rapide, mais cela suppose un pas de temps constant et des
   propriétés thermiques indépendantes de T. Sinon : retirer `Constant Bulk System` et le
   solveur `Factorisation` de `case.sif.modele`.
3. **`Constant Weights = True` est indispensable.** Sans cette ligne, Elmer 26.2 multiplie la
   charge nodale par le volume des éléments et l'effet Joule disparaît sans message.

## Convergence vérifiée

Variation de Re V3ω, maillage de `rapide.toml` (sauf mention contraire) :

| Changement | Fréquence | Effet |
|---|---|---|
| 100 → 200 pas par période | 1 Hz | +0,09 % |
| 4 → 6 périodes simulées | 1 Hz et 10⁻⁴ Hz | < 0,01 % |
| 2 fois plus d'éléments en x et z, 20 couches infinies | 1 Hz | +0,5 % |
| bord extérieur à 3 m au lieu de 1 m | 10⁻⁶ Hz | +0,05 % |
| 12 → 20 couches infinies | 10⁻⁴ Hz | +0,08 % |

Le maillage est moins précis au-dessus de 10³ Hz, où la chaleur pénètre sur moins de 6 µm :
augmenter `n_profondeur` et `ratio_profondeur` (écart d'environ 5 % à 10⁴ Hz).

## Performances

- `n_longueur = 2` donne le même résultat à mieux que 0,01 %, car la solution ne dépend pas de
  y, et réduit le calcul d'un facteur 6 environ. À garder à 10 si vous ajoutez des plots de
  contact ou des bouts de ruban.
- `solveur = "iteratif"` sert aux très gros maillages, quand la factorisation ne tient plus en
  mémoire. Il est plus lent sur ce modèle.
- Elmer est compilé sans MPI : `main.py` répartit les fréquences entre les cœurs, une par
  processus. Pour découper un seul très gros calcul, `./setup.sh --mpi --recompiler` ajoute
  OpenMPI et MUMPS ; `main.py` ne s'en sert pas.
- Les champs 3D pèsent environ 140 Mo par fréquence : ne lister dans `[paraview] frequences`
  que celles qui vous intéressent.

## Installation : ce que fait `setup.sh`

Il installe par `apt` les compilateurs et ParaView, puis Elmer dans
`~/.local/opt/elmer-26.2.1` et Gmsh dans l'environnement Python `.venv`. Il faut une connexion
Internet. Aucun paquet Elmer officiel n'existait pour Ubuntu 26.04 en décembre 2026 : Elmer
est donc compilé depuis ses sources (environ 20 min sur 2 cœurs). Si un paquet paraît, le
script l'utilisera (cas non testé) ; `--elmer source` force la compilation.

Options : `--sans-paraview`, `--mpi`, `--elmer auto|ppa|source`, `--recompiler`, `--coeurs N`, `--help`.
L'avancement de la compilation s'affiche en pourcentage ; le détail est dans
`~/.cache/elmer-src/compilation.log`. Après un Ctrl-C, relancer `./setup.sh` : la compilation
reprend où elle en était. Le script peut être relancé sans risque. Si le dossier du projet est déplacé, le relancer.

L'interface graphique de Gmsh s'ouvre avec `gmsh resultats/tutoriel/maillage/echantillon.msh`.

## Références

- D. G. Cahill, R. O. Pohl, *Phys. Rev. B* **35**, 4067 (1987).
- D. G. Cahill, *Rev. Sci. Instrum.* **61**, 802 (1990) : ruban de largeur finie.
- Elmer FEM : https://github.com/ElmerCSC/elmerfem