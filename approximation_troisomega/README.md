# Pré-dimensionnement des rubans 3ω

Donne, pour chaque couche et chaque type de ruban, les plages de fréquence, de largeur et
d'épaisseur d'or, et la longueur du ruban. C'est un calcul analytique de quelques secondes,
à faire avant la simulation Elmer. Portage de `dimensionnement_3omega.m`.

```bash
source env.sh
python approximation_troisomega/main_approx.py              # toutes les couches
python approximation_troisomega/main_approx.py SiC4H AlN    # seulement celles-ci
```

Pour voir les 6 figures du script MATLAB (une par étape du calcul) :

```bash
python approximation_troisomega/main_approx.py SiC4H --figures     # PNG dans figures/SiC4H/
python approximation_troisomega/main_approx.py SiC4H --afficher    # PNG et fenêtres à l'écran
```

L'affichage à l'écran demande `sudo apt install python3-tk`. Sans nom de couche, `--afficher`
ouvre 6 fenêtres par couche, soit 36 : mieux vaut en choisir une.

Le résultat est écrit dans `approximation_troisomega_result.csv` (remplacé à chaque
lancement), avec deux lignes par couche :

- `etroit` : sensible à kx et kz, donne √(kx·kz) ;
- `large` : sensible à kz seul, donne kz.

## Fichiers

| Fichier | Rôle |
|---|---|
| `main_approx.py` | calcule les couches et écrit le CSV |
| `modele.py` | modèle physique, critères et valeurs par défaut du ruban |
| `figures.py` | les 6 figures |
| `couche_<nom>.py` | propriétés d'une couche, avec leurs sources |

Pour ajouter une couche, copier un fichier `couche_*.py`, changer `NOM` et les valeurs : il est
pris en compte automatiquement. Les réglages propres à une couche vont dans `RUBAN` et
`REGLAGES` ; ceux de toutes les couches sont en haut de `modele.py`.

## Comment les plages sont obtenues

1. Fréquence basse : la chaleur doit rester loin de la face arrière et des bouts du ruban.
2. Largeur : ruban étroit si S_kx ≥ 0,35, ruban large si S_kx ≤ 0,01.
3. Fréquence haute : la masse de l'or doit fausser la mesure de moins de 1 %.
4. Épaisseur d'or : la tension doit rester sous `Vmax` dans le pire cas.
5. Les largeurs sont revérifiées avec l'épaisseur réelle du substrat.

## À savoir pour lire le CSV

- **Fréquences** : `f_courant` est la fréquence à mettre dans `config/*.toml` (Elmer).
  `f_puissance` vaut le double ; c'est la convention du fichier MATLAB.
- **Les couches sont traitées comme des plaquettes massives de 300 µm**, pas comme les films
  minces de l'empilement HEMT. Pour ces films, il faut un modèle multicouche.
- **Largeurs, fréquences, R0, V et I valent pour `epaisseur_or_retenue_nm`** (la plus fine
  admissible). Avec un or plus épais, la fréquence haute du ruban large baisse : fixer
  `dH_impose` dans `RUBAN` pour recalculer.
- R0, V1w et I sont donnés à la largeur max du ruban étroit et à la largeur min du ruban large.
- `statut` : `ok`, `a verifier` (un critère n'est pas tenu) ou `aucune solution` ; la colonne
  `remarque` donne la raison.
