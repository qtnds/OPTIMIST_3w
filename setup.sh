#!/usr/bin/env bash
# =============================================================================
# setup.sh : installe toute la chaine 3-omega sur Ubuntu 26.04 LTS
#   1. dependances systeme (apt)
#   2. Elmer FEM  (compile depuis les sources, ou PPA si un paquet existe)
#   3. ParaView   (apt)
#   4. environnement Python .venv (gmsh, numpy, scipy, matplotlib, pytest)
#   5. fichier env.sh a sourcer avant d'utiliser le projet
#   6. verification de l'installation
#
# Le script peut etre relance sans risque : ce qui est deja fait est saute.
# Ne pas le lancer avec sudo : il demande sudo seulement pour apt.
# =============================================================================
set -Eeuo pipefail
trap 'echo; echo "[ERREUR] setup.sh interrompu a la ligne $LINENO : $BASH_COMMAND" >&2' ERR

PROJET="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ELMER_VERSION="release-26.2.1"
ELMER_DEPOT="https://github.com/ElmerCSC/elmerfem.git"
ELMER_PREFIXE="${ELMER_PREFIXE:-$HOME/.local/opt/elmer-26.2.1}"
SOURCES="${XDG_CACHE_HOME:-$HOME/.cache}/elmer-src"
COEURS="$(nproc)"
AVEC_PARAVIEW=1
FORCER_COMPILATION=0
METHODE="auto"
AVEC_MPI=0

aide() {
  cat <<AIDE
Usage : ./setup.sh [options]
  --elmer auto|ppa|source  origine d'Elmer (defaut : auto = PPA si un paquet
                           existe pour cette version d'Ubuntu, sinon sources)
  --recompiler             recompile Elmer meme s'il est deja installe
  --mpi                    compile Elmer avec OpenMPI et MUMPS (inutile pour ce
                           projet, sert a decouper un tres gros calcul)
  --sans-paraview          n'installe pas ParaView (serveur de calcul)
  --coeurs N               nombre de coeurs pour la compilation (defaut : $COEURS)
  -h, --help               cette aide
Variable : ELMER_PREFIXE   dossier d'installation d'Elmer
                           (defaut : $ELMER_PREFIXE)
AIDE
}

while [ $# -gt 0 ]; do
  case "$1" in
    --elmer)         METHODE="${2:?valeur manquante}"; shift 2 ;;
    --mpi)           AVEC_MPI=1; shift ;;
    --recompiler)    FORCER_COMPILATION=1; shift ;;
    --sans-paraview) AVEC_PARAVIEW=0; shift ;;
    --coeurs)        COEURS="${2:?valeur manquante}"; shift 2 ;;
    -h|--help)       aide; exit 0 ;;
    *) echo "Option inconnue : $1" >&2; aide; exit 2 ;;
  esac
done
case "$METHODE" in auto|ppa|source) ;; *) echo "--elmer : auto, ppa ou source" >&2; exit 2 ;; esac

titre() { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
info()  { printf '    %s\n' "$*"; }

if [ "$(id -u)" -eq 0 ]; then SUDO=(); else SUDO=(sudo); fi
apt_installer() {
  "${SUDO[@]}" env DEBIAN_FRONTEND=noninteractive \
    apt-get install -y --no-install-recommends "$@"
}

# ----------------------------------------------------------------------------
titre "Systeme"
# shellcheck disable=SC1091
. /etc/os-release
info "$PRETTY_NAME, $COEURS coeur(s), projet : $PROJET"
[ "${ID:-}" = "ubuntu" ] || { echo "Ce script est prevu pour Ubuntu." >&2; exit 1; }
[ "$VERSION_ID" = "26.04" ] || info "Attention : script teste sur 26.04, ici $VERSION_ID."

# ----------------------------------------------------------------------------
titre "1/6 Dependances systeme"
"${SUDO[@]}" apt-get update -qq
# compilation d'Elmer, puis bibliotheques graphiques dont le module gmsh a besoin
# (elles sont necessaires meme quand gmsh tourne sans fenetre)
apt_installer \
  build-essential gfortran cmake git ca-certificates curl \
  libopenblas-dev liblapack-dev \
  python3 python3-venv python3-pip \
  libgl1 libglu1-mesa libgomp1 libfontconfig1 \
  libx11-6 libxext6 libxrender1 libxcursor1 libxfixes3 libxft2 libxinerama1

if [ "$AVEC_MPI" -eq 1 ]; then
  apt_installer openmpi-bin libopenmpi-dev libmumps-dev libscalapack-openmpi-dev
fi

# ----------------------------------------------------------------------------
titre "2/6 Elmer FEM"
ppa_disponible() {
  curl -fsIL --max-time 20 -o /dev/null \
    "https://ppa.launchpadcontent.net/elmer-csc-ubuntu/elmer-csc-ppa/ubuntu/dists/${VERSION_CODENAME}/Release"
}
if [ "$METHODE" = "auto" ]; then
  if ppa_disponible; then METHODE="ppa"; else METHODE="source"; fi
  info "Origine retenue : $METHODE"
fi

if [ "$METHODE" = "ppa" ]; then
  apt_installer software-properties-common
  "${SUDO[@]}" add-apt-repository -y ppa:elmer-csc-ubuntu/elmer-csc-ppa
  "${SUDO[@]}" apt-get update -qq
  apt_installer elmerfem-csc
  ELMER_BIN="$(dirname "$(command -v ElmerSolver)")"
elif [ -x "$ELMER_PREFIXE/bin/ElmerSolver" ] && [ "$FORCER_COMPILATION" -eq 0 ]; then
  info "Deja installe dans $ELMER_PREFIXE (--recompiler pour refaire)"
  ELMER_BIN="$ELMER_PREFIXE/bin"
else
  info "Compilation de $ELMER_VERSION (10 a 40 min selon la machine)"
  mkdir -p "$SOURCES"
  if [ ! -d "$SOURCES/elmerfem/.git" ]; then
    git clone --depth 1 --quiet --branch "$ELMER_VERSION" -c advice.detachedHead=false "$ELMER_DEPOT" "$SOURCES/elmerfem"
  fi
  # Une compilation interrompue (Ctrl-C) reprend ou elle en etait
  if [ "$AVEC_MPI" -eq 1 ]; then BUILD="$SOURCES/build-mpi"; else BUILD="$SOURCES/build-serie"; fi
  # Makefile absent : la configuration n'a jamais abouti, on repart de zero
  if [ "$FORCER_COMPILATION" -eq 1 ] || [ ! -f "$BUILD/Makefile" ]; then rm -rf "$BUILD"; fi
  JOURNAL="$SOURCES/compilation.log"
  info "Journal : $JOURNAL"
  OPTIONS=(-DWITH_MPI=FALSE -DWITH_Mumps=FALSE)
  if [ "$AVEC_MPI" -eq 1 ]; then
    # La detection automatique de MUMPS par Elmer echoue avec les bibliotheques
    # partagees d'Ubuntu ("ParMetis library not found") : on les indique donc.
    LIB="/usr/lib/$(gcc -print-multiarch)"
    MUMPS=""
    for b in dmumps zmumps smumps cmumps mumps_common pord scalapack-openmpi; do
      [ -e "$LIB/lib$b.so" ] || { echo "Bibliotheque absente : $LIB/lib$b.so" >&2; exit 1; }
      MUMPS="${MUMPS:+$MUMPS;}$LIB/lib$b.so"
    done
    OPTIONS=(-DWITH_MPI=TRUE -DWITH_Mumps=TRUE
             -DMumps_LIBRARIES="$MUMPS" -DMumps_INCLUDE_DIR=/usr/include)
  fi
  # Tout va dans le journal ; seul l'avancement ("[ 42%]") est affiche
  etape() {
    local texte="$1" ligne pct vu=""; shift
    info "$texte"
    if ! "$@" < /dev/null 2>&1 | tee -a "$JOURNAL" | while IFS= read -r ligne; do
        if [[ "$ligne" =~ ^\[\ *([0-9]+)%\] ]]; then
          pct="${BASH_REMATCH[1]}"
          if [ "$pct" != "$vu" ]; then printf '\r    avancement : %3d %%' "$pct"; vu="$pct"; fi
        fi
      done; then
      echo; tail -n 40 "$JOURNAL" >&2
      echo "[ECHEC] $texte (journal complet : $JOURNAL)" >&2; exit 1
    fi
    echo
  }
  : > "$JOURNAL"
  # Quelques secondes en temps normal. La limite evite d'attendre indefiniment si
  # un programme de test se fige : le journal affiche alors le test en cause.
  etape "Configuration (cmake), moins d'une minute, arret automatique apres 5 min" \
    timeout --foreground "${LIMITE_CONFIGURATION:-300}" \
    cmake -S "$SOURCES/elmerfem" -B "$BUILD" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$ELMER_PREFIXE" \
    -DWITH_OpenMP=TRUE "${OPTIONS[@]}" \
    -DWITH_ELMERGUI=FALSE -DWITH_ElmerIce=FALSE
  etape "Compilation" cmake --build "$BUILD" -j "$COEURS"
  etape "Installation" cmake --install "$BUILD"
  ELMER_BIN="$ELMER_PREFIXE/bin"
fi
info "Elmer : $ELMER_BIN"
# Petit module Fortran du projet (voir elmer/factorisation.F90)
( cd "$PROJET/elmer" && PATH="$ELMER_BIN:$PATH" elmerf90 factorisation.F90 -o factorisation.so > factorisation.log 2>&1 ) \
  || { cat "$PROJET/elmer/factorisation.log" >&2; exit 1; }
rm -f "$PROJET/elmer/factorisation.log"
info "Module compile : elmer/factorisation.so"

# ----------------------------------------------------------------------------
titre "3/6 ParaView"
if [ "$AVEC_PARAVIEW" -eq 1 ]; then
  # python3-paraview fournit paraview.simple, dont pvbatch a besoin pour les scripts
  apt_installer paraview python3-paraview
else
  info "Saute (--sans-paraview)"
fi

# ----------------------------------------------------------------------------
titre "4/6 Environnement Python (.venv)"
[ -x "$PROJET/.venv/bin/python" ] || python3 -m venv "$PROJET/.venv"
"$PROJET/.venv/bin/python" -m pip install --quiet --upgrade pip
"$PROJET/.venv/bin/python" -m pip install --quiet -r "$PROJET/requirements.txt"

# ----------------------------------------------------------------------------
titre "5/6 env.sh"
cat > "$PROJET/env.sh" <<ENV
# Genere par setup.sh. A charger dans chaque terminal :  source env.sh
export ELMER_HOME="$(dirname "$ELMER_BIN")"
export PATH="$ELMER_BIN:\$PATH"
export LD_LIBRARY_PATH="$(dirname "$ELMER_BIN")/lib/elmersolver\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}"
source "$PROJET/.venv/bin/activate"
ENV
info "Ecrit : $PROJET/env.sh"

# ----------------------------------------------------------------------------
titre "6/6 Verification"
# shellcheck disable=SC1091
set +u; . "$PROJET/env.sh"; set -u
for outil in ElmerSolver ElmerGrid; do
  command -v "$outil" > /dev/null || { echo "$outil introuvable" >&2; exit 1; }
  info "$outil : $(command -v "$outil")"
done
if [ "$AVEC_PARAVIEW" -eq 1 ]; then info "ParaView : $(command -v paraview), $(command -v pvbatch)"; fi
python -c 'import gmsh, numpy, scipy, matplotlib; print("    gmsh", gmsh.__version__, "| numpy", numpy.__version__, "| scipy", scipy.__version__)'
( cd "$PROJET" && python -m pytest -q tests )

titre "Installation terminee"
info "source env.sh"
info "python main.py --config config/rapide.toml     # essai court"
info "python main.py                                 # tutoriel complet"