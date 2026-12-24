"""Tests rapides, sans Elmer : FFT, formule de k, solution analytique, maillage Gmsh."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

RACINE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RACINE))
from troisomega import analyse, analytique, calcul, maillage, parametres  # noqa: E402


@pytest.fixture
def cfg():
    return parametres.lire(RACINE / "config" / "tutoriel.toml")


def test_grandeurs_derivees_du_pdf(cfg):
    p = cfg.physique
    assert p.J0 == pytest.approx(2e9)
    assert p.R0 == pytest.approx(2.0067, abs=1e-4)
    assert p.V0 == pytest.approx(0.1204)
    assert p.Prms == pytest.approx(0.003612)
    assert len(parametres.frequences(cfg)) == 11


def test_fft_retrouve_amplitude_et_phase(cfg):
    f, n = 7.0, cfg.temps.pas_par_periode
    t = np.arange(1, cfg.temps.N * n + 1) / (f * n)
    w = 2 * np.pi * f
    s = 0.2 + 0.12 * np.cos(w * t) + 3e-4 * np.cos(3 * w * t - 0.4)
    c = analyse.harmoniques(t, s, cfg)
    assert c[0].real == pytest.approx(0.2)
    assert c[1] == pytest.approx(0.12, abs=1e-12)
    assert c[3] == pytest.approx(3e-4 * np.exp(-0.4j), abs=1e-12)


def test_cahill_limite_logarithmique(cfg):
    """A basse frequence : dT = P/(pi L k) [ln(D/(b^2 2w))/2 + 0.923 - i pi/4]."""
    p, f = cfg.physique, 1e-5
    attendu = p.Prms / (math.pi * p.L * p.k_nano) * (
        0.5 * math.log(p.D_nano / ((p.w / 2) ** 2 * 4 * math.pi * f)) + 1.5 - np.euler_gamma
        - 1j * math.pi / 4)
    assert analytique.delta_T(p, f) == pytest.approx(attendu, rel=1e-4)


def test_formule_de_k(cfg):
    p = cfg.physique
    v = [analytique.V3omega(p, f).real for f in (1e-5, 1e-3)]
    assert analyse.conductivite(p, 1e-5, 1e-3, *v) == pytest.approx(p.k_nano, rel=1e-3)


def test_modele_sif_complet(cfg, tmp_path):
    d = calcul.ecrire_cas(cfg, np.float64(1.0), tmp_path / "m" / "maillage", tmp_path / "cas")
    texte = (d / "case.sif").read_text()
    assert "@" not in texte and "np." not in texte
    assert "ResultOutputSolver" in texte        # 1 Hz est dans [paraview] frequences


def test_raison_geometrique():
    q = maillage.raison_geometrique(1.0, 1e-5, 12)
    assert sum(1e-5 * q**i for i in range(12)) == pytest.approx(1.0)
