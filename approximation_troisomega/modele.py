"""Dimensionnement de deux rubans 3-omega sur un substrat anisotrope.

Portage Python de dimensionnement_3omega.m (memes noms, memes criteres) :
  ETROIT : sensible a kx et kz (etalement lateral)     -> donne sqrt(kx kz)
  LARGE  : sensible a kz seul (conduction 1D dessous)  -> donne kz (avec C)

Modele : ruban 2D infiniment long, flux uniforme.
  Z = 1/(pi L) int_0^inf sin^2(kb)/(kb)^2 g(md)/(kz m) dk
  m = sqrt((kx k^2 + i omega_H C)/kz), g = tanh (isotherme) ou coth (adiabatique)
Substrat semi-infini : Z = F(xi)/(pi L sqrt(kx kz)), xi = b/lambda_x.

CONVENTION : ici f est la frequence de la PUISSANCE = 2 x frequence du courant.

References : Cahill, RSI 61 (1990) 802 ; Dames, Annu. Rev. Heat Transfer 16 (2013)
7-49 ; Borca-Tasciuc et al., RSI 72 (2001) 2139.
"""
from __future__ import annotations

from functools import lru_cache
from types import SimpleNamespace

import numpy as np

# ------------------------------------------------------------ valeurs par defaut
RUBAN = dict(
    dH=(50e-9, 300e-9),    # m   plage d'epaisseur etudiee
    dH_impose=None,        # m   epaisseur imposee (None = optimum calcule)
    CH=2.49e6,             # J/(m3.K) capacite volumique de l'or
    rho_e=2.44e-8,         # ohm.m    resistivite de l'or massif
    lambda_e=37.7e-9,      # m   libre parcours moyen des electrons de l'or a 300 K
    p_surf=(0.0, 0.7),     # reflexions speculaires en surface (plage)
    R_gb=(0.1, 0.45),      # reflexion aux joints de grains (plage)
    u_dH=5e-9,             # m   incertitude sur l'epaisseur deposee
    w_litho=0.5e-6,        # m   largeur minimale realisable
    marge_plots=1e-3,      # m   longueur prise par les plots a chaque bout
)
REGLAGES = dict(
    fmin=10.0, fmax=1e6,   # Hz  bornes de l'electronique (frequence de puissance)
    r_d=2.0,               # d/lambda_z minimal
    r_L=4.7,               # (L/2)/lambda_x minimal
    r_lat=3.0,             # ecart entre rubans et aux bords / lambda_x
    err_masse=0.01,        # erreur toleree due a la masse du ruban
    S_etroit=0.35,         # ruban etroit : S_kx >= 0,35
    S_large=0.01,          # ruban large  : S_kx <= 0,01
    n_dec_etroit=1.0,      # etendue de la plage de frequence, en decades
    n_dec_large=0.5,
    signal="reel",         # "reel" (methode de la pente) ou "module"
    face_arriere="isotherme",   # ou "adiabatique"
    theta=0.1,             # K   amplitude d'oscillation visee
    Vmax=10.0,             # V   tension efficace maximale de la source
    Jmax=np.inf,           # A/m2
    Imax=np.inf,           # A
)
ECHANTILLON = ("kx", "kz", "rho", "cp", "d", "W", "Ls")


class PasDeSolution(ValueError):
    """Aucune epaisseur d'or ne satisfait tous les criteres."""


def _completer(valeurs: dict, defauts: dict, nom: str) -> SimpleNamespace:
    if inconnues := set(valeurs) - set(defauts):
        raise KeyError(f"{nom} : cle(s) inconnue(s) {sorted(inconnues)}")
    return SimpleNamespace(**{**defauts, **valeurs})


# ------------------------------------------------------- integrale du ruban
@lru_cache(maxsize=1)
def _noeuds():
    """Gauss-Legendre (16 points) sur [n pi, (n+1) pi], intervalles log pres de 0."""
    x, w = np.polynomial.legendre.leggauss(16)
    e = np.concatenate([np.logspace(-10, np.log10(np.pi), 120), np.arange(2, 2001) * np.pi])
    a, c = e[:-1, None], e[1:, None]
    U = ((c - a) / 2 * x + (c + a) / 2).ravel()
    W = ((c - a) / 2 * w).ravel()
    return U, W * (np.sin(U) / U) ** 2, 1 / (4 * e[-1] ** 2)   # noeuds, poids, reste


def F_semi(xi):
    """F(xi) = int_0^inf sin^2 u / (u^2 sqrt(u^2 + i xi^2)) du"""
    U, W, reste = _noeuds()
    xi = np.atleast_1d(xi).astype(float)
    return np.array([np.sum(W / np.sqrt(U**2 + 1j * x**2)) for x in xi]) + reste


def _signal(Z, typ):
    return np.abs(Z) if typ == "module" else np.real(Z)


def _seuil(xi, S, niveau):
    """Premier xi ou S traverse `niveau` (interpolation en log)."""
    i = np.flatnonzero(np.diff(np.sign(S - niveau)))
    if not len(i):
        raise PasDeSolution(f"seuil de sensibilite {niveau:g} non atteint")
    i = i[0]
    t = (niveau - S[i]) / (S[i + 1] - S[i])
    return 10 ** (np.log10(xi[i]) + t * np.log10(xi[i + 1] / xi[i]))


def _bissection(critere, a, b, garder_bas):
    """Plus grande (garder_bas) ou plus petite largeur de [a, b] qui verifie critere."""
    for _ in range(25):
        m = np.sqrt(a * b)
        if critere(m) == garder_bas:
            a = m
        else:
            b = m
    return a if garder_bas else b


# ------------------------------------------------------------ dimensionnement
def dimensionner(ech: dict, rub: dict | None = None, opt: dict | None = None) -> dict:
    """Renvoie longueur, epaisseurs d'or et, par ruban, largeurs et frequences (SI)."""
    if set(ech) != set(ECHANTILLON):
        raise KeyError(f"ECHANTILLON doit contenir exactement {ECHANTILLON}")
    ech = SimpleNamespace(**ech)
    rub = _completer(rub or {}, RUBAN, "RUBAN")
    opt = _completer(opt or {}, REGLAGES, "REGLAGES")
    if opt.signal not in ("reel", "module"):
        raise ValueError('signal vaut "reel" ou "module"')
    if opt.face_arriere not in ("isotherme", "adiabatique"):
        raise ValueError('face_arriere vaut "isotherme" ou "adiabatique"')

    C = ech.rho * ech.cp
    Dx, Dz, keff = ech.kx / C, ech.kz / C, np.sqrt(ech.kx * ech.kz)
    lam = lambda D, f: np.sqrt(D / (2 * np.pi * f))
    f_lam = lambda D, l: D / (2 * np.pi * l**2)
    L = ech.Ls - 2 * rub.marge_plots
    if L <= 0:
        raise PasDeSolution("echantillon trop court pour les plots")

    # 1. Borne basse de frequence : substrat semi-infini et ruban infiniment long
    f_lo = max(opt.fmin, f_lam(Dz, ech.d / opt.r_d), f_lam(Dx, L / 2 / opt.r_L))

    # 2. Seuils universels de largeur : S_kx(xi) pour un substrat semi-infini
    xi, h = np.logspace(-3, 3, 241), 1e-3
    pente = (np.log(_signal(F_semi(xi * (1 + h)), opt.signal))
             - np.log(_signal(F_semi(xi * (1 - h)), opt.signal))) / np.log((1 + h) / (1 - h))
    S_kx = 0.5 * (1 + pente)
    xi_n, xi_w = _seuil(xi, S_kx, opt.S_etroit), _seuil(xi, S_kx, opt.S_large)

    # 3. Borne haute de frequence : une partie de la puissance chauffe l'or
    Fn = abs(F_semi(xi_n)[0])
    f_haut_large = lambda e: min(opt.fmax, f_lam(Dz, rub.CH * e / (C * opt.err_masse)))
    f_haut_etroit = lambda e: min(opt.fmax, (opt.err_masse * np.pi * keff
                                             / (2 * xi_n * Fn * rub.CH * e)) ** 2 / Dx / (2 * np.pi))

    # 4. Epaisseur d'or : effets de taille sur la resistivite (surfaces et joints)
    def resistivite(e):
        """(moyenne, basse, haute) ; la valeur haute sert au pire cas."""
        r = lambda p, R: rub.rho_e * (1 + rub.lambda_e / e * (3 / 8 * (1 - p) + 1.5 * R / (1 - R)))
        return (r(np.mean(rub.p_surf), np.mean(rub.R_gb)),
                r(max(rub.p_surf), min(rub.R_gb)), r(min(rub.p_surf), max(rub.R_gb)))

    def bilan(w, e, bande):
        Z = F_semi(w / 2 / lam(Dx, np.sqrt(bande[0] * bande[1])))[0] / (np.pi * L * keff)   # K/W
        Q0 = opt.theta / abs(Z)                                # W = R0 I_eff^2
        R0 = resistivite(e)[0] * L / (w * e)
        I = np.sqrt(Q0 / R0)
        mince = max(e - rub.u_dH, 1e-9)                        # pire cas
        R0_haut = resistivite(mince)[2] * L / (w * mince)
        return dict(R0=R0, Q0=Q0, I=I, V1w=I * R0, V_pire=np.sqrt(Q0 * R0_haut),
                    J_pire=np.sqrt(Q0 / R0_haut) / (w * mince))

    def plages(e):
        f_h = f_haut_large(e)
        fl = (max(f_lo, f_h / 10**opt.n_dec_large), f_h)
        fe = (f_lo, f_lo * 10**opt.n_dec_etroit)
        wl = (2 * xi_w * lam(Dx, fl[0]), ech.W / 2)
        we = (rub.w_litho, 2 * xi_n * lam(Dx, fe[1]))
        el_e, el_l = bilan(we[1], e, fe), bilan(wl[0], e, fl)
        criteres = {
            "plage de frequence du ruban large trop etroite": f_h >= f_lo * 10**opt.n_dec_large,
            "plage de frequence du ruban etroit trop etroite": f_haut_etroit(e) >= fe[1],
            "ruban large plus large que W/2": wl[0] <= wl[1],
            "ruban etroit plus fin que la lithographie": we[0] <= we[1],
            "Vmax depassee": max(el_e["V_pire"], el_l["V_pire"]) <= opt.Vmax,
            "Jmax depassee": max(el_e["J_pire"], el_l["J_pire"]) <= opt.Jmax,
            "Imax depasse": max(el_e["I"], el_l["I"]) <= opt.Imax,
            "echantillon trop petit pour les deux rubans":
                (ech.W - we[1] - wl[0]) / 3 >= opt.r_lat * lam(Dx, f_lo),
        }
        return SimpleNamespace(fe=fe, fl=fl, we=we, wl=wl, el_e=el_e, el_l=el_l, criteres=criteres,
                               ok=all(criteres.values()))

    epaisseurs = np.linspace(*rub.dH, 61)
    essais = [plages(e) for e in epaisseurs]
    admises = [e for e, p in zip(epaisseurs, essais) if p.ok]
    if not admises:
        toujours = [n for n in essais[0].criteres if not any(p.criteres[n] for p in essais)]
        raise PasDeSolution(" ; ".join(toujours) or "criteres incompatibles entre eux")
    e_ret = admises[0] if rub.dH_impose is None else rub.dH_impose
    P = plages(e_ret)

    # 5. Verification avec l'epaisseur finie du substrat, et correction des largeurs
    U, W, reste = _noeuds()

    def Z_fini(freqs, w, kx, kz, face):
        """Impedance (a un facteur pi L pres) avec l'epaisseur d du substrat."""
        res = []
        for f in freqs:
            m = np.sqrt((kx * (2 * U / w) ** 2 + 2j * np.pi * f * C) / kz)
            md = m * ech.d
            g, bas = np.ones_like(md), md.real < 20
            g[bas] = np.tanh(md[bas]) if face == "isotherme" else 1 / np.tanh(md[bas])
            res.append(np.sum(W * g / (kz * m)) / (w / 2) + reste / np.sqrt(kx * kz))
        return _signal(np.array(res), opt.signal)

    def S_fini(freqs, w, face, param, dl=0.01):
        """Sensibilite reduite au parametre "kx" ou "kz"."""
        k = lambda s: (ech.kx * (s if param == "kx" else 1), ech.kz * (s if param == "kz" else 1))
        return -np.log(Z_fini(freqs, w, *k(1 + dl), face) / Z_fini(freqs, w, *k(1 - dl), face)) \
            / np.log((1 + dl) / (1 - dl))

    fe, fl = np.geomspace(*P.fe, 9), np.geomspace(*P.fl, 7)
    crit_e = lambda w: bool(np.all(S_fini(fe, w, opt.face_arriere, "kx") >= opt.S_etroit))
    crit_l = lambda w: bool(np.all(S_fini(fl, w, opt.face_arriere, "kx") <= opt.S_large))
    we_max, wl_min, remarque_e, remarque_l = P.we[1], P.wl[0], "", ""
    if not crit_e(we_max):
        if crit_e(P.we[0]):
            we_max = _bissection(crit_e, P.we[0], we_max, True)
            remarque_e = "largeur max reduite (epaisseur finie du substrat)"
        else:
            we_max, remarque_e = P.we[0], "critere S_kx non tenu, meme a la largeur min"
    if not crit_l(wl_min):
        if crit_l(P.wl[1]):
            wl_min = _bissection(crit_l, wl_min, P.wl[1], False)
            remarque_l = "largeur min augmentee (epaisseur finie du substrat)"
        else:
            wl_min, remarque_l = P.wl[1], "critere S_kx non tenu, meme a la largeur max"

    def ruban(largeur, bande, w_ref, remarque):
        el = bilan(w_ref, e_ret, bande)
        return dict(largeur=largeur, f_puissance=bande, f_courant=(bande[0] / 2, bande[1] / 2),
                    R0=el["R0"], V1w=el["V1w"], I=el["I"], remarque=remarque)

    return dict(
        longueur=L, epaisseur_or=(admises[0], admises[-1]), epaisseur_or_retenue=e_ret,
        epaisseur_admise=P.ok,
        etroit=ruban((P.we[0], we_max), P.fe, P.we[1], remarque_e),
        large=ruban((wl_min, P.wl[1]), P.fl, P.wl[0], remarque_l),
        interne=SimpleNamespace(       # grandeurs intermediaires, pour figures.py
            ech=ech, rub=rub, opt=opt, C=C, Dx=Dx, Dz=Dz, keff=keff, L=L, lam=lam, f_lo=f_lo,
            xi=xi, S_kx=S_kx, S_C=-0.5 * pente, xi_n=xi_n, xi_w=xi_w, Fn=Fn,
            f_haut_large=f_haut_large, resistivite=resistivite, S_fini=S_fini,
            epaisseurs=epaisseurs, essais=essais, P=P, we_max=we_max, wl_min=wl_min),
    )
