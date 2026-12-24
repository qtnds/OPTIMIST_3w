"""AlN massif (couche de nucleation de 60 nm dans l'empilement).

Cheng et al., Phys. Rev. Materials 4, 044602 (2020) ; AlN massif decrit comme isotrope,
~330 W/(m.K) (Choi et al., par.nsf.gov/10384179) ; films de quelques um : ~320 +/- 42.
La couche de 60 nm aura une conductivite tres inferieure.
"""
NOM = "AlN"

ECHANTILLON = dict(
    kx=320.0,       # W/(m.K)  dans le plan
    kz=320.0,       # W/(m.K)  hors plan
    rho=3255.0,     # kg/m3   valeur usuelle, a verifier
    cp=740.0,       # J/(kg.K)   valeur usuelle, a verifier
    d=300e-6,     # m  epaisseur de l'echantillon (plaquette massive)
    W=10e-3,      # m  largeur de l'echantillon
    Ls=10e-3,     # m  longueur de l'echantillon
)

# Ruban d'or et reglages : seules les valeurs differentes des defauts de modele.py
RUBAN = dict()
REGLAGES = dict()          # ex. dict(theta=0.1, Vmax=10.0, signal="reel")
