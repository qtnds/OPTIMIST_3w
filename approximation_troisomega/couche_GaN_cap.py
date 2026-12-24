"""GaN massif (couche de protection de 5 nm dans l'empilement).

Zheng et al., Phys. Rev. Materials 3, 014601 (2019) : ~200 W/(m.K) a 300 K, isotrope.
Monocristaux mesures en 3-omega : 164 a 224 W/(m.K) (OSTI 1540253).
"""
NOM = "GaN_cap"

ECHANTILLON = dict(
    kx=200.0,       # W/(m.K)  dans le plan
    kz=200.0,       # W/(m.K)  hors plan
    rho=6150.0,     # kg/m3   valeur usuelle, a verifier
    cp=490.0,       # J/(kg.K)   valeur usuelle, a verifier
    d=300e-6,     # m  epaisseur de l'echantillon (plaquette massive)
    W=1.4e-2,      # m  largeur de l'echantillon (1,4 cm)
    Ls=1.4e-2,     # m  longueur de l'echantillon
)

# Ruban d'or et reglages : seules les valeurs differentes des defauts de modele.py
RUBAN = dict()
REGLAGES = dict()          # ex. dict(theta=0.1, Vmax=10.0, signal="reel")
