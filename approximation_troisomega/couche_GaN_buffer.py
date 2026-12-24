"""GaN massif (couche tampon de 300 nm dans l'empilement).

Zheng et al., Phys. Rev. Materials 3, 014601 (2019) : ~200 W/(m.K) a 300 K, isotrope.
Si le GaN est conducteur, il faut une couche isolante sous le ruban (non modelisee).
"""
NOM = "GaN_buffer"

ECHANTILLON = dict(
    kx=200.0,       # W/(m.K)  dans le plan
    kz=200.0,       # W/(m.K)  hors plan
    rho=6150.0,     # kg/m3   valeur usuelle, a verifier
    cp=490.0,       # J/(kg.K)   valeur usuelle, a verifier
    d=300e-6,     # m  epaisseur de l'echantillon (plaquette massive)
    W=10e-3,      # m  largeur de l'echantillon
    Ls=10e-3,     # m  longueur de l'echantillon
)

# Ruban d'or et reglages : seules les valeurs differentes des defauts de modele.py
RUBAN = dict()
REGLAGES = dict()          # ex. dict(theta=0.1, Vmax=10.0, signal="reel")
