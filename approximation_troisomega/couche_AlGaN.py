"""AlGaN massif (barriere de 20 nm dans l'empilement).

Liu & Balandin, J. Appl. Phys. 97, 073710 (2005) : Al0.4Ga0.6N ~25 W/(m.K) a 300 K.
Il n'existe pas de plaquette massive d'AlGaN : cas limite, pour situer l'alliage.
"""
NOM = "AlGaN"
X_AL = 0.25           # fraction d'aluminium (a adapter)

ECHANTILLON = dict(
    kx=25.0,       # W/(m.K)  a ajuster selon la fraction d'Al
    kz=25.0,       # W/(m.K)  hors plan
    rho=(1 - X_AL) * 6150 + X_AL * 3255,     # kg/m3   interpolation lineaire GaN-AlN
    cp=(1 - X_AL) * 490 + X_AL * 740,       # J/(kg.K)   interpolation lineaire
    d=300e-6,     # m  epaisseur de l'echantillon (plaquette massive)
    W=10e-3,      # m  largeur de l'echantillon
    Ls=10e-3,     # m  longueur de l'echantillon
)

# Ruban d'or et reglages : seules les valeurs differentes des defauts de modele.py
RUBAN = dict()
REGLAGES = dict()          # ex. dict(theta=0.1, Vmax=10.0, signal="reel")
