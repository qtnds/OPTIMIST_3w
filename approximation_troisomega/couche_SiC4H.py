"""SiC 4H semi-isolant (substrat).

Conductivites : Qian, Jiang & Yang, Mater. Today Phys. 3 (2017) 70 (TDTR, 300 K).
"""
NOM = "SiC4H"

ECHANTILLON = dict(
    kx=471.0,       # W/(m.K)  dans le plan
    kz=324.0,       # W/(m.K)  selon l'axe c
    rho=3210.0,     # kg/m3   valeur usuelle, a verifier
    cp=690.0,       # J/(kg.K)   valeur usuelle, a verifier
    d=300e-6,     # m  epaisseur de l'echantillon (plaquette massive)
    W=10e-3,      # m  largeur de l'echantillon
    Ls=10e-3,     # m  longueur de l'echantillon
)

# Ruban d'or et reglages : seules les valeurs differentes des defauts de modele.py
RUBAN = dict(w_litho=2e-6)
REGLAGES = dict()          # ex. dict(theta=0.1, Vmax=10.0, signal="reel")
