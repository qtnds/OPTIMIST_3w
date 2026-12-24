"""SiN amorphe massif (passivation de 50 nm dans l'empilement).

Ftouni et al., arXiv:1506.01838 (2015) : LPCVD ~3 W/(m.K), 0,8 J/(g.K) ; PECVD jusqu'a 0,3.
L'hydrogene fait varier k d'un facteur ~2,5 (Phys. Rev. Materials 5, 035604, 2021).
"""
NOM = "SiN"

ECHANTILLON = dict(
    kx=3.0,       # W/(m.K)  LPCVD ; PECVD : 0,3 a 3
    kz=3.0,       # W/(m.K)  amorphe, donc isotrope
    rho=3100.0,     # kg/m3   valeur usuelle, a verifier
    cp=800.0,       # J/(kg.K)
    d=300e-6,     # m  epaisseur de l'echantillon (plaquette massive)
    W=10e-3,      # m  largeur de l'echantillon
    Ls=10e-3,     # m  longueur de l'echantillon
)

# Ruban d'or et reglages : seules les valeurs differentes des defauts de modele.py
RUBAN = dict()
REGLAGES = dict()          # ex. dict(theta=0.1, Vmax=10.0, signal="reel")
