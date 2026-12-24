!------------------------------------------------------------------------------
!> Equation de la chaleur 2D en regime harmonique, T(x,y,t) = Re( T(x,y) exp(i w t) ) :
!>
!>     i w C T - d/dx( kx dT/dx ) - d/dy( ky dT/dy ) = source
!>
!> Le solveur parcourt lui-meme les frequences et, pour chacune, les cas demandes
!> (nominal, kx perturbe, ky perturbe), sur le meme maillage. Il ecrit la moyenne
!> complexe de T sur la frontiere marquee "Ruban" :  f  cas  Re  Im
!------------------------------------------------------------------------------
SUBROUTINE ChaleurHarmonique( Model, Solver, dt, Transient )
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  TYPE(Element_t), POINTER :: Element
  TYPE(ValueList_t), POINTER :: Params, Liste
  REAL(KIND=dp), POINTER :: Freq(:,:), Fx(:,:), Fy(:,:)
  REAL(KIND=dp) :: Norm, omega, mre, mim, longueur
  INTEGER :: i, j, t, n, u
  LOGICAL :: trouve

  Params => GetSolverParams()
  CALL GetConstRealArray( Params, Freq, 'Frequences', trouve )
  IF( .NOT. trouve ) CALL Fatal( 'ChaleurHarmonique', '"Frequences" manque' )
  CALL GetConstRealArray( Params, Fx, 'Facteurs kx', trouve )
  CALL GetConstRealArray( Params, Fy, 'Facteurs ky', trouve )

  OPEN( NEWUNIT=u, FILE='ruban.dat', STATUS='REPLACE' )
  DO i = 1, SIZE( Freq, 1 )
    omega = 2 * PI * Freq(i,1)
    DO j = 1, SIZE( Fx, 1 )
      CALL DefaultInitialize()
      DO t = 1, GetNOFActive()
        Element => GetActiveElement(t)
        n = GetElementNOFNodes()
        CALL MatriceVolume( Element, n, Fx(j,1), Fy(j,1) )
      END DO
      CALL DefaultFinishBulkAssembly()
      DO t = 1, GetNOFBoundaryElements()
        Element => GetBoundaryElement(t)
        IF( .NOT. ActiveBoundaryElement() ) CYCLE
        n = GetElementNOFNodes()
        CALL FluxFrontiere( Element, n )
      END DO
      CALL DefaultFinishBoundaryAssembly()
      CALL DefaultFinishAssembly()
      CALL DefaultDirichletBCs()
      Norm = DefaultSolve()

      mre = 0; mim = 0; longueur = 0
      DO t = 1, GetNOFBoundaryElements()
        Element => GetBoundaryElement(t)
        IF( .NOT. ActiveBoundaryElement() ) CYCLE
        Liste => GetBC()
        IF( .NOT. ASSOCIATED( Liste ) ) CYCLE
        IF( .NOT. GetLogical( Liste, 'Ruban', trouve ) ) CYCLE
        n = GetElementNOFNodes()
        CALL Moyenne( Element, n )
      END DO
      WRITE( u, '(ES24.16,I4,2ES24.16)' ) Freq(i,1), j, mre/longueur, mim/longueur
    END DO
  END DO
  CLOSE( u )

CONTAINS

  SUBROUTINE MatriceVolume( Element, n, sx, sy )
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, p, q, g
    REAL(KIND=dp) :: sx, sy, kx, ky, C, source, detJ, poids, a, m
    REAL(KIND=dp) :: Basis(n), dB(n,3), K(2*n,2*n), F(2*n)
    LOGICAL :: ok, perturbe
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(ValueList_t), POINTER :: Mat, Corps

    Mat => GetMaterial()
    kx = GetCReal( Mat, 'Conductivite x' );  ky = GetCReal( Mat, 'Conductivite y' )
    C  = GetCReal( Mat, 'Capacite' )
    perturbe = GetLogical( Mat, 'Perturbe', ok )
    IF( perturbe ) THEN
      kx = kx * sx;  ky = ky * sy
    END IF
    source = 0
    Corps => GetBodyForce()
    IF( ASSOCIATED( Corps ) ) source = GetCReal( Corps, 'Source', ok )

    CALL GetElementNodes( Nodes )
    K = 0; F = 0
    IP = GaussPoints( Element )
    DO g = 1, IP % n
      ok = ElementInfo( Element, Nodes, IP % u(g), IP % v(g), IP % w(g), detJ, Basis, dB )
      poids = IP % s(g) * detJ
      DO p = 1, n
        DO q = 1, n
          a = poids * ( kx * dB(p,1) * dB(q,1) + ky * dB(p,2) * dB(q,2) )
          m = poids * omega * C * Basis(p) * Basis(q)
          K(2*p-1,2*q-1) = K(2*p-1,2*q-1) + a;  K(2*p-1,2*q) = K(2*p-1,2*q) - m
          K(2*p,  2*q-1) = K(2*p,  2*q-1) + m;  K(2*p,  2*q) = K(2*p,  2*q) + a
        END DO
        F(2*p-1) = F(2*p-1) + poids * source * Basis(p)
      END DO
    END DO
    CALL DefaultUpdateEquations( K, F )
  END SUBROUTINE MatriceVolume

  SUBROUTINE FluxFrontiere( Element, n )
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, p, g
    REAL(KIND=dp) :: flux, detJ, Basis(n), K(2*n,2*n), F(2*n)
    LOGICAL :: ok
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(ValueList_t), POINTER :: CL

    CL => GetBC()
    IF( .NOT. ASSOCIATED( CL ) ) RETURN
    flux = GetCReal( CL, 'Flux', ok )
    IF( .NOT. ok ) RETURN
    CALL GetElementNodes( Nodes )
    K = 0; F = 0
    IP = GaussPoints( Element )
    DO g = 1, IP % n
      ok = ElementInfo( Element, Nodes, IP % u(g), IP % v(g), IP % w(g), detJ, Basis )
      DO p = 1, n
        F(2*p-1) = F(2*p-1) + IP % s(g) * detJ * flux * Basis(p)
      END DO
    END DO
    CALL DefaultUpdateEquations( K, F )
  END SUBROUTINE FluxFrontiere

  SUBROUTINE Moyenne( Element, n )
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, g
    REAL(KIND=dp) :: detJ, Basis(n), T(2,n)
    LOGICAL :: ok
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP

    CALL GetElementNodes( Nodes )
    CALL GetVectorLocalSolution( T )
    IP = GaussPoints( Element )
    DO g = 1, IP % n
      ok = ElementInfo( Element, Nodes, IP % u(g), IP % v(g), IP % w(g), detJ, Basis )
      mre = mre + IP % s(g) * detJ * SUM( Basis(1:n) * T(1,1:n) )
      mim = mim + IP % s(g) * detJ * SUM( Basis(1:n) * T(2,1:n) )
      longueur = longueur + IP % s(g) * detJ
    END DO
  END SUBROUTINE Moyenne

END SUBROUTINE ChaleurHarmonique
