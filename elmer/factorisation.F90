!------------------------------------------------------------------------------
!> Factorise la matrice de l'equation de la chaleur seulement quand elle change.
!>
!> Avec des proprietes thermiques et un pas de temps constants, le schema BDF2
!> n'utilise que deux matrices : celle du pas 1 (Euler implicite, demarrage) et
!> celle des pas suivants. Elmer ne propose que "toujours" ou "jamais" refactoriser ;
!> ce petit solveur, execute juste avant HeatSolve, bascule l'option au bon moment.
!>
!> Compilation (faite par setup.sh) :  elmerf90 factorisation.F90 -o factorisation.so
!------------------------------------------------------------------------------
SUBROUTINE Factorisation( Model, Solver, dt, TransientSimulation )
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
  INTEGER :: cible
  LOGICAL :: trouve, matrice_nouvelle

  cible = ListGetInteger( Solver % Values, 'Solveur Cible', trouve )
  IF( .NOT. trouve ) CALL Fatal( 'Factorisation', '"Solveur Cible" manque dans le .sif' )

  matrice_nouvelle = GetTimestep() <= 2 .AND. GetCoupledIter() == 1
  CALL ListAddLogical( Model % Solvers(cible) % Values, &
      'Linear System Refactorize', matrice_nouvelle )
END SUBROUTINE Factorisation
