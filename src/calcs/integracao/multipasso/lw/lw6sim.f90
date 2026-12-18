! ************************************************************
!! METODO NUMERICO: Lambert-Watson Simetrico de 6ª Ordem
!
! Objetivos:
!   Aplicacao do metodo simetrico de Lambert e Watson de 6ª 
!   Ordem. Publicado em Lambert e Watson (1976), metodo IV.
!
! Modificado:
!   17 de dezembro de 2026 (criado)
!   17 de dezembro de 2026 (modificado)
!
! Autoria:
!   oap
!
MODULE lw6sim
  USE tipos
  USE OMP_LIB
  USE integrador
  USE json_utils_mod

  IMPLICIT NONE
  PRIVATE
  PUBLIC integracao_lw6sim

  TYPE, EXTENDS(integracao) :: integracao_lw6sim

    CONTAINS
      PROCEDURE :: metodo, metodo_mi
      PROCEDURE :: iniciar => iniciar_lw6sim

  END TYPE

CONTAINS

SUBROUTINE iniciar_lw6sim (self, infos, timestep, massas, auxiliar)
  IMPLICIT NONE
  class(integracao_lw6sim), INTENT(INOUT) :: self
  TYPE(json_value), POINTER, INTENT(IN) :: infos
  REAL(pf), INTENT(IN), ALLOCATABLE :: massas(:)
  LOGICAL,  INTENT(IN), OPTIONAL :: auxiliar
  REAL(pf), INTENT(IN)              :: timestep
  
  CALL iniciar_base(self, infos, timestep, massas, .FALSE.)
  self % multipasso = 6

  ALLOCATE(self % rs_ant(self%multipasso, self % N, self % dim))
  ALLOCATE(self % ps_ant(self%multipasso, self % N, self % dim))
  ALLOCATE(self % fs_ant(self%multipasso, self % N, self % dim))

END SUBROUTINE

! ************************************************************
!! Metodo numerico
!
! Objetivos:
!   Aplicacao do metodo em si.
!
! Modificado:
!   17 de dezembro de 2026
!
! Autoria:
!   oap
!
SUBROUTINE metodo (self, R, P, FSomas)
  IMPLICIT NONE
  CLASS(integracao_lw6sim), INTENT(INOUT) :: self
  REAL(pf), DIMENSION(self%N, self%dim), INTENT(INOUT) :: R, P, FSomas
  REAL(pf), DIMENSION(self%N, self%dim) :: R_atual, F_atual, R_soma, F_soma
  REAL(pf) :: h
  INTEGER :: i

  h = self % h
  R_atual = R
  F_atual = FSomas

  R_soma = 2.0_pf * R_atual
  R_soma = R_soma - 2.0_pf * self % Rs_ant(self % mp_rb(1),:,:)
  R_soma = R_soma + 2.0_pf * self % Rs_ant(self % mp_rb(2),:,:)
  R_soma = R_soma - 2.0_pf * self % Rs_ant(self % mp_rb(3),:,:)
  R_soma = R_soma + 2.0_pf * self % Rs_ant(self % mp_rb(4),:,:)
  R_soma = R_soma - self % Rs_ant(self % mp_rb(5),:,:)

  F_soma = (317.0_pf/240.0_pf) * (F_atual + self % Fs_ant(self % mp_rb(4),:,:))
  F_soma = F_soma - (31.0_pf/30.0_pf)   * self % Fs_ant(self % mp_rb(1),:,:)
  F_soma = F_soma - (31.0_pf/30.0_pf)   * self % Fs_ant(self % mp_rb(3),:,:)
  F_soma = F_soma + (291.0_pf/120.0_pf) * self % Fs_ant(self % mp_rb(2),:,:)

  R = R_soma + h*h * F_soma * self % massasInvertidas
  FSomas = self % forcas(R)

  F_soma = 367.0_pf * FSomas                             &
         + 540.0_pf * F_atual                            &
         - 282.0_pf * self % Fs_ant(self % mp_rb(1),:,:) &
         + 116.0_pf * self % Fs_ant(self % mp_rb(2),:,:) &
         -  21.0_pf * self % Fs_ant(self % mp_rb(3),:,:)

  self % Rs_ant(self % mp_rb(),:,:) = R_atual
  self % Fs_ant(self % mp_rb(),:,:) = F_atual
  self % Ps_ant(self % mp_rb(),:,:) = P

  P = (R - R_atual)/h + (h/1440.0_pf) * F_soma * self % massasInvertidas
  DO i = 1, self % N
    P(i,:) = P(i,:) * self % m(i)
  END DO
END SUBROUTINE metodo

! ************************************************************
!! Metodo numerico
!
! Objetivos:
!   Aplicacao do metodo em si.
!
! Modificado:
!   17 de dezembro de 2026
!
! Autoria:
!   oap
!
SUBROUTINE metodo_mi (self, R, P, FSomas)
  IMPLICIT NONE
  CLASS(integracao_lw6sim), INTENT(INOUT) :: self
  REAL(pf), DIMENSION(self%N, self%dim), INTENT(INOUT) :: R, P, FSomas
  REAL(pf), DIMENSION(self%N, self%dim) :: R_atual, F_atual, aux, ace
  REAL(pf) :: cnst
  INTEGER :: i

  cnst = self % h * self % h * self % m_esc
  R_atual = R
  F_atual = FSomas

  aux = 2.0_pf * R_atual
  aux = aux - 2.0_pf * self % Rs_ant(self % mp_rb(1),:,:)
  aux = aux + 2.0_pf * self % Rs_ant(self % mp_rb(2),:,:)
  aux = aux - 2.0_pf * self % Rs_ant(self % mp_rb(3),:,:)
  aux = aux + 2.0_pf * self % Rs_ant(self % mp_rb(4),:,:)
  aux = aux - self % Rs_ant(self % mp_rb(5),:,:)

  ace = (317.0_pf/240.0_pf) * (F_atual + self % Fs_ant(self % mp_rb(4),:,:))
  ace = ace - (31.0_pf/30.0_pf)   * self % Fs_ant(self % mp_rb(1),:,:)
  ace = ace - (31.0_pf/30.0_pf)   * self % Fs_ant(self % mp_rb(3),:,:)
  ace = ace + (291.0_pf/120.0_pf) * self % Fs_ant(self % mp_rb(2),:,:)

  R = aux + cnst * ace
  FSomas = self % forcas(R)

  ace = 367.0_pf * FSomas                             &
      + 540.0_pf * F_atual                            &
      - 282.0_pf * self % Fs_ant(self % mp_rb(1),:,:) &
      + 116.0_pf * self % Fs_ant(self % mp_rb(2),:,:) &
      -  21.0_pf * self % Fs_ant(self % mp_rb(3),:,:)

  self % Rs_ant(self % mp_rb(),:,:) = R_atual
  self % Fs_ant(self % mp_rb(),:,:) = F_atual
  self % Ps_ant(self % mp_rb(),:,:) = P

  P = (R - R_atual)/self % h + (self % h * self % m_esc/1440.0_pf) * ace
  P = P * self % m_esc
END SUBROUTINE metodo_mi

END MODULE lw6sim