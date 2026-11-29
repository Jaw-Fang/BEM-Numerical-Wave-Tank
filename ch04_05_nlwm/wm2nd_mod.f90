!=======================================================================
!  WM2ND : SECOND-ORDER MONOCHROMATIC WAVEMAKER THEORY (2-D FLUME)
!          PISTON OR FLAP (HINGED AT THE BOTTOM)
!
!  Eigenfunction-expansion formulation (Madsen 1971; Schaffer 1996):
!  first-order progressive + evanescent modes, second-order bound
!  solution for every (m,n) mode pair, and the free second-order
!  waves (progressive + evanescent) that make the total second-order
!  potential satisfy the wavemaker condition.  No second-order
!  wavemaker control signal (the paddle moves sinusoidally), i.e.
!  the free second harmonic is the "spurious" free wave.
!
!  Convention:  u = +grad(phi), z upward, SWL z=0, bottom z=-h,
!  paddle at x=0, waves propagate towards +x.
!  Paddle displacement   xi(z,t) = Re{ X f(z) exp(-i w t) }
!      f = 1 (piston)  or  (z+h)/h (flap)
!  NLWM (BEM) uses  DISP = -S cos(w t)  =>  X = -S  (see WM2INIT).
!
!  All depth integrals are evaluated analytically.
!
!  Usage from another program (e.g. NLWM):
!      USE WM2ND
!      CALL WM2INIT(H, T, S, IWM, NMODE)     ! once
!      CALL WM2ETA(X, TIME, ETA1, ETA2)      ! eta at (x,t), 1st & 2nd order
!      CALL WM2AMP(X, A1, A2, P1, P2)        ! harmonic amplitudes / phases
!      X2 = WM2CTRL()                        ! 2nd-order control amplitude
!  Far-field quantities after WM2INIT:  K0, KF0, A1FAR, A2BOUND, A2FREE
!
!  Revision 2026-10-22 (Fortran version of wm2_second_order_wavemaker.py)
!=======================================================================
MODULE WM2ND
  IMPLICIT NONE
  INTEGER, PARAMETER :: DP = KIND(1.0D0)
  REAL(DP), PARAMETER :: GRAV = 9.81_DP, PI = 3.14159265358979323846_DP
  COMPLEX(DP), PARAMETER :: CI = (0.0_DP, 1.0_DP)
  ! --- problem data
  REAL(DP) :: HD, OMEGA, XAMP
  INTEGER  :: KIND_WM, NM
  ! --- first order:   Phi1 = sum c(n) cosh(k(n)(z+h)) exp(i k(n) x)
  COMPLEX(DP), ALLOCATABLE :: KK(:), CC(:)
  ! --- second order bound: A(m,n) cosh(Km(z+h)) exp(i Km x), Km=k(m)+k(n)
  COMPLEX(DP), ALLOCATABLE :: AB(:,:)
  ! --- second order free:  B(n) cosh(KF(n)(z+h)) exp(i KF(n) x)
  COMPLEX(DP), ALLOCATABLE :: KF(:), BF(:)
  ! --- far-field results
  REAL(DP) :: K0, KF0, A1FAR, A2BOUND, A2FREE
  COMPLEX(DP) :: ETA1FAR, ETA2B, ETA2F
CONTAINS
  !---------------------------------------------------------------------
  SUBROUTINE WM2INIT(H, T, S, IWM, NMODE)
    ! H: depth, T: period, S: stroke amplitude at SWL (BEM convention,
    ! DISP=-S cos(wt)), IWM: 1 piston / 2 flap, NMODE: number of modes
    REAL(DP), INTENT(IN) :: H, T, S
    INTEGER,  INTENT(IN) :: IWM, NMODE
    INTEGER :: M, N, L
    COMPLEX(DP) :: KM, F, D, SUMV, NL, P1X, P1Z
    COMPLEX(DP), ALLOCATABLE :: CH(:), SH(:)
    HD = H; OMEGA = 2.0_DP*PI/T; XAMP = -S; KIND_WM = IWM; NM = NMODE
    IF (ALLOCATED(KK)) DEALLOCATE(KK, CC, AB, KF, BF)
    ALLOCATE(KK(NM), CC(NM), AB(NM,NM), KF(NM), BF(NM), CH(NM), SH(NM))
    CALL ROOTS(OMEGA, HD, NM, KK)
    CALL ROOTS(2.0_DP*OMEGA, HD, NM, KF)
    ! ---- first order:  i k N c = -i w X  int f cosh
    DO N = 1, NM
      CC(N) = -CI*OMEGA*XAMP*IF_COSH(KK(N)) / (CI*KK(N)*ICC(KK(N), KK(N)))
      CH(N) = COSH(KK(N)*HD);  SH(N) = SINH(KK(N)*HD)
    END DO
    ! ---- second-order bound solution (all pairs)
    !   F(m,n) = i w c_m c_n [ k_m k_n (S_m S_n - C_m C_n) - k_n^2 C_m/(2 C_n) ]
    !   A(m,n) = F / ( g Km sinh(Km h) - 4 w^2 cosh(Km h) )
    DO M = 1, NM
      DO N = 1, NM
        KM = KK(M) + KK(N)
        F = CI*OMEGA*CC(M)*CC(N)*( KK(M)*KK(N)*(SH(M)*SH(N)-CH(M)*CH(N)) &
            - 0.5_DP*KK(N)**2*CH(M)/CH(N) )
        D = GRAV*KM*SINH(KM*HD) - 4.0_DP*OMEGA**2*COSH(KM*HD)
        AB(M,N) = F / D
      END DO
    END DO
    ! ---- free second-order modes:
    !   i KF_l N_l b_l = int [ RHS(z) - dPhi2b/dx(0,z) ] cosh(KF_l (z+h)) dz
    !   RHS = 1/2 X sum c_n k_n [ k_n f cosh(k_n s) + f' sinh(k_n s) ],  s=z+h
    DO L = 1, NM
      SUMV = (0.0_DP, 0.0_DP)
      DO N = 1, NM
        SUMV = SUMV + 0.5_DP*XAMP*CC(N)*KK(N)*( KK(N)*IFCC(KK(N), KF(L)) &
               + FPRIME()*ISC(KK(N), KF(L)) )
      END DO
      DO M = 1, NM
        DO N = 1, NM
          KM = KK(M) + KK(N)
          SUMV = SUMV - CI*KM*AB(M,N)*ICC(KM, KF(L))
        END DO
      END DO
      NL = ICC(KF(L), KF(L))
      BF(L) = SUMV / (CI*KF(L)*NL)
    END DO
    ! ---- far field
    K0 = REAL(KK(1)); KF0 = REAL(KF(1))
    ETA1FAR = CI*OMEGA/GRAV*CC(1)*CH(1)
    P1X = CI*KK(1)*CC(1)*CH(1)
    P1Z = KK(1)*CC(1)*SH(1)
    ETA2B = -(1.0_DP/GRAV)*( -2.0_DP*CI*OMEGA*AB(1,1)*COSH(2.0_DP*KK(1)*HD) &
            + 0.25_DP*(P1X**2+P1Z**2) - 0.5_DP*CI*OMEGA*ETA1FAR*P1Z )
    ETA2F = -(1.0_DP/GRAV)*( -2.0_DP*CI*OMEGA*BF(1)*COSH(KF(1)*HD) )
    A1FAR = ABS(ETA1FAR); A2BOUND = ABS(ETA2B); A2FREE = ABS(ETA2F)
    DEALLOCATE(CH, SH)
  END SUBROUTINE WM2INIT
  !---------------------------------------------------------------------
  COMPLEX(DP) FUNCTION WM2CTRL()
    ! Second-order paddle control amplitude X2 (same shape f(z) as the
    ! first-order motion) that cancels the spurious free second harmonic:
    !   xi2 = Re{ X2 f(z) exp(-2 i w t) }
    ! Linear generation at 2w:  eta_free = G2 * X2,
    !   G2 = (2iw/g) cosh(KF0 h) * (-2w) int f cosh(KF0 s) ds / (KF0 N0)
    ! so X2 = -ETA2F / G2.   (BEM: DISP2 = Re(X2)cos2wt + Im(X2)sin2wt)
    COMPLEX(DP) :: G2
    G2 = (2.0_DP*CI*OMEGA/GRAV)*COSH(KF(1)*HD) * (-2.0_DP*OMEGA) &
         * IF_COSH(KF(1)) / (KF(1)*ICC(KF(1), KF(1)))
    WM2CTRL = -ETA2F/G2
  END FUNCTION WM2CTRL
  !---------------------------------------------------------------------
  SUBROUTINE WM2CMPLX(X, E1, E2)
    ! complex amplitudes of eta1 (exp(-iwt)) and eta2 (exp(-2iwt)) at x,
    ! near field included
    REAL(DP), INTENT(IN) :: X
    COMPLEX(DP), INTENT(OUT) :: E1, E2
    INTEGER :: M, N
    COMPLEX(DP) :: E, P1, P1X, P1Z, PHI2, KM
    P1 = 0; P1X = 0; P1Z = 0; PHI2 = 0
    DO N = 1, NM
      E = EXP(CI*KK(N)*X)
      P1  = P1  + CC(N)*COSH(KK(N)*HD)*E
      P1X = P1X + CI*KK(N)*CC(N)*COSH(KK(N)*HD)*E
      P1Z = P1Z + KK(N)*CC(N)*SINH(KK(N)*HD)*E
      PHI2 = PHI2 + BF(N)*COSH(KF(N)*HD)*EXP(CI*KF(N)*X)
    END DO
    DO M = 1, NM
      DO N = 1, NM
        KM = KK(M) + KK(N)
        PHI2 = PHI2 + AB(M,N)*COSH(KM*HD)*EXP(CI*KM*X)
      END DO
    END DO
    E1 = CI*OMEGA/GRAV*P1
    E2 = -(1.0_DP/GRAV)*( -2.0_DP*CI*OMEGA*PHI2 + 0.25_DP*(P1X**2+P1Z**2) &
         - 0.5_DP*CI*OMEGA*E1*P1Z )
  END SUBROUTINE WM2CMPLX
  !---------------------------------------------------------------------
  SUBROUTINE WM2AMP(X, A1, A2, P1, P2)
    ! amplitudes and phases (rad):  eta = A1 cos(wt - P1) + A2 cos(2wt - P2)
    REAL(DP), INTENT(IN)  :: X
    REAL(DP), INTENT(OUT) :: A1, A2, P1, P2
    COMPLEX(DP) :: E1, E2
    CALL WM2CMPLX(X, E1, E2)
    A1 = ABS(E1); A2 = ABS(E2)
    P1 = -ATAN2(AIMAG(E1), REAL(E1)); P2 = -ATAN2(AIMAG(E2), REAL(E2))
  END SUBROUTINE WM2AMP
  !---------------------------------------------------------------------
  SUBROUTINE WM2ETA(X, TIME, ETA1, ETA2)
    ! surface elevation (steady periodic state, no ramp, no mean level)
    REAL(DP), INTENT(IN)  :: X, TIME
    REAL(DP), INTENT(OUT) :: ETA1, ETA2
    COMPLEX(DP) :: E1, E2
    CALL WM2CMPLX(X, E1, E2)
    ETA1 = REAL(E1*EXP(-CI*OMEGA*TIME))
    ETA2 = REAL(E2*EXP(-2.0_DP*CI*OMEGA*TIME))
  END SUBROUTINE WM2ETA
  !---------------------------------------------------------------------
  SUBROUTINE ROOTS(W, H, N, K)
    ! k(1): w^2 = g k tanh(kh) ;  k(n)=i*kap, w^2 = -g kap tan(kap h)
    REAL(DP), INTENT(IN) :: W, H
    INTEGER,  INTENT(IN) :: N
    COMPLEX(DP), INTENT(OUT) :: K(N)
    REAL(DP) :: A, B, C, FA, FC
    INTEGER :: I, IT
    ! progressive root by Newton from the deep-water/shallow guess
    A = W*W/GRAV
    A = MAX(A, W/SQRT(GRAV*H))
    DO IT = 1, 100
      FA = W*W - GRAV*A*TANH(A*H)
      B  = -GRAV*(TANH(A*H) + A*H/COSH(A*H)**2)
      C = A - FA/B
      IF (ABS(C-A) < 1.0D-15*A) EXIT
      A = C
    END DO
    K(1) = CMPLX(C, 0.0_DP, DP)
    ! evanescent roots by bisection in ((n-1/2)pi/h, n pi/h)
    DO I = 2, N
      A = ((I-1)-0.5_DP)*PI/H + 1.0D-12
      B = (I-1)*PI/H - 1.0D-12
      FA = W*W + GRAV*A*TAN(A*H)
      DO IT = 1, 200
        C = 0.5_DP*(A+B)
        FC = W*W + GRAV*C*TAN(C*H)
        IF (FA*FC <= 0.0_DP) THEN
          B = C
        ELSE
          A = C; FA = FC
        END IF
        IF (B-A < 1.0D-14*C) EXIT
      END DO
      K(I) = CI*0.5_DP*(A+B)
    END DO
  END SUBROUTINE ROOTS
  !---------------------------------------------------------------------
  ! analytic integrals over s = z+h in [0,h]
  COMPLEX(DP) FUNCTION J0C(C)      ! int cosh(c s) ds
    COMPLEX(DP), INTENT(IN) :: C
    IF (ABS(C*HD) < 1.0D-8) THEN
      J0C = HD*(1.0_DP + (C*HD)**2/6.0_DP)
    ELSE
      J0C = SINH(C*HD)/C
    END IF
  END FUNCTION J0C
  COMPLEX(DP) FUNCTION J0S(C)      ! int sinh(c s) ds
    COMPLEX(DP), INTENT(IN) :: C
    IF (ABS(C*HD) < 1.0D-8) THEN
      J0S = C*HD**2/2.0_DP
    ELSE
      J0S = (COSH(C*HD)-1.0_DP)/C
    END IF
  END FUNCTION J0S
  COMPLEX(DP) FUNCTION J1C(C)      ! int s cosh(c s) ds
    COMPLEX(DP), INTENT(IN) :: C
    IF (ABS(C*HD) < 1.0D-6) THEN
      J1C = HD**2/2.0_DP + C**2*HD**4/8.0_DP
    ELSE
      J1C = HD*SINH(C*HD)/C - (COSH(C*HD)-1.0_DP)/C**2
    END IF
  END FUNCTION J1C
  COMPLEX(DP) FUNCTION ICC(A, B)   ! int cosh(a s) cosh(b s) ds
    COMPLEX(DP), INTENT(IN) :: A, B
    ICC = 0.5_DP*(J0C(A+B) + J0C(A-B))
  END FUNCTION ICC
  COMPLEX(DP) FUNCTION ISC(A, B)   ! int sinh(a s) cosh(b s) ds
    COMPLEX(DP), INTENT(IN) :: A, B
    ISC = 0.5_DP*(J0S(A+B) + J0S(A-B))
  END FUNCTION ISC
  COMPLEX(DP) FUNCTION IFCC(A, B)  ! int f(s) cosh(a s) cosh(b s) ds
    COMPLEX(DP), INTENT(IN) :: A, B
    IF (KIND_WM == 1) THEN
      IFCC = ICC(A, B)
    ELSE
      IFCC = 0.5_DP*(J1C(A+B) + J1C(A-B))/HD
    END IF
  END FUNCTION IFCC
  COMPLEX(DP) FUNCTION IF_COSH(A)  ! int f(s) cosh(a s) ds
    COMPLEX(DP), INTENT(IN) :: A
    IF (KIND_WM == 1) THEN
      IF_COSH = J0C(A)
    ELSE
      IF_COSH = J1C(A)/HD
    END IF
  END FUNCTION IF_COSH
  REAL(DP) FUNCTION FPRIME()       ! df/dz
    IF (KIND_WM == 1) THEN
      FPRIME = 0.0_DP
    ELSE
      FPRIME = 1.0_DP/HD
    END IF
  END FUNCTION FPRIME
END MODULE WM2ND

