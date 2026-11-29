!=======================================================================
!  DRIVER:  reads wm2nd.inp, writes wm2nd_out.txt (amplitudes along x)
!           and wm2nd_ts.txt (time series at gauge positions)
!
!  wm2nd.inp (free format, one record per line):
!     H  T  S  IWM  NMODE          e.g.  3.0 4.0 0.2 2 80
!     X1 X2 DX                     amplitude profile from X1 to X2
!     NG  XG(1) ... XG(NG)         gauges for time series (NG<=30)
!     T1 T2 DTOUT                  time-series interval
!=======================================================================
PROGRAM WM2DRIVER
  USE WM2ND
  IMPLICIT NONE
  REAL(DP) :: H, T, S, X1, X2, DX, X, A1, A2, P1, P2, T1, T2, DTO, TT
  REAL(DP) :: XG(30), E1(30), E2(30)
  INTEGER :: IWM, NMODE, NG, I, J, NX, NT
  OPEN(1, FILE='wm2nd.inp', STATUS='OLD')
  READ(1,*) H, T, S, IWM, NMODE
  READ(1,*) X1, X2, DX
  READ(1,*) NG, (XG(I), I=1,NG)
  READ(1,*) T1, T2, DTO
  CLOSE(1)
  CALL WM2INIT(H, T, S, IWM, NMODE)
  OPEN(2, FILE='wm2nd_out.txt')
  WRITE(2,'(A)') '# SECOND-ORDER WAVEMAKER THEORY (WM2ND)'
  WRITE(2,'(A,3F10.4,A,I2,A,I4)') '# H,T,S =', H, T, S, '  IWM=', IWM, '  NMODE=', NMODE
  WRITE(2,'(A,F10.6,A,F8.4,A,F10.6)') '# k0 =', K0, '  k0h =', K0*H, '  KF0 (free 2w) =', KF0
  WRITE(2,'(A,F10.6)') '# far-field a1          =', A1FAR
  WRITE(2,'(A,F10.6)') '# far-field a2 bound    =', A2BOUND
  WRITE(2,'(A,F10.6)') '# far-field a2 free     =', A2FREE
  WRITE(2,'(A,F10.4)') '# beat length 2pi/(KF0-2k0) =', 2*PI/(KF0-2*K0)
  WRITE(2,'(A,2F12.7,A,F10.7)') '# 2nd-order control X2 (Re,Im) =', WM2CTRL(), '  |X2| =', ABS(WM2CTRL())
  WRITE(2,'(A)') '#        x          a1          a2      phase1      phase2'
  NX = NINT((X2-X1)/DX)
  DO I = 0, NX
    X = X1 + I*DX
    CALL WM2AMP(X, A1, A2, P1, P2)
    WRITE(2,'(F10.4,4E14.6)') X, A1, A2, P1, P2
  END DO
  CLOSE(2)
  IF (NG > 0) THEN
    OPEN(3, FILE='wm2nd_ts.txt')
    WRITE(3,'(A,30F10.4)') '# t, then (eta1+eta2) at x =', (XG(I), I=1,NG)
    NT = NINT((T2-T1)/DTO)
    DO J = 0, NT
      TT = T1 + J*DTO
      DO I = 1, NG
        CALL WM2ETA(XG(I), TT, E1(I), E2(I))
      END DO
      WRITE(3,'(F10.4,30E15.6)') TT, (E1(I)+E2(I), I=1,NG)
    END DO
    CLOSE(3)
  END IF
  WRITE(*,'(A,F10.6,A,F10.6,A,F10.6,A,2F11.7)') ' a1=', A1FAR, '  a2b=', A2BOUND, '  a2f=', A2FREE, '  X2=', WM2CTRL()
END PROGRAM WM2DRIVER
