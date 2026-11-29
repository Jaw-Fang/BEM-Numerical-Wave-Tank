!=======================================================================
!  NLWM_FB : FULLY NONLINEAR 2-D BEM FLUME WITH A FLOATING RECTANGULAR
!            BODY (3 DOF), TAUT TENSION-ONLY SPRING MOORINGS, CHAIN
!            MORISON LOADS AND AN ACTIVELY ABSORBING FLAP WAVEMAKER
!
!  Fortran port of nlwmfb.py (2026-10-26).  Same discretisation as
!  NLWM R2.2 (Jaw-Fang Lee 1988/89, revised 2026): constant elements,
!  collocation at element midpoints, analytic G/H integrals, Zakharov
!  free-surface conditions, trapezoidal implicit time stepping with
!  geometric iteration, ALE free-surface nodes, numerical beach.
!  Conventions as NLWM:  u = -grad(phi),  q = dphi/dn (n out of fluid),
!  H phi = G q.
!
!  Body coupling (implicit, increment form of the mode decomposition):
!     dphi = dphi_0 + sum_j V_j^{n+1} Psi_j     (4 RHS, same matrix)
!     M (V^{n+1}-V^n) = dt/2 (F^n + F^{n+1}),
!     F_p = int p n_f ds,  p = rho(phi_t - |grad phi|^2/2 - g z),
!     phi_t = dphi/dt|mesh - V_mesh.grad phi,
!     dphi/dt|mesh^{n+1} = -FID^n + 2 dphi/dt  (dphi part implicit)
!
!  Input : namelist file (default nlwmfb.nml, or first command argument)
!  Output: dataf9.txt  (t, wavemaker top displacement, gauges, area)
!          body.txt    (t XG ZG theta U W Omega Fpx Fpz Mp T1 T2
!                       FmorX FmorZ FmorM Nmor1 Nmor2 iters)
!          paddle.txt  (t DISP VEL eta_m Xc Uc)
!          eta_m.txt   (t eta_m : target signal for active absorption)
!
!  Compile:  gfortran -c wm2nd_mod.f90
!            gfortran -O3 -fno-realloc-lhs NLWM_FB.F90 wm2nd_mod.o -o nlwmfb
!     (LAPACK solver: gfortran -O3 -DLAPACK NLWM_FB.F90 wm2nd_mod.o -llapack -o nlwmfb)
!=======================================================================
PROGRAM NLWM_FB
  USE WM2ND, ONLY: WM2INIT, WM2CMPLX, WM2CTRL, ETA1FAR, A1FAR, K0
  IMPLICIT NONE
  INTEGER, PARAMETER :: DP = KIND(1.0D0)
  REAL(DP), PARAMETER :: PI = 3.14159265358979323846_DP, GV = 9.81_DP, RHO = 1000.0_DP
  COMPLEX(DP), PARAMETER :: CI = (0.0_DP, 1.0_DP)
  ! ---------------- namelist parameters
  REAL(DP) :: h = 3.0_DP, T = 4.0_DP, HW = 0.2_DP, S = -1.0_DP, DT = 0.05_DP, TEND = 100.0_DP
  REAL(DP) :: LWORK = 80.0_DP, ABSL = 2.0_DP, ALPHA = 1.0_DP, LTOT = -1.0_DP
  INTEGER  :: IABS = 1, NW = 8, NRAMP = 1, IPADOFF = 0, ICTRL = 0
  REAL(DP) :: DXF = 0.28_DP, DXN = 0.14_DP, DXBF = 0.4_DP, DXBN = 0.2_DP, XBNEAR = 8.0_DP
  REAL(DP) :: LNEAR = 4.0_DP, LTR = 4.0_DP, XLW = 3.0_DP, XLB = 3.0_DP, TOL = 1.0E-5_DP
  INTEGER  :: IBODY = 0                     ! 0 none, 1 fixed, 2 forced, 3 free
  REAL(DP) :: B = 3.0_DP, D = 0.75_DP, XC = 30.0_DP, MRATIO = 0.6_DP, FB = 0.75_DP
  REAL(DP) :: MB = -1.0_DP, IG = -1.0_DP
  INTEGER  :: NWB = 16, NBB = 40
  INTEGER  :: IMOOR = 0
  REAL(DP) :: KAPPA = 1.0_DP, KSPR = -1.0_DP, EPSM = 0.0_DP
  INTEGER  :: IMOR = 0, NPTS = 8
  REAL(DP) :: DCH = 0.02_DP, DEQ = 0.036_DP, CD = 2.4_DP, CM = 2.0_DP, CA = 1.0_DP
  INTEGER  :: IABSORB = 0, IDELAY = 1, NHARM = 3
  REAL(DP) :: TFIT = -1.0_DP
  CHARACTER(LEN=200) :: TARGET = 'eta_target.txt', OUTDIR = '.'
  REAL(DP) :: TAU = -1.0_DP
  REAL(DP) :: ZAF(3) = 0.0_DP               ! forced motion amplitudes (surge, heave, pitch)
  REAL(DP) :: POSE0(3) = 0.0_DP, V0(3) = 0.0_DP, TREL = 0.0_DP
  INTEGER  :: NG = 0, NSNAP = 0, ISMOOTH = 0, NSMOOTH = 10
  REAL(DP) :: XGIN(400) = 0.0_DP
  NAMELIST /FLUME/ h, T, HW, S, DT, TEND, LWORK, ABSL, ALPHA, LTOT, IABS, NW, NRAMP, IPADOFF, ICTRL, &
       DXF, DXN, DXBF, DXBN, XBNEAR, LNEAR, LTR, XLW, XLB, TOL, NG, XGIN, NSNAP, ISMOOTH, NSMOOTH
  NAMELIST /BODY/ IBODY, B, D, XC, MRATIO, FB, MB, IG, NWB, NBB, ZAF, POSE0, V0, TREL
  NAMELIST /MOOR/ IMOOR, KAPPA, KSPR, EPSM, IMOR, NPTS, DCH, DEQ, CD, CM, CA
  NAMELIST /ABSORB/ IABSORB, IDELAY, NHARM, TFIT, TARGET, TAU, OUTDIR
  ! ---------------- geometry / state
  INTEGER :: N, NF, N1, N3, NDT, NBODY, NFR, NFL, MAXN
  REAL(DP), ALLOCATABLE :: X(:), Y(:), X0(:), XM(:), YM(:)
  INTEGER, ALLOCATABLE :: EP(:), EW(:), F(:), BR(:), BBt(:), BL(:), BODYE(:), IA(:), IB(:), NODG(:)
  INTEGER :: FRS, FRN, FLS, FLN            ! start/len of FS segments (in F order)
  REAL(DP), ALLOCATABLE :: FW(:), FBB(:)
  REAL(DP), ALLOCATABLE :: FI(:), FID(:), DPHI(:), FK(:)
  REAL(DP), ALLOCATABLE :: ET(:), ETD(:), DETA(:), ZETP(:), UM(:), UMP(:), UMB(:), ZET(:), ETZZ(:), ETDZZ(:)
  REAL(DP), ALLOCATABLE :: KSID(:), NU(:), RK(:), RL(:), FD(:), GK(:,:)
  REAL(DP), ALLOCATABLE :: GM(:,:), HM(:,:), RHS(:,:), QM(:,:), NFB(:,:), XMBOLD(:,:), VMESH(:,:)
  REAL(DP), ALLOCATABLE :: TGT(:,:), XG(:)
  REAL(DP) :: SIGMA, KW, WL, XD0, XEND, TRAMP, AREA0, DISP, VEL, TT, BH
  REAL(DP) :: POSE(3), VB(3), POSEOLD(3), VOLD(3), POSEN(3), VNEW(3), MM(3,3), FNTOT(3), FHOLD0(3), FMOR(3)
  REAL(DP) :: AN(2,2), FLD(2,2), ELL, T0, ELL0, ABA, ABB, XCOR, UC, ETAC, ETACP
  REAL(DP), ALLOCATABLE :: SFR(:), SWT(:), UPREV(:,:)
  LOGICAL :: MORFIRST = .TRUE.
  REAL(DP) :: X2R = 0, X2I = 0
  COMPLEX(DP) :: DINV(5), X2C
  REAL(DP), ALLOCATABLE :: HT(:), HE(:)
  INTEGER :: NHIST = 0
  INTEGER :: IJ, ITER, I, J, K, NTGT, NODM, ITERTOT, IOS, II_
  REAL(DP) :: ZETMAX, DIFMAX, DVMAX, TS0, TS1
  CHARACTER(LEN=200) :: NML
  ! ===================================================================
  NML = 'nlwmfb.nml'
  IF (COMMAND_ARGUMENT_COUNT() > 0) CALL GET_COMMAND_ARGUMENT(1, NML)
  OPEN(1, FILE=TRIM(NML), STATUS='OLD')
  READ(1, NML=FLUME); REWIND(1); READ(1, NML=BODY, IOSTAT=IOS); REWIND(1)
  READ(1, NML=MOOR, IOSTAT=IOS); REWIND(1); READ(1, NML=ABSORB, IOSTAT=IOS); CLOSE(1)
  IF (TRIM(OUTDIR) /= '.') CALL EXECUTE_COMMAND_LINE('mkdir "'//TRIM(OUTDIR)//'"', EXITSTAT=IOS)   ! harmless if it exists
  SIGMA = 2*PI/T
  KW = SIGMA**2/GV
  DO I = 1, 300; KW = SIGMA**2/GV/TANH(KW*h); END DO
  WL = 2*PI/KW
  IF (LTOT < 0) LTOT = LWORK+ABSL*WL
  XD0 = LTOT-ABSL*WL; XEND = LTOT
  TRAMP = NRAMP*T
  CALL WM2INIT(h, T, 1.0_DP, 2, 80)
  IF (S < 0) S = HW/(2*A1FAR)
  IF (ICTRL == 1) THEN                         ! second-order control amplitude (WM2ND, actual stroke)
    CALL WM2INIT(h, T, S, 2, 80); X2C = WM2CTRL(); X2R = REAL(X2C); X2I = AIMAG(X2C)
    WRITE(*,'(A,2F12.7)') ' 2ND-ORDER CONTROL X2 =', X2R, X2I
  END IF
  NDT = NINT(TEND/DT)
  CALL BUILD_MESH()
  ! body data
  IF (IBODY > 0) THEN
    BH = B/2
    IF (MB < 0) MB = MRATIO*RHO*B*D
    IF (IG < 0) IG = MB*(B**2+(D+FB)**2)/12
    MM = 0; MM(1,1) = MB; MM(2,2) = MB; MM(3,3) = IG
    POSE = (/ XC, 0.0_DP, 0.0_DP /)+POSE0; VB = V0
    IF (IMOOR == 1) THEN
      AN(:,1) = (/ XC-BH-(h-D), -h /); AN(:,2) = (/ XC+BH+(h-D), -h /)
      FLD(:,1) = (/ -BH, -D /); FLD(:,2) = (/ BH, -D /)
      ELL = (h-D)*SQRT(2.0_DP); T0 = (RHO*GV*B*D-MB*GV)/(2*SIN(PI/4))
      IF (KSPR < 0) KSPR = KAPPA*RHO*GV*B/(2*SIN(PI/4)**2)
      ELL0 = ELL-T0/KSPR
    END IF
    IF (IMOR == 1) THEN
      ALLOCATE(SFR(NPTS), SWT(NPTS), UPREV(2, 2*NPTS)); CALL GAULEG(NPTS, SFR, SWT)
      SWT = 0.9_DP*SWT/2; SFR = 0.05_DP+0.9_DP*(SFR+1)/2
    END IF
  END IF
  ! absorption
  XCOR = 0; UC = 0; ETAC = 0; ETACP = 0
  NODM = F(NF-1)
  IF (IABSORB == 1) THEN
    CALL WM2INIT(h, T, 1.0_DP, 2, 80)
    CALL ABSCOEF(X(NODM), ABA, ABB)
    CALL READ_TARGET()
    IF (TAU < 0) TAU = 20*T
  ELSE IF (IABSORB == 2) THEN                  ! harmonic absorption: 1/D(m w), m = 1..NHARM
    DO I = 1, NHARM
      CALL WM2INIT(h, T/I, 1.0_DP, 2, 80); DINV(I) = DINVM(X(NODM), I*SIGMA)
    END DO
    IF (TFIT < 0) TFIT = T
    ALLOCATE(HT(NINT(TFIT/DT)+5), HE(NINT(TFIT/DT)+5))
    CALL READ_TARGET()
  END IF
  ! arrays
  ALLOCATE(FI(0:N-1), FID(0:N-1), DPHI(0:N-1), FK(0:N-1), KSID(0:N1-1))
  ALLOCATE(ET(0:NF-1), ETD(0:NF-1), DETA(0:NF-1), ZETP(0:NF-1), UM(0:NF-1), UMP(0:NF-1), UMB(0:NF-1), &
           ZET(0:NF-1), ETZZ(0:NF-1), ETDZZ(0:NF-1), NU(0:NF-1), RK(0:NF-1), RL(0:NF-1), FD(0:NF-1))
  ALLOCATE(GM(0:N-1,0:N-1), HM(0:N-1,0:N-1), RHS(0:N-1,4), GK(0:N-1,0:NF-1))
  FI = 0; FID = 0; DPHI = 0; ET = 0; ETD = 0; DETA = 0; ZETP = 0; UM = 0; KSID = 0
  IF (IBODY > 0) ALLOCATE(QM(0:NBODY-1,3), NFB(3,0:NBODY-1), XMBOLD(0:NBODY-1,2), VMESH(0:NBODY-1,2))
  AREA0 = PAREA()
  ! gauges
  ALLOCATE(NODG(NG))
  DO K = 1, NG
    J = MINLOC(ABS(X(F)-XGIN(K)), 1)-1; NODG(K) = F(J)
  END DO
  ! output
  OPEN(9, FILE=TRIM(OUTDIR)//'/dataf9.txt')
  WRITE(9, '(A,400F10.4)') '# T, WAVEMAKER TOP DISP, ETA AT X=', (X(NODG(K)), K=1,NG)
  WRITE(9, '(A)') '#   ... LAST COLUMN = (DOMAIN AREA - INITIAL)'
  IF (NSNAP > 0) OPEN(36, FILE=TRIM(OUTDIR)//'/snapshots.txt')
  OPEN(11, FILE=TRIM(OUTDIR)//'/paddle.txt'); WRITE(11, '(A)') '# t DISP VEL eta_m Xc Uc'
  OPEN(12, FILE=TRIM(OUTDIR)//'/eta_m.txt'); WRITE(12, '(2ES20.11)') 0.0_DP, 0.0_DP
  IF (IBODY > 0) THEN
    OPEN(10, FILE=TRIM(OUTDIR)//'/body.txt')
    WRITE(10, '(A)') '# t XG ZG theta U W Omega Fpx Fpz Mp T1 T2 FmorX FmorZ FmorM Nmor1 Nmor2 iters'
  END IF
  WRITE(*,'(A,F8.3,A,F8.4,A,F8.4,A,I6,A,I5,A,I5,A,F9.3)') ' T=', T, ' S=', S, ' dt=', DT, ' NDT=', NDT, &
       ' N=', N, ' NF=', NF, ' Ltot=', LTOT
  IF (IABSORB == 1) WRITE(*,'(A,F9.5,A,2F12.7)') ' absorption: xm=', X(NODM), ' 1/D=', ABA, ABB
  IF (IABSORB == 2) WRITE(*,'(A,F9.5,A,10F11.6)') ' harmonic absorption: xm=', X(NODM), ' 1/D(mw)=', DINV(1:NHARM)
  ! initial geometry and static forces
  CALL GEOM(ET, 0.0_DP, 0.0_DP, POSE, VB)
  FMOR = 0
  IF (IBODY > 0) THEN
    CALL BODY_MODES(POSE)
    VMESH = 0
    CALL FORCE_REST(FI, FID, MATMUL(QM, VB)*0, POSE, FNTOT)
    FNTOT = FNTOT+MOORF(POSE)+(/ 0.0_DP, -MB*GV, 0.0_DP /)
    WRITE(*,'(A,3ES14.5)') ' static force imbalance (N/m, N):', FNTOT
    FHOLD0 = 0; IF (TREL > 0) FHOLD0 = -FNTOT
    FNTOT = FNTOT+FHOLD0
  END IF
  ITERTOT = 0; CALL CPU_TIME(TS0)
  ! ======================= time loop
  DO IJ = 1, NDT
    TT = IJ*DT
    CALL WAVEMAKER(TT, DISP, VEL)
    IF (IABSORB > 0 .AND. TT > DT) THEN; DISP = DISP+XCOR; VEL = VEL+UC; END IF
    DETA = ETD*DT; DPHI = FID*DT
    IF (IBODY > 0) THEN
      POSEOLD = POSE; VOLD = VB
      XMBOLD(:,1) = XM(BODYE); XMBOLD(:,2) = YM(BODYE)
      SELECT CASE (IBODY)
      CASE (1); VNEW = 0
      CASE (2); VNEW = FORCEDV(TT)
      CASE DEFAULT; VNEW = VOLD
      END SELECT
      POSEN = POSEOLD+DT/2*(VOLD+VNEW)
    END IF
    CALL GEOM(ET, DISP, VEL, POSEN, VNEW)
    UMP = UM-UMB
    ITER = 0
    DO
      ITER = ITER+1
      CALL FMAT()
      IF (ITER == 1) KSID(:) = VEL*(YM(EP)+h)/h
      CALL ASSEMBLE()
      IF (IBODY > 0) THEN
        CALL BODY_MODES(POSEN)
        DO J = 1, 3
          RHS(:,J+1) = MATMUL(GM(:,BODYE), QM(:,J))
        END DO
        CALL SOLVE(HM, RHS, N, 4)
        DVMAX = 0
        IF (IBODY == 3) CALL BODY_SOLVE()
        FK(:) = RHS(:,1)+MATMUL(RHS(:,2:4), VNEW)
      ELSE
        CALL SOLVE(HM, RHS, N, 1); FK(:) = RHS(:,1); DVMAX = 0
      END IF
      ! UPDSOL
      ZET(:) = (FD-RK*FK(F))/RL
      IF (ITER > 10) ZET = 0.5_DP*(ZET+ZETP)
      ZETMAX = MAXVAL(ABS(ZET))
      DIFMAX = 0; IF (ITER > 1) DIFMAX = MAXVAL(ABS(ZET-ZETP))
      ZETP = ZET; DETA = ZET
      ETDZZ = -ETD+2*ZET/DT; ETZZ = ET+ZET
      DPHI(:) = FK
      CALL GEOM(ETZZ, DISP, VEL, POSEN, VNEW)
      UM = UMP+UMB
      IF (ITER > 1 .AND. DIFMAX <= TOL*MAX(ZETMAX, 1.0E-12_DP) .AND. DVMAX <= 1.0E-6_DP) EXIT
      IF (ITER >= 100 .AND. DIFMAX <= 1.0E-3_DP*MAX(ZETMAX, 1.0E-12_DP)) EXIT
      IF (ITER >= 100) THEN
        WRITE(*,*) 'NO CONVERGENCE', IJ, DIFMAX, DVMAX
        OPEN(35, FILE=TRIM(OUTDIR)//'/fail_snapshot.txt')
        WRITE(35,'(A)') '# element  XM  YM  ZET  ZET-ZETP  (FS elements), then body nodes X Y'
        DO II_ = 0, NF-1
          WRITE(35,'(I6,4ES16.7)') F(II_), XM(F(II_)), YM(F(II_)), ZET(II_), ZET(II_)-ZETP(II_)
        END DO
        IF (IBODY > 0) THEN
          DO II_ = 0, NBODY-1; WRITE(35,'(A,2ES16.7)') ' B', X(BODYE(II_)), Y(BODYE(II_)); END DO
        END IF
        CLOSE(35); STOP
      END IF
    END DO
    ITERTOT = ITERTOT+ITER
    ETD = ETDZZ; ET = ETZZ
    FI = FI+FK; FID = -FID+2*FK/DT
    IF (ISMOOTH == 1) THEN
      IF (MOD(IJ, NSMOOTH) == 0) THEN
        CALL SMOOTH5(FRS, FRN); IF (FLN > 0) CALL SMOOTH5(FLS, FLN)
        CALL GEOM(ET, DISP, VEL, POSEN, VNEW); UM = UMP+UMB
      END IF
    END IF
    WRITE(9, '(F9.4,400ES15.6)') TT, X(0)-X0(0), (Y(NODG(K)), K=1,NG), PAREA()-AREA0
    IF (IBODY > 0) CALL BODY_OUTPUT()
    IF (NSNAP > 0) THEN
      IF (MOD(IJ, NSNAP) == 0) THEN
        WRITE(36,'(A,F10.4)') '# t=', TT
        DO II_ = 0, N; WRITE(36,'(2ES16.7)') X(II_), Y(II_); END DO
        WRITE(36,*)
      END IF
    END IF
    ! active absorption (for the next step)
    IF (IABSORB == 1) CALL ABSORB_UPDATE(TT)
    IF (IABSORB == 2) CALL ABSORB_HARM(TT)
    WRITE(11, '(F9.4,5ES15.6)') TT, DISP, VEL, Y(NODM), XCOR, UC
    WRITE(12, '(2ES20.11)') TT, Y(NODM)
    IF (MOD(IJ, 100) == 0) THEN
      CALL CPU_TIME(TS1)
      WRITE(*,'(A,I7,A,F9.3,A,F6.2,A,F9.1,A)') ' step', IJ, ' t=', TT, ' it/step', REAL(ITERTOT)/IJ, ' (', TS1-TS0, ' s)'
    END IF
  END DO
  CLOSE(9); CLOSE(11); CLOSE(12); IF (IBODY > 0) CLOSE(10)
  WRITE(*,*) 'done'

CONTAINS
  !---------------------------------------------------------------------
  SUBROUTINE GRADED(A, BB_, DXNN, DXFF, NEAR, XS, NX)
    ! nodes from A to BB_, fine spacing within LNEAR of end NEAR (1 = A, 2 = BB_, 0 = uniform)
    REAL(DP), INTENT(IN) :: A, BB_, DXNN, DXFF
    INTEGER, INTENT(IN) :: NEAR
    REAL(DP), INTENT(OUT) :: XS(:)
    INTEGER, INTENT(OUT) :: NX
    REAL(DP) :: L, SS(20000), Q, FF, SG
    INTEGER :: M, II
    L = ABS(BB_-A); SG = SIGN(1.0_DP, BB_-A)
    IF (NEAR == 0) THEN
      M = NINT(L/DXFF)
      DO II = 0, M; XS(II+1) = A+(BB_-A)*II/M; END DO
      NX = M+1; RETURN
    END IF
    SS(1) = 0; M = 1
    DO WHILE (SS(M) < L)
      Q = SS(M); FF = MIN(MAX((Q-LNEAR)/LTR, 0.0_DP), 1.0_DP)
      M = M+1; SS(M) = Q+DXNN+(DXFF-DXNN)*FF
    END DO
    SS(1:M) = SS(1:M)*L/SS(M)
    IF (NEAR == 1) THEN
      DO II = 1, M; XS(II) = A+SG*SS(II); END DO
    ELSE
      DO II = 1, M; XS(II) = BB_-SG*SS(M+1-II); END DO
    END IF
    NX = M
  END SUBROUTINE GRADED
  !---------------------------------------------------------------------
  SUBROUTINE BUILD_MESH()
    REAL(DP), ALLOCATABLE :: PX(:), PY(:), XS(:), XL(:), XR(:), XMID(:)
    INTEGER :: NP, NX, NL, NR, NB, II, M
    REAL(DP) :: Q
    MAXN = 20000
    ALLOCATE(PX(0:MAXN), PY(0:MAXN), XS(MAXN), XL(MAXN), XR(MAXN), XMID(MAXN))
    NP = 0
    N1 = NW; N3 = NW
    ALLOCATE(EP(0:NW-1), EW(0:NW-1))
    DO II = 0, NW-1; PX(NP) = 0; PY(NP) = -h*II/NW; EP(II) = NP; NP = NP+1; END DO
    ! bottom
    XS(1) = 0; M = 1
    DO WHILE (XS(M) < LTOT)
      Q = XS(M); M = M+1
      IF (ABS(Q-XC) < XBNEAR) THEN; XS(M) = Q+DXBN; ELSE; XS(M) = Q+DXBF; END IF
    END DO
    XS(1:M) = XS(1:M)*LTOT/XS(M)
    DO II = 1, M-1; PX(NP) = XS(II); PY(NP) = -h; NP = NP+1; END DO
    DO II = 0, NW-1; PX(NP) = LTOT; PY(NP) = -h+h*II/NW; EW(II) = NP; NP = NP+1; END DO
    IF (IBODY == 0) THEN
      CALL GRADED(0.0_DP, XC-B/2, DXN, DXF, 2, XL, NL)
      CALL GRADED(XC+B/2, LTOT, DXN, DXF, 1, XR, NR)
      NB = NINT(B/DXN)
      DO II = 0, NB; XMID(II+1) = XC-B/2+B*II/NB; END DO
      ! FS from LTOT down to 0 (exclude x = 0)
      NF = 0; ALLOCATE(F(0:MAXN))
      DO II = NR, 1, -1; PX(NP) = XR(II); PY(NP) = 0; F(NF) = NP; NF = NF+1; NP = NP+1; END DO
      DO II = NB, 2, -1; PX(NP) = XMID(II); PY(NP) = 0; F(NF) = NP; NF = NF+1; NP = NP+1; END DO
      DO II = NL, 2, -1; PX(NP) = XL(II); PY(NP) = 0; F(NF) = NP; NF = NF+1; NP = NP+1; END DO
      FRS = 0; FRN = NF; FLS = NF; FLN = 0
      NBODY = 0
    ELSE
      BH = B/2
      ALLOCATE(FW(0:NWB), FBB(0:NBB))
      DO II = 0, NWB; FW(II) = 0.5_DP*(1-COS(PI*II/NWB)); END DO
      DO II = 0, NBB; FBB(II) = 0.5_DP*(1-COS(PI*II/NBB)); END DO
      CALL GRADED(XC+BH, LTOT, DXN, DXF, 1, XR, NR)
      CALL GRADED(0.0_DP, XC-BH, DXN, DXF, 2, XL, NL)
      ALLOCATE(F(0:MAXN))
      NF = 0
      DO II = NR, 2, -1; PX(NP) = XR(II); PY(NP) = 0; F(NF) = NP; NF = NF+1; NP = NP+1; END DO
      FRS = 0; FRN = NF
      ALLOCATE(BR(0:NWB-1), BBt(0:NBB-1), BL(0:NWB-1))
      DO II = 0, NWB-1; PX(NP) = XC+BH; PY(NP) = -D*FW(II); BR(II) = NP; NP = NP+1; END DO
      DO II = 0, NBB-1; PX(NP) = XC+BH-B*FBB(II); PY(NP) = -D; BBt(II) = NP; NP = NP+1; END DO
      DO II = 0, NWB-1; PX(NP) = XC-BH; PY(NP) = -D+D*FW(II); BL(II) = NP; NP = NP+1; END DO
      FLS = NF
      DO II = NL, 2, -1; PX(NP) = XL(II); PY(NP) = 0; F(NF) = NP; NF = NF+1; NP = NP+1; END DO
      FLN = NF-FLS
      NBODY = 2*NWB+NBB
      ALLOCATE(BODYE(0:NBODY-1))
      BODYE(0:NWB-1) = BR; BODYE(NWB:NWB+NBB-1) = BBt; BODYE(NWB+NBB:) = BL
    END IF
    N = NP
    BLOCK
      INTEGER, ALLOCATABLE :: FT(:)
      ALLOCATE(FT(0:NF-1)); FT = F(0:NF-1); DEALLOCATE(F); ALLOCATE(F(0:NF-1)); F = FT
    END BLOCK
    ALLOCATE(X(0:N), Y(0:N), X0(0:N), XM(0:N-1), YM(0:N-1))
    X(0:N-1) = PX(0:N-1); Y(0:N-1) = PY(0:N-1); X(N) = X(0); Y(N) = Y(0); X0 = X
    XM = (X(0:N-1)+X(1:N))/2; YM = (Y(0:N-1)+Y(1:N))/2
    ! neighbours along the FS (one-sided at segment ends)
    ALLOCATE(IA(0:NF-1), IB(0:NF-1))
    CALL NEIGH(FRS, FRN); IF (FLN > 0) CALL NEIGH(FLS, FLN)
    NFR = FRN; NFL = FLN
  END SUBROUTINE BUILD_MESH
  !---------------------------------------------------------------------
  SUBROUTINE SMOOTH5(S0, NN)
    ! Longuet-Higgins & Cokelet 5-point smoothing of eta and phi on one FS segment
    ! (3-point (1,2,1)/4 on the second element from each end, end elements unchanged)
    INTEGER, INTENT(IN) :: S0, NN
    REAL(DP) :: E0(0:NN-1), P0(0:NN-1)
    INTEGER :: II
    E0 = ET(S0:S0+NN-1); P0 = FI(F(S0:S0+NN-1))
    DO II = 2, NN-3
      ET(S0+II) = (-E0(II-2)+4*E0(II-1)+10*E0(II)+4*E0(II+1)-E0(II+2))/16
      FI(F(S0+II)) = (-P0(II-2)+4*P0(II-1)+10*P0(II)+4*P0(II+1)-P0(II+2))/16
    END DO
    ET(S0+1) = (E0(0)+2*E0(1)+E0(2))/4; FI(F(S0+1)) = (P0(0)+2*P0(1)+P0(2))/4
    ET(S0+NN-2) = (E0(NN-3)+2*E0(NN-2)+E0(NN-1))/4; FI(F(S0+NN-2)) = (P0(NN-3)+2*P0(NN-2)+P0(NN-1))/4
  END SUBROUTINE SMOOTH5
  !---------------------------------------------------------------------
  SUBROUTINE NEIGH(S0, NN)
    INTEGER, INTENT(IN) :: S0, NN
    INTEGER :: II
    IA(S0) = S0; IB(S0) = S0+1
    DO II = S0+1, S0+NN-2; IA(II) = II-1; IB(II) = II+1; END DO
    IA(S0+NN-1) = S0+NN-2; IB(S0+NN-1) = S0+NN-1
  END SUBROUTINE NEIGH
  !---------------------------------------------------------------------
  REAL(DP) FUNCTION WFUN(XX, XLL)
    REAL(DP), INTENT(IN) :: XX, XLL
    WFUN = 0
    IF (XLL > 0 .AND. XX < XLL) WFUN = 0.5_DP*(1+COS(PI*XX/XLL))
  END FUNCTION WFUN
  !---------------------------------------------------------------------
  REAL(DP) FUNCTION PAREA()
    INTEGER :: II
    PAREA = 0
    DO II = 0, N-1; PAREA = PAREA+X(II)*Y(II+1)-X(II+1)*Y(II); END DO
    PAREA = 0.5_DP*PAREA
  END FUNCTION PAREA
  !---------------------------------------------------------------------
  SUBROUTINE BODY_NODES(PS, YWR, YWL, XWR, XWL)
    REAL(DP), INTENT(IN) :: PS(3), YWR, YWL
    REAL(DP), INTENT(OUT) :: XWR, XWL
    REAL(DP) :: CS, SN, ZER, ZEL, ZE, XI
    INTEGER :: II
    CS = COS(PS(3)); SN = SIN(PS(3))
    ZER = (YWR-PS(2)-BH*SN)/CS; ZEL = (YWL-PS(2)+BH*SN)/CS
    DO II = 0, NWB-1
      ZE = ZER+(-D-ZER)*FW(II); X(BR(II)) = PS(1)+BH*CS-ZE*SN; Y(BR(II)) = PS(2)+BH*SN+ZE*CS
    END DO
    DO II = 0, NBB-1
      XI = BH-2*BH*FBB(II); X(BBt(II)) = PS(1)+XI*CS+D*SN; Y(BBt(II)) = PS(2)+XI*SN-D*CS
    END DO
    DO II = 0, NWB-1
      ZE = -D+(ZEL+D)*FW(II); X(BL(II)) = PS(1)-BH*CS-ZE*SN; Y(BL(II)) = PS(2)-BH*SN+ZE*CS
    END DO
    XWL = PS(1)-BH*CS-ZEL*SN
    X(BL(NWB-1)+1) = XWL; Y(BL(NWB-1)+1) = PS(2)-BH*SN+ZEL*CS
    XWR = X(BR(0))
  END SUBROUTINE BODY_NODES
  !---------------------------------------------------------------------
  SUBROUTINE GEOM(E, DSP, VL, PS, VV)
    ! free surface Y from element elevations E, wavemaker, body, ALE node positions, UM (UMP+UMB)
    REAL(DP), INTENT(IN) :: E(0:), DSP, VL
    REAL(DP), INTENT(IN), OPTIONAL :: PS(3), VV(3)
    INTEGER :: II, KK, W0
    REAL(DP) :: YWR, YWL, XWR, XWL, DXR, DXL, UR, UL, W1, W2
    XWR = 0; XWL = 0; DXR = 0; DXL = 0; UR = 0; UL = 0
    CALL SEGY(FRS, FRN, E)
    IF (FLN > 0) CALL SEGY(FLS, FLN, E)
    Y(0) = Y(N)
    DO II = 1, N1-1; Y(II) = -h+(Y(0)+h)*(N1-II)/N1; END DO
    DO KK = 0, N1-1; X(KK) = X0(KK)+DSP*(Y(KK)+h)/h; END DO
    X(N) = X(0)
    W0 = EW(0)
    DO II = 1, N3-1; Y(W0+II) = -h+(Y(W0+N3)+h)*II/N3; END DO
    IF (IBODY > 0) THEN
      YWR = Y(F(FRS+FRN-1)+1); YWL = Y(F(FLS))
      CALL BODY_NODES(PS, YWR, YWL, XWR, XWL)
      DXR = XWR-(XC+BH); DXL = XWL-(XC-BH)
      UR = VV(1)-VV(3)*(YWR-PS(2)); UL = VV(1)-VV(3)*(YWL-PS(2))
    END IF
    DO II = 0, NF-1
      KK = F(II)
      X(KK) = X0(KK)+DSP*WFUN(X0(KK)-X0(N), XLW)
      W1 = WFUN(X0(KK)-X0(N), XLW); W2 = WFUN(X0(KK+1)-X0(N), XLW)
      IF (KK+1 == N) W2 = (Y(0)+h)/h
      UM(II) = VL*0.5_DP*(W1+W2); UMB(II) = 0
    END DO
    IF (IBODY > 0) THEN
      DO II = FRS, FRS+FRN-1
        KK = F(II); W1 = WFUN(ABS(X0(KK)-(XC+BH)), XLB); W2 = WFUN(ABS(X0(KK+1)-(XC+BH)), XLB)
        X(KK) = X(KK)+DXR*W1; UMB(II) = UR*0.5_DP*(W1+W2)
      END DO
      DO II = FLS, FLS+FLN-1
        KK = F(II); W1 = WFUN(ABS(X0(KK)-(XC-BH)), XLB); W2 = WFUN(ABS(X0(KK+1)-(XC-BH)), XLB)
        IF (II > FLS) X(KK) = X(KK)+DXL*W1
        UMB(II) = UL*0.5_DP*(W1+W2)
      END DO
      X(F(FLS)) = XWL
    END IF
    UM = UM+UMB
    X(N) = X(0)
    XM(:) = (X(0:N-1)+X(1:N))/2; YM(:) = (Y(0:N-1)+Y(1:N))/2
  END SUBROUTINE GEOM
  !---------------------------------------------------------------------
  SUBROUTINE SEGY(S0, NN, E)
    INTEGER, INTENT(IN) :: S0, NN
    REAL(DP), INTENT(IN) :: E(0:)
    INTEGER :: II
    DO II = 1, NN-1; Y(F(S0+II)) = (E(S0+II)+E(S0+II-1))/2; END DO
    Y(F(S0)) = 1.5_DP*E(S0)-0.5_DP*E(S0+1)
    Y(F(S0+NN-1)+1) = 1.5_DP*E(S0+NN-1)-0.5_DP*E(S0+NN-2)
  END SUBROUTINE SEGY
  !---------------------------------------------------------------------
  SUBROUTINE FMAT()
    ! analytic G and H for constant elements, collocation at element midpoints (as NLWM INTE/INLO)
    INTEGER :: II, JJ
    REAL(DP) :: X1, Y1, X2, Y2, SL, TX, TY, XP, YP, S1, S2, DD, AX, AY, SR
    DO JJ = 0, N-1
      X1 = X(JJ); Y1 = Y(JJ); X2 = X(JJ+1); Y2 = Y(JJ+1)
      SL = SQRT((X2-X1)**2+(Y2-Y1)**2); TX = (X2-X1)/SL; TY = (Y2-Y1)/SL
      DO II = 0, N-1
        XP = XM(II); YP = YM(II)
        S1 = (X1-XP)*TX+(Y1-YP)*TY; S2 = (X2-XP)*TX+(Y2-YP)*TY
        DD = ((X1-XP)*(Y2-YP)-(X2-XP)*(Y1-YP))/SL
        IF (ABS(DD) > 1.0E-12_DP*SL) THEN
          HM(II,JJ) = -(ATAN(S2/DD)-ATAN(S1/DD))
          GM(II,JJ) = -(FGF(S2, DD)-FGF(S1, DD))
        ELSE
          HM(II,JJ) = 0
          GM(II,JJ) = -(FG0(S2)-FG0(S1))
        END IF
      END DO
      AX = (X2-X1)/2; AY = (Y2-Y1)/2; SR = SQRT(AX*AX+AY*AY)
      GM(JJ,JJ) = 2*SR*(LOG(1/SR)+1); HM(JJ,JJ) = PI
    END DO
  END SUBROUTINE FMAT
  REAL(DP) FUNCTION FGF(SS, DD)
    REAL(DP), INTENT(IN) :: SS, DD
    FGF = 0.5_DP*SS*LOG(SS*SS+DD*DD)-SS+DD*ATAN(SS/DD)
  END FUNCTION FGF
  REAL(DP) FUNCTION FG0(SS)
    REAL(DP), INTENT(IN) :: SS
    FG0 = 0; IF (SS /= 0) FG0 = SS*LOG(ABS(SS))-SS
  END FUNCTION FG0
  !---------------------------------------------------------------------
  SUBROUTINE ASSEMBLE()
    ! CALFK1 + CALFKD of NLWM: RHS(:,1) and modified HM
    INTEGER :: II, KK
    REAL(DP) :: DXE, DYE, DSE, ETAX, EN2, PX, QS, FIS_A, FIS_B
    REAL(DP) :: FIS(0:N-1)
    RHS(:,1) = 0
    DO II = 0, N1-1
      KK = EP(II); DXE = -(X(KK+1)-X(KK)); DYE = Y(KK+1)-Y(KK); DSE = SQRT(DXE*DXE+DYE*DYE)
      RHS(:,1) = RHS(:,1)-GM(:,KK)*(DYE/DSE*KSID(II))
    END DO
    RHS(:,1) = RHS(:,1)-MATMUL(HM, FI)
    FIS = FI+DPHI
    DO II = 0, NF-1
      KK = F(II); DXE = -(X(KK+1)-X(KK)); DYE = Y(KK+1)-Y(KK); DSE = SQRT(DXE*DXE+DYE*DYE)
      ETAX = -DYE/DXE
      NU(II) = 0
      IF (IABS == 1 .AND. XM(KK) > XD0) NU(II) = ALPHA*SIGMA*((XM(KK)-XD0)/(XEND-XD0))**2
      RHS(:,1) = RHS(:,1)+GM(:,KK)*(DXE/DSE*(ETD(II)+UM(II)*ETAX-NU(II)*ET(II)))
      GK(:,II) = GM(:,KK)*(DXE/DSE*(2/DT+NU(II)))
      EN2 = (DXE/DSE)**2
      RK(II) = -DSE*(2/DT+NU(II))
      FIS_A = FIS(F(IA(II))); FIS_B = FIS(F(IB(II)))
      PX = (FIS_B-FIS_A)/(XM(F(IB(II)))-XM(F(IA(II))))
      QS = -ETD(II)+2*DETA(II)/DT-ETAX*(PX+UM(II))
      FD(II) = (-FID(KK)-GV*ET(II)+0.5_DP*EN2*QS*QS-0.5_DP*PX*PX-UM(II)*PX-2*EN2*QS*DETA(II)/DT)*DSE &
               +NU(II)*FI(KK)*DSE
      RL(II) = (GV-2*EN2*QS/DT)*DSE
    END DO
    DO II = 0, NF-1
      KK = F(II)
      HM(:,KK) = HM(:,KK)-GK(:,II)*(RK(II)/RL(II))
      RHS(:,1) = RHS(:,1)-GK(:,II)*(FD(II)/RL(II))
    END DO
  END SUBROUTINE ASSEMBLE
  !---------------------------------------------------------------------
  SUBROUTINE SOLVE(A, BM, NN, NR)
    INTEGER, INTENT(IN) :: NN, NR
    REAL(DP), INTENT(INOUT) :: A(NN,NN), BM(NN,4)
#ifdef LAPACK
    INTEGER :: IPIV(NN), INFO
    CALL DGESV(NN, NR, A, NN, IPIV, BM, NN, INFO)
#else
    ! LU with partial pivoting, column oriented (A is overwritten)
    INTEGER :: II, JJ, KK, P
    REAL(DP) :: TMP, PIV
    REAL(DP) :: ROW(NN)
    DO KK = 1, NN
      P = KK-1+MAXLOC(ABS(A(KK:NN,KK)), 1)
      IF (P /= KK) THEN
        ROW = A(KK,:); A(KK,:) = A(P,:); A(P,:) = ROW
        DO JJ = 1, NR; TMP = BM(KK,JJ); BM(KK,JJ) = BM(P,JJ); BM(P,JJ) = TMP; END DO
      END IF
      PIV = A(KK,KK)
      A(KK+1:NN,KK) = A(KK+1:NN,KK)/PIV
      DO JJ = KK+1, NN
        TMP = A(KK,JJ)
        IF (TMP /= 0) A(KK+1:NN,JJ) = A(KK+1:NN,JJ)-TMP*A(KK+1:NN,KK)
      END DO
      DO JJ = 1, NR
        BM(KK+1:NN,JJ) = BM(KK+1:NN,JJ)-BM(KK,JJ)*A(KK+1:NN,KK)
      END DO
    END DO
    DO JJ = 1, NR
      DO KK = NN, 1, -1
        BM(KK,JJ) = BM(KK,JJ)/A(KK,KK)
        BM(1:KK-1,JJ) = BM(1:KK-1,JJ)-BM(KK,JJ)*A(1:KK-1,KK)
      END DO
    END DO
#endif
  END SUBROUTINE SOLVE
  !---------------------------------------------------------------------
  SUBROUTINE BODY_MODES(PS)
    ! QM(k,j): q on body element k for unit body velocity j (q = -V.n_f); NFB(i,k) generalised n_f ds
    REAL(DP), INTENT(IN) :: PS(3)
    INTEGER :: II, KK
    REAL(DP) :: DXE, DYE, DSE, NX, NZ
    DO II = 0, NBODY-1
      KK = BODYE(II); DXE = X(KK+1)-X(KK); DYE = Y(KK+1)-Y(KK); DSE = SQRT(DXE*DXE+DYE*DYE)
      NX = DYE/DSE; NZ = -DXE/DSE
      QM(II,1) = -NX; QM(II,2) = -NZ; QM(II,3) = -(-(YM(KK)-PS(2))*NX+(XM(KK)-PS(1))*NZ)
      NFB(1,II) = NX*DSE; NFB(2,II) = NZ*DSE; NFB(3,II) = ((XM(KK)-PS(1))*NZ-(YM(KK)-PS(2))*NX)*DSE
    END DO
  END SUBROUTINE BODY_MODES
  !---------------------------------------------------------------------
  SUBROUTINE TANGENTIAL(PB, PS_)
    ! d(phi)/ds along each body face (np.gradient on non-uniform arc length)
    REAL(DP), INTENT(IN) :: PB(0:)
    REAL(DP), INTENT(OUT) :: PS_(0:)
    INTEGER :: OFF, NN, IF_, II
    REAL(DP) :: SM(0:NBODY-1), H0, H1
    OFF = 0
    DO IF_ = 1, 3
      IF (IF_ == 2) THEN; NN = NBB; ELSE; NN = NWB; END IF
      SM(0) = 0
      DO II = 1, NN-1
        SM(II) = SM(II-1)+SQRT((XM(BODYE(OFF+II))-XM(BODYE(OFF+II-1)))**2+(YM(BODYE(OFF+II))-YM(BODYE(OFF+II-1)))**2)
      END DO
      PS_(OFF) = (PB(OFF+1)-PB(OFF))/(SM(1)-SM(0))
      PS_(OFF+NN-1) = (PB(OFF+NN-1)-PB(OFF+NN-2))/(SM(NN-1)-SM(NN-2))
      DO II = 1, NN-2
        H0 = SM(II)-SM(II-1); H1 = SM(II+1)-SM(II)
        PS_(OFF+II) = (H0*H0*PB(OFF+II+1)-H1*H1*PB(OFF+II-1)+(H1*H1-H0*H0)*PB(OFF+II))/(H0*H1*(H0+H1))
      END DO
      OFF = OFF+NN
    END DO
  END SUBROUTINE TANGENTIAL
  !---------------------------------------------------------------------
  SUBROUTINE FORCE_REST(PHI, FIDO, QB, PS, FR)
    ! rho int (-FIDO - V_mesh.grad phi - |grad phi|^2/2 - g z) n_f ds   (generalised, 3 comps)
    REAL(DP), INTENT(IN) :: PHI(0:), FIDO(0:), QB(0:), PS(3)
    REAL(DP), INTENT(OUT) :: FR(3)
    REAL(DP) :: PB(0:NBODY-1), PSB(0:NBODY-1), PR(0:NBODY-1)
    REAL(DP) :: DXE, DYE, DSE, NX, NZ, TX, TZ, GX, GZ
    INTEGER :: II, KK
    PB = PHI(BODYE)
    CALL TANGENTIAL(PB, PSB)
    DO II = 0, NBODY-1
      KK = BODYE(II); DXE = X(KK+1)-X(KK); DYE = Y(KK+1)-Y(KK); DSE = SQRT(DXE*DXE+DYE*DYE)
      NX = DYE/DSE; NZ = -DXE/DSE; TX = DXE/DSE; TZ = DYE/DSE
      GX = QB(II)*NX+PSB(II)*TX; GZ = QB(II)*NZ+PSB(II)*TZ
      PR(II) = -FIDO(KK)-(VMESH(II,1)*GX+VMESH(II,2)*GZ)-0.5_DP*(GX*GX+GZ*GZ)-GV*YM(KK)
    END DO
    FR = RHO*MATMUL(NFB, PR)
  END SUBROUTINE FORCE_REST
  !---------------------------------------------------------------------
  FUNCTION MOORF(PS) RESULT(FM)
    REAL(DP), INTENT(IN) :: PS(3)
    REAL(DP) :: FM(3)
    REAL(DP) :: TL(2)
    CALL MOORING(PS, FM, TL)
  END FUNCTION MOORF
  SUBROUTINE MOORING(PS, FM, TL)
    REAL(DP), INTENT(IN) :: PS(3)
    REAL(DP), INTENT(OUT) :: FM(3), TL(2)
    REAL(DP) :: CS, SN, P(2), V(2), L, E(2), TT_, R(2), FV(2)
    INTEGER :: II
    FM = 0; TL = 0
    IF (IMOOR /= 1) RETURN
    CS = COS(PS(3)); SN = SIN(PS(3))
    DO II = 1, 2
      P = (/ PS(1)+FLD(1,II)*CS-FLD(2,II)*SN, PS(2)+FLD(1,II)*SN+FLD(2,II)*CS /)
      V = AN(:,II)-P; L = SQRT(V(1)**2+V(2)**2); E = V/L
      IF (EPSM > 0) THEN                          ! smooth hinge T = k (e + sqrt(e^2+eps^2))/2
        TT_ = 0.5_DP*KSPR*((L-ELL0)+SQRT((L-ELL0)**2+EPSM**2))
      ELSE
        TT_ = 0; IF (L > ELL0) TT_ = KSPR*(L-ELL0)
      END IF
      FV = TT_*E; R = P-PS(1:2)
      FM = FM+(/ FV(1), FV(2), R(1)*FV(2)-R(2)*FV(1) /); TL(II) = TT_
    END DO
  END SUBROUTINE MOORING
  !---------------------------------------------------------------------
  SUBROUTINE BODY_SOLVE()
    ! implicit body momentum (free body), updates VNEW, POSEN, DVMAX
    REAL(DP) :: PHN(0:N-1), QB(0:NBODY-1), FR(3), FM(3), TL(2), FEXT(3), AIMP(3,3), RV(3), VIT(3)
    INTEGER :: II, JJ
    DO II = 0, NBODY-1
      VMESH(II,1) = (XM(BODYE(II))-XMBOLD(II,1))/DT; VMESH(II,2) = (YM(BODYE(II))-XMBOLD(II,2))/DT
    END DO
    PHN = FI+RHS(:,1)+MATMUL(RHS(:,2:4), VNEW)
    QB = MATMUL(QM, VNEW)
    CALL FORCE_REST(PHN, FID, QB, POSEN, FR)
    CALL MOORING(POSEN, FM, TL)
    FEXT = FR+FM+(/ 0.0_DP, -MB*GV, 0.0_DP /)+FMOR+HOLD(TT)
    DO II = 1, 3
      DO JJ = 1, 3
        AIMP(II,JJ) = MM(II,JJ)-RHO*SUM(NFB(II,:)*RHS(BODYE,JJ+1))
      END DO
      RV(II) = SUM(MM(II,:)*VOLD)+DT/2*(FNTOT(II)+FEXT(II))+RHO*SUM(NFB(II,:)*RHS(BODYE,1))
    END DO
    CALL SOLVE3(AIMP, RV, VIT)
    IF (ITER > 10) VIT = 0.5_DP*(VIT+VNEW)        ! under-relaxation (as ZET in UPDSOL)
    DVMAX = MAXVAL(ABS(VIT-VNEW)); VNEW = VIT
    POSEN = POSEOLD+DT/2*(VOLD+VNEW)
  END SUBROUTINE BODY_SOLVE
  !---------------------------------------------------------------------
  SUBROUTINE SOLVE3(A, R, XX)
    REAL(DP), INTENT(IN) :: A(3,3), R(3)
    REAL(DP), INTENT(OUT) :: XX(3)
    REAL(DP) :: AA(3,3), RR(3), FAC, TMP(3), T1
    INTEGER :: KK, II, P
    AA = A; RR = R
    DO KK = 1, 3
      P = KK-1+MAXLOC(ABS(AA(KK:3,KK)), 1)
      IF (P /= KK) THEN
        TMP = AA(KK,:); AA(KK,:) = AA(P,:); AA(P,:) = TMP; T1 = RR(KK); RR(KK) = RR(P); RR(P) = T1
      END IF
      DO II = KK+1, 3
        FAC = AA(II,KK)/AA(KK,KK); AA(II,KK:3) = AA(II,KK:3)-FAC*AA(KK,KK:3); RR(II) = RR(II)-FAC*RR(KK)
      END DO
    END DO
    DO KK = 3, 1, -1
      XX(KK) = (RR(KK)-SUM(AA(KK,KK+1:3)*XX(KK+1:3)))/AA(KK,KK)
    END DO
  END SUBROUTINE SOLVE3
  !---------------------------------------------------------------------
  FUNCTION HOLD(TQ) RESULT(FH)
    REAL(DP), INTENT(IN) :: TQ
    REAL(DP) :: FH(3)
    FH = 0
    IF (TREL > 0 .AND. TQ < TREL) FH = FHOLD0*(1-0.5_DP*(1-COS(PI*TQ/TREL)))
  END FUNCTION HOLD
  !---------------------------------------------------------------------
  FUNCTION FORCEDV(TQ) RESULT(VV)
    REAL(DP), INTENT(IN) :: TQ
    REAL(DP) :: VV(3), R, DR
    IF (TQ < T) THEN
      R = 0.5_DP*(1-COS(PI*TQ/T)); DR = 0.5_DP*PI/T*SIN(PI*TQ/T)
    ELSE
      R = 1; DR = 0
    END IF
    VV = ZAF*(DR*SIN(SIGMA*TQ)+R*SIGMA*COS(SIGMA*TQ))
  END FUNCTION FORCEDV
  !---------------------------------------------------------------------
  SUBROUTINE WAVEMAKER(TQ, DSP, VL)
    REAL(DP), INTENT(IN) :: TQ
    REAL(DP), INTENT(OUT) :: DSP, VL
    REAL(DP) :: R, DR, C2, C2D
    IF (TQ < TRAMP) THEN
      R = 0.5_DP*(1-COS(PI*TQ/TRAMP)); DR = 0.5_DP*PI/TRAMP*SIN(PI*TQ/TRAMP)
    ELSE
      R = 1; DR = 0
    END IF
    IF (IPADOFF == 1) THEN; R = 0; DR = 0; END IF
    DSP = -S*R*COS(SIGMA*TQ); VL = S*(R*SIGMA*SIN(SIGMA*TQ)-DR*COS(SIGMA*TQ))
    IF (ICTRL == 1) THEN                       ! as NLWM CALV (ramped with R**2)
      C2 = X2R*COS(2*SIGMA*TQ)+X2I*SIN(2*SIGMA*TQ)
      C2D = 2*SIGMA*(-X2R*SIN(2*SIGMA*TQ)+X2I*COS(2*SIGMA*TQ))
      DSP = DSP+R*R*C2; VL = VL+2*R*DR*C2+R*R*C2D
    END IF
  END SUBROUTINE WAVEMAKER
  !---------------------------------------------------------------------
  SUBROUTINE BODY_OUTPUT()
    REAL(DP) :: QB(0:NBODY-1), FP(3), FM(3), TL(2), QF(0:N-1), MINFO(2), MFID(0:N-1)
    REAL(DP) :: DXE, DYE, DSE, ETX, NUF
    INTEGER :: II, KK
    CALL BODY_MODES(POSEN)
    DO II = 0, NBODY-1
      VMESH(II,1) = (XM(BODYE(II))-XMBOLD(II,1))/DT; VMESH(II,2) = (YM(BODYE(II))-XMBOLD(II,2))/DT
    END DO
    QB = MATMUL(QM, VNEW)
    MFID = -FID
    CALL FORCE_REST(FI, MFID, QB, POSEN, FP)
    CALL MOORING(POSEN, FM, TL)
    MINFO = 0
    IF (IMOR == 1 .AND. IMOOR == 1) THEN
      QF = 0
      DO II = 0, N1-1
        KK = EP(II); DXE = -(X(KK+1)-X(KK)); DYE = Y(KK+1)-Y(KK); DSE = SQRT(DXE*DXE+DYE*DYE)
        QF(KK) = -(DYE/DSE)*KSID(II)
      END DO
      DO II = 0, NF-1
        KK = F(II); DXE = -(X(KK+1)-X(KK)); DYE = Y(KK+1)-Y(KK); DSE = SQRT(DXE*DXE+DYE*DYE); ETX = -DYE/DXE
        NUF = 0; IF (IABS == 1 .AND. XM(KK) > XD0) NUF = ALPHA*SIGMA*((XM(KK)-XD0)/(XEND-XD0))**2
        QF(KK) = DXE/DSE*(-ETD(II)+UM(II)*ETX-NUF*ET(II))
      END DO
      QF(BODYE) = QB
      CALL MORISON(POSEN, VNEW, FI, QF, (VNEW-VOLD)/DT, FMOR, MINFO)
    END IF
    FNTOT = FP+FM+(/ 0.0_DP, -MB*GV, 0.0_DP /)+FMOR+HOLD(TT)
    POSE = POSEN; VB = VNEW
    WRITE(10, '(F9.4,16ES15.6,I4)') TT, POSEN, VNEW, FP, TL, FMOR, MINFO, ITER
  END SUBROUTINE BODY_OUTPUT
  !---------------------------------------------------------------------
  REAL(DP) FUNCTION PHI_INT(XP, YP, PHI, Q)
    REAL(DP), INTENT(IN) :: XP, YP, PHI(0:), Q(0:)
    INTEGER :: JJ
    REAL(DP) :: X1, Y1, X2, Y2, SL, TX, TY, S1, S2, DD, TH
    PHI_INT = 0
    DO JJ = 0, N-1
      X1 = X(JJ); Y1 = Y(JJ); X2 = X(JJ+1); Y2 = Y(JJ+1)
      SL = SQRT((X2-X1)**2+(Y2-Y1)**2); TX = (X2-X1)/SL; TY = (Y2-Y1)/SL
      S1 = (X1-XP)*TX+(Y1-YP)*TY; S2 = (X2-XP)*TX+(Y2-YP)*TY
      DD = ((X1-XP)*(Y2-YP)-(X2-XP)*(Y1-YP))/SL
      TH = ATAN(S2/DD)-ATAN(S1/DD)
      PHI_INT = PHI_INT+TH*PHI(JJ)-(FGF(S2, DD)-FGF(S1, DD))*Q(JJ)
    END DO
    PHI_INT = PHI_INT/(2*PI)
  END FUNCTION PHI_INT
  !---------------------------------------------------------------------
  SUBROUTINE MORISON(PS, VV, PHI, Q, AB, FM, INFO)
    ! normal Morison load on the two straight chains; fairlead share -> generalised body force
    REAL(DP), INTENT(IN) :: PS(3), VV(3), PHI(0:), Q(0:), AB(3)
    REAL(DP), INTENT(OUT) :: FM(3), INFO(2)
    REAL(DP) :: CS, SN, P(2), V(2), L, TV(2), NN(2), R(2), VP(2), AP(2), PT(2), U(2,2*NPTS), UD(2,2*NPTS)
    REAL(DP) :: DL, UN, UDN, VN, ANN, FN, AEQ, RF, FV(2), SUMN
    REAL(DP) :: GEO(9,2)
    INTEGER :: II, JJ, M
    DL = 1.0E-4_DP
    CS = COS(PS(3)); SN = SIN(PS(3))
    M = 0
    DO II = 1, 2
      P = (/ PS(1)+FLD(1,II)*CS-FLD(2,II)*SN, PS(2)+FLD(1,II)*SN+FLD(2,II)*CS /)
      V = P-AN(:,II); L = SQRT(V(1)**2+V(2)**2); TV = V/L; NN = (/ -TV(2), TV(1) /)
      GEO(1:2,II) = P; GEO(3,II) = L; GEO(4:5,II) = TV; GEO(6:7,II) = NN
      DO JJ = 1, NPTS
        M = M+1; PT = AN(:,II)+SFR(JJ)*V
        U(1,M) = -(PHI_INT(PT(1)+DL, PT(2), PHI, Q)-PHI_INT(PT(1)-DL, PT(2), PHI, Q))/(2*DL)
        U(2,M) = -(PHI_INT(PT(1), PT(2)+DL, PHI, Q)-PHI_INT(PT(1), PT(2)-DL, PHI, Q))/(2*DL)
      END DO
    END DO
    IF (MORFIRST) THEN; UPREV = U; MORFIRST = .FALSE.; END IF
    UD = (U-UPREV)/DT; UPREV = U
    AEQ = PI*DEQ**2/4
    FM = 0
    DO II = 1, 2
      P = GEO(1:2,II); L = GEO(3,II); NN = GEO(6:7,II); R = P-PS(1:2)
      VP = (/ VV(1)-VV(3)*R(2), VV(2)+VV(3)*R(1) /); AP = (/ AB(1)-AB(3)*R(2), AB(2)+AB(3)*R(1) /)
      RF = 0; SUMN = 0
      DO JJ = 1, NPTS
        M = (II-1)*NPTS+JJ
        UN = U(1,M)*NN(1)+U(2,M)*NN(2); UDN = UD(1,M)*NN(1)+UD(2,M)*NN(2)
        VN = SFR(JJ)*(VP(1)*NN(1)+VP(2)*NN(2)); ANN = SFR(JJ)*(AP(1)*NN(1)+AP(2)*NN(2))
        FN = RHO*CM*AEQ*UDN-RHO*CA*AEQ*ANN+0.5_DP*RHO*CD*DCH*ABS(UN-VN)*(UN-VN)
        RF = RF+SWT(JJ)*FN*SFR(JJ); SUMN = SUMN+SWT(JJ)*FN
      END DO
      RF = L*RF; FV = RF*NN
      FM = FM+(/ FV(1), FV(2), R(1)*FV(2)-R(2)*FV(1) /); INFO(II) = L*SUMN
    END DO
  END SUBROUTINE MORISON
  !---------------------------------------------------------------------
  SUBROUTINE GAULEG(NN, XX, WW)
    INTEGER, INTENT(IN) :: NN
    REAL(DP), INTENT(OUT) :: XX(NN), WW(NN)
    INTEGER :: II, JJ, IT
    REAL(DP) :: Z, P1, P2, P3, PP, Z1
    DO II = 1, (NN+1)/2
      Z = COS(PI*(II-0.25_DP)/(NN+0.5_DP))
      DO IT = 1, 100
        P1 = 1; P2 = 0
        DO JJ = 1, NN; P3 = P2; P2 = P1; P1 = ((2*JJ-1)*Z*P2-(JJ-1)*P3)/JJ; END DO
        PP = NN*(Z*P1-P2)/(Z*Z-1); Z1 = Z; Z = Z1-P1/PP
        IF (ABS(Z-Z1) < 1.0E-15_DP) EXIT
      END DO
      XX(II) = -Z; XX(NN+1-II) = Z
      WW(II) = 2/((1-Z*Z)*PP*PP); WW(NN+1-II) = WW(II)
    END DO
  END SUBROUTINE GAULEG
  !---------------------------------------------------------------------
  SUBROUTINE ABSCOEF(XMM, AA, BB_)
    ! 1/D e^{-i w dt},  D = 2 Tr cos(k xm) - G(xm)  (linear wavemaker theory, WM2ND, S = 1)
    REAL(DP), INTENT(IN) :: XMM
    REAL(DP), INTENT(OUT) :: AA, BB_
    COMPLEX(DP) :: E1, E2, TRF, GX, Z, XA
    XA = CMPLX(-1.0_DP, 0.0_DP, DP)
    TRF = ETA1FAR/(-CI*SIGMA*XA)
    CALL WM2CMPLX(XMM, E1, E2)
    GX = E1/(-CI*SIGMA*XA)
    Z = 1/(2*TRF*COS(K0*XMM)-GX)
    IF (IDELAY == 1) Z = Z*EXP(-CI*SIGMA*DT)
    AA = REAL(Z); BB_ = AIMAG(Z)
  END SUBROUTINE ABSCOEF
  !---------------------------------------------------------------------
  COMPLEX(DP) FUNCTION DINVM(XMM, WM)
    ! 1/D at frequency WM (module WM2ND initialised for period 2 pi/WM, S = 1)
    REAL(DP), INTENT(IN) :: XMM, WM
    COMPLEX(DP) :: E1, E2, TRF, GX, XA
    XA = CMPLX(-1.0_DP, 0.0_DP, DP)
    TRF = ETA1FAR/(-CI*WM*XA)
    CALL WM2CMPLX(XMM, E1, E2)
    GX = E1/(-CI*WM*XA)
    DINVM = 1/(2*TRF*COS(K0*XMM)-GX)
  END FUNCTION DINVM
  !---------------------------------------------------------------------
  SUBROUTINE ABSORB_HARM(TQ)
    ! harmonic absorption: least-squares fit of eta_c over the last TFIT (mean + NHARM harmonics),
    ! each harmonic absorbed with its own 1/D(m w); model evaluated at the next time level
    REAL(DP), INTENT(IN) :: TQ
    INTEGER :: NP, II, JJ, KK, NB, M
    REAL(DP) :: AN_(11,11), BN(11), CF(11), PHI(11), TN, RAMP
    COMPLEX(DP) :: EM, UMM
    NP = NINT(TFIT/DT)
    IF (NHIST < NP) THEN
      NHIST = NHIST+1
    ELSE
      HT(1:NP-1) = HT(2:NP); HE(1:NP-1) = HE(2:NP)
    END IF
    HT(NHIST) = TQ; HE(NHIST) = Y(NODM)-TARGET_AT(TQ)
    IF (TQ < TFIT-1.0E-9_DP) RETURN
    NB = 1+2*NHARM
    AN_ = 0; BN = 0
    DO II = 1, NHIST
      PHI(1) = 1
      DO M = 1, NHARM; PHI(2*M) = COS(M*SIGMA*HT(II)); PHI(2*M+1) = SIN(M*SIGMA*HT(II)); END DO
      DO JJ = 1, NB
        BN(JJ) = BN(JJ)+PHI(JJ)*HE(II)
        DO KK = 1, NB; AN_(JJ,KK) = AN_(JJ,KK)+PHI(JJ)*PHI(KK); END DO
      END DO
    END DO
    CALL SOLVEN(AN_(1:NB,1:NB), BN(1:NB), CF(1:NB), NB)
    TN = TQ+DT; UC = 0; XCOR = 0
    DO M = 1, NHARM
      EM = CMPLX(CF(2*M), CF(2*M+1), DP); UMM = -DINV(M)*EM
      UC = UC+REAL(UMM*EXP(-CI*M*SIGMA*TN)); XCOR = XCOR+REAL(UMM/(-CI*M*SIGMA)*EXP(-CI*M*SIGMA*TN))
    END DO
    RAMP = MIN(1.0_DP, (TQ-TFIT)/TFIT+DT/TFIT)
    UC = UC*RAMP; XCOR = XCOR*RAMP
  END SUBROUTINE ABSORB_HARM
  !---------------------------------------------------------------------
  REAL(DP) FUNCTION TARGET_AT(TQ)
    REAL(DP), INTENT(IN) :: TQ
    INTEGER :: II
    TARGET_AT = TGT(NTGT,2)
    IF (TQ <= TGT(1,1)) THEN
      TARGET_AT = TGT(1,2)
    ELSE
      DO II = 2, NTGT
        IF (TGT(II,1) >= TQ) THEN
          TARGET_AT = TGT(II-1,2)+(TGT(II,2)-TGT(II-1,2))*(TQ-TGT(II-1,1))/(TGT(II,1)-TGT(II-1,1)); EXIT
        END IF
      END DO
    END IF
  END FUNCTION TARGET_AT
  !---------------------------------------------------------------------
  SUBROUTINE SOLVEN(A, R, XX, NN)
    INTEGER, INTENT(IN) :: NN
    REAL(DP), INTENT(IN) :: A(NN,NN), R(NN)
    REAL(DP), INTENT(OUT) :: XX(NN)
    REAL(DP) :: AA(NN,NN), RR(NN), FAC, TMP(NN), T1
    INTEGER :: KK, II, P
    AA = A; RR = R
    DO KK = 1, NN
      P = KK-1+MAXLOC(ABS(AA(KK:NN,KK)), 1)
      IF (P /= KK) THEN
        TMP = AA(KK,:); AA(KK,:) = AA(P,:); AA(P,:) = TMP; T1 = RR(KK); RR(KK) = RR(P); RR(P) = T1
      END IF
      DO II = KK+1, NN
        FAC = AA(II,KK)/AA(KK,KK); AA(II,KK:NN) = AA(II,KK:NN)-FAC*AA(KK,KK:NN); RR(II) = RR(II)-FAC*RR(KK)
      END DO
    END DO
    DO KK = NN, 1, -1
      XX(KK) = (RR(KK)-SUM(AA(KK,KK+1:NN)*XX(KK+1:NN)))/AA(KK,KK)
    END DO
  END SUBROUTINE SOLVEN
  !---------------------------------------------------------------------
  SUBROUTINE READ_TARGET()
    INTEGER :: IU, M
    REAL(DP) :: A1, A2
    IU = 31; OPEN(IU, FILE=TRIM(TARGET), STATUS='OLD')
    M = 0
    DO
      READ(IU, *, IOSTAT=IOS) A1, A2; IF (IOS /= 0) EXIT; M = M+1
    END DO
    REWIND(IU); ALLOCATE(TGT(M,2)); NTGT = M
    DO I = 1, M; READ(IU, *) TGT(I,1), TGT(I,2); END DO
    CLOSE(IU)
  END SUBROUTINE READ_TARGET
  !---------------------------------------------------------------------
  SUBROUTINE ABSORB_UPDATE(TQ)
    REAL(DP), INTENT(IN) :: TQ
    REAL(DP) :: ETT, DETAC, UCN
    INTEGER :: II
    ETT = TGT(NTGT,2)
    IF (TQ <= TGT(1,1)) THEN
      ETT = TGT(1,2)
    ELSE
      DO II = 2, NTGT
        IF (TGT(II,1) >= TQ) THEN
          ETT = TGT(II-1,2)+(TGT(II,2)-TGT(II-1,2))*(TQ-TGT(II-1,1))/(TGT(II,1)-TGT(II-1,1)); EXIT
        END IF
      END DO
    END IF
    ETACP = ETAC; ETAC = Y(NODM)-ETT
    DETAC = (ETAC-ETACP)/DT
    UCN = -(ABA*ETAC-ABB/SIGMA*DETAC)
    XCOR = XCOR+DT/2*(UC+UCN)-DT/TAU*XCOR; UC = UCN
  END SUBROUTINE ABSORB_UPDATE
END PROGRAM NLWM_FB
