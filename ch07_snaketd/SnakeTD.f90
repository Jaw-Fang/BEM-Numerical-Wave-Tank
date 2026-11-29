!=====================================================================================!
!  SnakeTD.f90  三維線性時間域邊界元素法 - 平面水池蛇形(分段)造波                    !
!                                                                                     !
!  2026-10-23 由 01mainWM.f90 (頻率域) 擴充改寫                                        !
!                                                                                     !
!  計算域 : x = 0 ~ LX (池長), y = 0 ~ LY (池寬), z = -H ~ 0                          !
!           x = 0 牆面 YPAD0 ~ YPAD0+NPAD*BPAD 為 NPAD 片活塞式造波板，其餘為直立壁    !
!           x = LX、y = 0、y = LY 皆為直立壁全反射 (dphi/dn = 0)                      !
!  底床   : 等水深平床，以鏡像格林函數 G = 1/(4 pi r) + 1/(4 pi r') 自動滿足          !
!           dphi/dn = 0，底床不需佈元素                                              !
!  元素   : 定常(constant)矩形元素，配置點在形心                                       !
!  積分   : 遠元素 2x2 Gauss；近元素(距離 < 3*DX，含鏡像) 4x4 子分割 x 3x3 Gauss       !
!           自身元素 1/r 部分以解析式積分                                              !
!                                                                                     !
!  每一時刻之 Laplace 邊界值問題：                                                   !
!     自由水面 : phi 已知 (Dirichlet)，未知 q = dphi/dn                              !
!     直立壁   : q = 0，未知 phi                                                     !
!     造波板   : q = -U_n(t)，未知 phi                                               !
!  係數矩陣不隨時間改變 -> 只做一次 LU 分解，並預先求出                               !
!     q_FS = -MFS * phi_FS + WFS * q_WM(t)                                           !
!  自由水面線性條件 (RK4 時間積分)：                                                 !
!     d(eta)/dt = q_FS ,   d(phi)/dt = -g * eta                                      !
!                                                                                     !
!  消波區 (x > XD0) : d(eta)/dt = q_FS - NU(x)*eta ,  d(phi)/dt = -g*eta - NU(x)*phi       !
!     NU(x) = ALPHA*omega*((x-XD0)/(LX-XD0))**2 ；XD0 <= 0 表示不設消波區                 !
!                                                                                     !
!  蛇形造波板位移 : X_n(t) = APAD * R(t) * sin(omega*t - k*sin(THETA)*(y_n - y_c))   !
!     R(t) = 0.5*(1-cos(pi*t/TRAMP)) (t<TRAMP) 漸增函數，造波板法向速度 U_n = dX_n/dt  !
!                                                                                     !
!  線性方程組使用 LAPACK DGETRF/DGETRS。若無 LAPACK，請一併編譯 lapack_mini.f90。    !
!  編譯範例 (64 位元，記憶體約需 3.5 GB)：                                           !
!     gfortran -O3 -fopenmp SnakeTD.f90 -llapack -lblas -o SnakeTD                    !
!     gfortran -O3 -fopenmp SnakeTD.f90 lapack_mini.f90 -o SnakeTD                    !
!     ifx /O3 /Qopenmp /Qmkl SnakeTD.f90                                              !
!                                                                                     !
!  輸出檔 : SNAKE_LOG.TXT   計算參數與進度                                           !
!           SNAKE_GAUGE.DAT 波高計時序 (t, eta_1 ... eta_NG)                          !
!           SNAKE_SNAP_xxx.DAT 自由水面快照 (x, y, eta)，xxx = 時間(秒)                !
!           SNAKE_PADDLE.DAT 各造波板相位與參數                                       !
!=====================================================================================!

MODULE SNAKEPAR
  IMPLICIT NONE
  INTEGER, PARAMETER :: DP = KIND(1.D0)
  REAL(DP), PARAMETER :: PI = 3.14159265358979324D0, GRAV = 9.81D0
!---------------- 水池與網格 ----------------
  REAL(DP), PARAMETER :: LX = 100.D0      ! 池長 (m)
  REAL(DP), PARAMETER :: LY = 30.D0       ! 池寬 (m)
  REAL(DP), PARAMETER :: H  = 1.D0        ! 水深 (m)
  REAL(DP), PARAMETER :: DX = 0.5D0       ! 自由水面與側壁水平元素邊長 (m)，建議 <= L/10
  INTEGER,  PARAMETER :: NZ = 4           ! 水深方向元素層數
!---------------- 蛇形造波機 ----------------
  INTEGER,  PARAMETER :: NPAD  = 10       ! 造波板片數
  REAL(DP), PARAMETER :: BPAD  = 1.D0     ! 每片寬度 (m)
  REAL(DP), PARAMETER :: YPAD0 = 10.D0    ! 第一片造波板起點 y (m)  -> 造波板置中 y = 10~20
  REAL(DP), PARAMETER :: TW    = 2.D0     ! 造波週期 (s)
  REAL(DP), PARAMETER :: THETA = 20.D0    ! 斜向波角度 (度)，0 = 垂直造波板
  REAL(DP), PARAMETER :: APAD  = 0.05D0   ! 造波板位移振幅 (m) (衝程 = 2*APAD)
!---------------- 時間積分 ----------------
  REAL(DP), PARAMETER :: TRAMP = 3.D0*TW  ! 漸增時間 (s)
  REAL(DP), PARAMETER :: DT    = TW/20.D0 ! 時間間距 (s)
  REAL(DP), PARAMETER :: TEND  = 90.D0    ! 模擬總時間 (s)
  INTEGER,  PARAMETER :: NSNAP = 9
  REAL(DP), PARAMETER :: TSNAP(NSNAP) = (/10.D0,20.D0,30.D0,40.D0,50.D0,60.D0,70.D0,80.D0,90.D0/)
  INTEGER,  PARAMETER :: NG = 9           ! 波高計數
  REAL(DP), PARAMETER :: GXP(NG) = (/5.D0,10.D0,20.D0,40.D0,60.D0,80.D0,95.D0,20.D0,20.D0/)
  REAL(DP), PARAMETER :: GYP(NG) = (/15.D0,15.D0,15.D0,15.D0,15.D0,15.D0,15.D0,20.D0,25.D0/)
!---------------- 消波區 (x = XD0 ~ LX) ----------------
  REAL(DP), PARAMETER :: XD0   = 90.D0    ! 消波區起點 (m)，約 2 倍波長；<= 0 不設消波區
  REAL(DP), PARAMETER :: ALPHA = 1.D0     ! 消波強度係數
!---------------- 積分 ----------------
  REAL(DP), PARAMETER :: RNEAR = 3.D0*DX  ! 近元素判斷距離
  INTEGER,  PARAMETER :: NSUBN = 4, NGN = 3   ! 近元素：子分割數、每子格 Gauss 點數
!---------------- 網格陣列 ----------------
  INTEGER :: N, NF, NW, NWM, NXF, NYF
  REAL(DP), ALLOCATABLE :: XC(:,:), E1(:,:), E2(:,:), XNR(:,:), AR(:)
  INTEGER,  ALLOCATABLE :: IGRP(:), IPAD(:), IFS(:), IWL(:), IWM(:), ICOL(:)
  REAL(DP) :: OMEGA, WK, WKH, WL
END MODULE SNAKEPAR

!=====================================================================================
PROGRAM SNAKETD
  USE SNAKEPAR
  IMPLICIT NONE
  REAL(DP), ALLOCATABLE :: A(:,:), B(:,:), MFS(:,:), WFS(:,:)
  REAL(DP), ALLOCATABLE :: PHI(:), ETA(:), PHASE(:)
  REAL(DP), ALLOCATABLE :: K1P(:),K1E(:),K2P(:),K2E(:),K3P(:),K3E(:),K4P(:),K4E(:)
  REAL(DP), ALLOCATABLE :: QW(:), NU(:)
  INTEGER,  ALLOCATABLE :: IPIV(:)
  INTEGER :: INFO, I, J, NST, ISTEP, IS, IGID(NG), NRHS
  INTEGER :: IC0, IC1, IRATE
  REAL(DP) :: T, DMIN, D, YC
  CHARACTER(LEN=40) :: FNAME

  CALL SYSTEM_CLOCK(IC0, IRATE)
  OPEN(10, FILE='SNAKE_LOG.TXT')

  CALL DISPER
  CALL MESH
  WRITE(10,'(A,F8.3,A,F8.4,A,F8.4,A,F8.3,A)') ' T=',TW,' s  kh=',WKH,'  k=',WK,'  L=',WL,' m'
  WRITE(10,'(A,F6.2)') ' L/DX = ', WL/DX
  WRITE(10,'(A,I7,A,I7,A,I7,A,I5)') ' N=',N,'  NF=',NF,'  NW=',NW,'  NWM=',NWM
  WRITE(*,*) 'N =',N,'  NF =',NF,'  kh =',WKH,'  L =',WL

!---------------- 組立矩陣 A x = B ----------------
!   A = [ -G(:,FS) , H'(:,W) ] ;  B = [ H'(:,FS) , G(:,WM) ]   (H' = H + 0.5 I)
  NRHS = NF + NWM
  ALLOCATE(A(N,N), B(N,NRHS), IPIV(N))
  CALL ASSEMBLE(A, B, NRHS)
  CALL SYSTEM_CLOCK(IC1); WRITE(*,*) ' assembly done, s =', DBLE(IC1-IC0)/IRATE
  WRITE(10,*) ' assembly done, s =', DBLE(IC1-IC0)/IRATE

  CALL DGETRF(N, N, A, N, IPIV, INFO)
  IF (INFO /= 0) THEN
     WRITE(*,*) ' DGETRF INFO =', INFO ; STOP
  ENDIF
  CALL DGETRS('N', N, NRHS, A, N, IPIV, B, N, INFO)
  DEALLOCATE(A)
  CALL SYSTEM_CLOCK(IC1); WRITE(*,*) ' LU + solve done, s =', DBLE(IC1-IC0)/IRATE
  WRITE(10,*) ' LU + solve done, s =', DBLE(IC1-IC0)/IRATE

  ALLOCATE(MFS(NF,NF), WFS(NF,NWM))
  DO J = 1, NF
     DO I = 1, NF
        MFS(I,J) = B(IFS(I), J)
     ENDDO
  ENDDO
  DO J = 1, NWM
     DO I = 1, NF
        WFS(I,J) = B(IFS(I), NF+J)
     ENDDO
  ENDDO
  DEALLOCATE(B)

!---------------- 造波板相位 ----------------
  ALLOCATE(PHASE(NWM), QW(NWM))
  YC = YPAD0 + NPAD*BPAD/2.D0
  OPEN(13, FILE='SNAKE_PADDLE.DAT')
  WRITE(13,'(A)') '# element  paddle  y_elem  y_paddle_center  phase(rad)'
  DO I = 1, NWM
     J = IWM(I)
     PHASE(I) = WK*SIN(THETA*PI/180.D0)*(YPAD0+(IPAD(J)+0.5D0)*BPAD - YC)
     WRITE(13,'(2I6,3F12.5)') J, IPAD(J)+1, XC(2,J), YPAD0+(IPAD(J)+0.5D0)*BPAD, PHASE(I)
  ENDDO
  CLOSE(13)

!---------------- 消波係數 NU(x) ----------------
  ALLOCATE(NU(NF))
  NU = 0.D0
  IF (XD0 > 0.D0) THEN
     DO I = 1, NF
        IF (XC(1,IFS(I)) > XD0) NU(I) = ALPHA*OMEGA*((XC(1,IFS(I))-XD0)/(LX-XD0))**2
     ENDDO
  ENDIF
  WRITE(10,'(A,F8.2,A,F8.4)') ' damping zone XD0 =', XD0, '   max NU =', MAXVAL(NU)

!---------------- 波高計位置 (最近之自由水面元素) ----------------
  DO IS = 1, NG
     DMIN = 1.D30
     DO I = 1, NF
        D = (XC(1,IFS(I))-GXP(IS))**2 + (XC(2,IFS(I))-GYP(IS))**2
        IF (D < DMIN) THEN
           DMIN = D ; IGID(IS) = I
        ENDIF
     ENDDO
  ENDDO
  OPEN(11, FILE='SNAKE_GAUGE.DAT')
  WRITE(11,'(A,9(A,F6.1,A,F5.1,A))') '#  t(s)', (' (',GXP(IS),',',GYP(IS),')', IS=1,NG)

!---------------- 時間積分 RK4 ----------------
  ALLOCATE(PHI(NF), ETA(NF), K1P(NF),K1E(NF),K2P(NF),K2E(NF),K3P(NF),K3E(NF),K4P(NF),K4E(NF))
  PHI = 0.D0 ; ETA = 0.D0
  NST = NINT(TEND/DT)
  DO ISTEP = 0, NST
     T = ISTEP*DT
     WRITE(11,'(F9.3,9ES15.6)') T, (ETA(IGID(IS)), IS=1,NG)
     DO IS = 1, NSNAP
        IF (ABS(T-TSNAP(IS)) < 1.D-9) THEN
           WRITE(FNAME,'(A,I3.3,A)') 'SNAKE_SNAP_', NINT(TSNAP(IS)), '.DAT'
           OPEN(12, FILE=FNAME)
           DO I = 1, NF
              WRITE(12,'(2F10.4,ES15.6)') XC(1,IFS(I)), XC(2,IFS(I)), ETA(I)
           ENDDO
           CLOSE(12)
        ENDIF
     ENDDO
     IF (ISTEP == NST) EXIT

     CALL RHS(T,          PHI,              ETA,              K1P, K1E)
     CALL RHS(T+DT/2.D0,  PHI+DT/2.D0*K1P,  ETA+DT/2.D0*K1E,  K2P, K2E)
     CALL RHS(T+DT/2.D0,  PHI+DT/2.D0*K2P,  ETA+DT/2.D0*K2E,  K3P, K3E)
     CALL RHS(T+DT,       PHI+DT*K3P,       ETA+DT*K3E,       K4P, K4E)
     PHI = PHI + DT/6.D0*(K1P + 2.D0*K2P + 2.D0*K3P + K4P)
     ETA = ETA + DT/6.D0*(K1E + 2.D0*K2E + 2.D0*K3E + K4E)

     IF (MOD(ISTEP+1,50) == 0) WRITE(*,'(A,F8.2,A,ES12.4)') ' t =', (ISTEP+1)*DT, '  max|eta| =', MAXVAL(ABS(ETA))
  ENDDO
  CLOSE(11)

  CALL SYSTEM_CLOCK(IC1)
  WRITE(*,*)  ' finished, total s =', DBLE(IC1-IC0)/IRATE
  WRITE(10,*) ' finished, total s =', DBLE(IC1-IC0)/IRATE
  CLOSE(10)

CONTAINS

  SUBROUTINE RHS(TT, P, E, DP_DT, DE_DT)
    REAL(DP), INTENT(IN)  :: TT, P(:), E(:)
    REAL(DP), INTENT(OUT) :: DP_DT(:), DE_DT(:)
    REAL(DP) :: R, DR, U
    INTEGER  :: M
    IF (TT < TRAMP) THEN
       R  = 0.5D0*(1.D0 - COS(PI*TT/TRAMP))
       DR = 0.5D0*PI/TRAMP*SIN(PI*TT/TRAMP)
    ELSE
       R = 1.D0 ; DR = 0.D0
    ENDIF
    DO M = 1, NWM
       U = APAD*( DR*SIN(OMEGA*TT-PHASE(M)) + R*OMEGA*COS(OMEGA*TT-PHASE(M)) )
       QW(M) = -U                       ! dphi/dn (外法向 -x)
    ENDDO
    DE_DT = -MATMUL(MFS, P) + MATMUL(WFS, QW) - NU*E
    DP_DT = -GRAV*E - NU*P
  END SUBROUTINE RHS

END PROGRAM SNAKETD

!=====================================================================================
SUBROUTINE DISPER
!  線性延散關係 omega^2 = g k tanh(kh)
  USE SNAKEPAR
  IMPLICIT NONE
  REAL(DP) :: C11, XI, XJ
  OMEGA = 2.D0*PI/TW
  C11 = OMEGA**2*H/GRAV
  XJ = C11
  DO
     XI = XJ
     XJ = C11/TANH(XI)
     IF (ABS(XI-XJ) < 1.D-13) EXIT
  ENDDO
  WKH = XJ ; WK = XJ/H ; WL = 2.D0*PI/WK
END SUBROUTINE DISPER

!=====================================================================================
SUBROUTINE MESH
!  元素順序：自由水面 -> x=0 牆(含造波板) -> x=LX 牆 -> y=0 牆 -> y=LY 牆
!  IGRP = 0 自由水面, 1 直立壁, 2 造波板 ； IPAD = 造波板編號(0 起算)，非造波板 = -1
  USE SNAKEPAR
  IMPLICIT NONE
  INTEGER :: I, J, K, M, IP
  REAL(DP) :: DZ, YC

  NXF = NINT(LX/DX) ; NYF = NINT(LY/DX) ; DZ = H/NZ
  N = NXF*NYF + 2*NYF*NZ + 2*NXF*NZ
  ALLOCATE(XC(3,N), E1(3,N), E2(3,N), XNR(3,N), AR(N), IGRP(N), IPAD(N), ICOL(N))
  M = 0
  DO I = 1, NXF                         ! 自由水面 z=0，法向 +z
     DO J = 1, NYF
        M = M + 1
        CALL SETEL(M, (I-0.5D0)*DX, (J-0.5D0)*DX, 0.D0, (/DX/2,0.D0,0.D0/), (/0.D0,DX/2,0.D0/), &
                   (/0.D0,0.D0,1.D0/), 0, -1)
     ENDDO
  ENDDO
  DO J = 1, NYF                         ! x=0 牆，法向 -x
     YC = (J-0.5D0)*DX
     IP = -1
     IF (YC > YPAD0 .AND. YC < YPAD0+NPAD*BPAD) IP = INT((YC-YPAD0)/BPAD)
     DO K = 1, NZ
        M = M + 1
        IF (IP >= 0) THEN
           CALL SETEL(M, 0.D0, YC, -(K-0.5D0)*DZ, (/0.D0,DX/2,0.D0/), (/0.D0,0.D0,DZ/2/), &
                      (/-1.D0,0.D0,0.D0/), 2, IP)
        ELSE
           CALL SETEL(M, 0.D0, YC, -(K-0.5D0)*DZ, (/0.D0,DX/2,0.D0/), (/0.D0,0.D0,DZ/2/), &
                      (/-1.D0,0.D0,0.D0/), 1, -1)
        ENDIF
     ENDDO
  ENDDO
  DO J = 1, NYF                         ! x=LX 牆，法向 +x
     DO K = 1, NZ
        M = M + 1
        CALL SETEL(M, LX, (J-0.5D0)*DX, -(K-0.5D0)*DZ, (/0.D0,DX/2,0.D0/), (/0.D0,0.D0,DZ/2/), &
                   (/1.D0,0.D0,0.D0/), 1, -1)
     ENDDO
  ENDDO
  DO I = 1, NXF                         ! y=0 牆，法向 -y
     DO K = 1, NZ
        M = M + 1
        CALL SETEL(M, (I-0.5D0)*DX, 0.D0, -(K-0.5D0)*DZ, (/DX/2,0.D0,0.D0/), (/0.D0,0.D0,DZ/2/), &
                   (/0.D0,-1.D0,0.D0/), 1, -1)
     ENDDO
  ENDDO
  DO I = 1, NXF                         ! y=LY 牆，法向 +y
     DO K = 1, NZ
        M = M + 1
        CALL SETEL(M, (I-0.5D0)*DX, LY, -(K-0.5D0)*DZ, (/DX/2,0.D0,0.D0/), (/0.D0,0.D0,DZ/2/), &
                   (/0.D0,1.D0,0.D0/), 1, -1)
     ENDDO
  ENDDO

  NF  = COUNT(IGRP == 0)
  NW  = COUNT(IGRP >  0)
  NWM = COUNT(IGRP == 2)
  ALLOCATE(IFS(NF), IWL(NW), IWM(NWM))
  I = 0 ; J = 0 ; K = 0
  DO M = 1, N
     IF (IGRP(M) == 0) THEN
        I = I + 1 ; IFS(I) = M ; ICOL(M) = I       ! B 中之欄位
     ELSE
        J = J + 1 ; IWL(J) = M
        IF (IGRP(M) == 2) THEN
           K = K + 1 ; IWM(K) = M ; ICOL(M) = NF + K
        ELSE
           ICOL(M) = 0
        ENDIF
     ENDIF
  ENDDO
END SUBROUTINE MESH

SUBROUTINE SETEL(M, X0, Y0, Z0, A1, A2, ANRM, IG, IP)
  USE SNAKEPAR
  IMPLICIT NONE
  INTEGER,  INTENT(IN) :: M, IG, IP
  REAL(DP), INTENT(IN) :: X0, Y0, Z0, A1(3), A2(3), ANRM(3)
  XC(:,M) = (/X0, Y0, Z0/)
  E1(:,M) = A1 ; E2(:,M) = A2 ; XNR(:,M) = ANRM
  AR(M) = 4.D0*SQRT(SUM(A1**2))*SQRT(SUM(A2**2))
  IGRP(M) = IG ; IPAD(M) = IP
END SUBROUTINE SETEL

!=====================================================================================
SUBROUTINE ASSEMBLE(A, B, NRHS)
!  A = [ -G(:,FS) , H'(:,W) ] ;  B = [ H'(:,FS) , G(:,WM) ]
  USE SNAKEPAR
  IMPLICIT NONE
  INTEGER,  INTENT(IN)  :: NRHS
  REAL(DP), INTENT(OUT) :: A(N,N), B(N,NRHS)
  INTEGER  :: I, J, NSUB, NGP
  REAL(DP) :: P(3), PM(3), GIJ, HIJ, D1, D2
  LOGICAL  :: LSELF

  B = 0.D0
!$OMP PARALLEL DO PRIVATE(I,J,P,PM,GIJ,HIJ,D1,D2,NSUB,NGP,LSELF) SCHEDULE(DYNAMIC,16)
  DO I = 1, N
     P  = XC(:,I)
     PM = (/P(1), P(2), -2.D0*H - P(3)/)          ! 對底床之鏡像點
     DO J = 1, N
        D1 = SQRT(SUM((XC(:,J)-P )**2))
        D2 = SQRT(SUM((XC(:,J)-PM)**2))
        LSELF = (I == J)
        IF (MIN(D1,D2) < RNEAR .OR. LSELF) THEN
           NSUB = NSUBN ; NGP = NGN
        ELSE
           NSUB = 1 ; NGP = 2
        ENDIF
        CALL KERNEL(P, PM, J, NSUB, NGP, LSELF, GIJ, HIJ)
        IF (LSELF) HIJ = HIJ + 0.5D0
        IF (IGRP(J) == 0) THEN
           A(I,J) = -GIJ
           B(I,ICOL(J)) = HIJ
        ELSE
           A(I,J) = HIJ
           IF (IGRP(J) == 2) B(I,ICOL(J)) = GIJ
        ENDIF
     ENDDO
  ENDDO
!$OMP END PARALLEL DO
END SUBROUTINE ASSEMBLE

!=====================================================================================
SUBROUTINE KERNEL(P, PM, J, NSUB, NGP, LSELF, GIJ, HIJ)
!  元素 J 對配置點 P 之積分 (含鏡像點 PM)：
!     GIJ = INT[ (1/r + 1/r') /(4 pi) ] dS
!     HIJ = INT[ d/dn (1/r + 1/r') /(4 pi) ] dS
!  LSELF = .TRUE. 時 1/r 部分以解析式計算，d(1/r)/dn = 0 (平面元素)
  USE SNAKEPAR
  IMPLICIT NONE
  INTEGER,  INTENT(IN)  :: J, NSUB, NGP
  REAL(DP), INTENT(IN)  :: P(3), PM(3)
  LOGICAL,  INTENT(IN)  :: LSELF
  REAL(DP), INTENT(OUT) :: GIJ, HIJ
  REAL(DP) :: XG(3), WG(3), S, T, W, Q(3), D(3), DM(3), R, RM, SA, SB, AA, BB, DD
  INTEGER  :: IA, IB, IG, JG

  IF (NGP == 2) THEN
     XG(1:2) = (/-0.577350269189625765D0, 0.577350269189625765D0/)
     WG(1:2) = (/1.D0, 1.D0/)
  ELSE
     XG = (/-0.774596669241483377D0, 0.D0, 0.774596669241483377D0/)
     WG = (/0.555555555555555556D0, 0.888888888888888889D0, 0.555555555555555556D0/)
  ENDIF

  GIJ = 0.D0 ; HIJ = 0.D0
  DO IA = 1, NSUB
     SA = -1.D0 + (2*IA-1)/DBLE(NSUB)
     DO IB = 1, NSUB
        SB = -1.D0 + (2*IB-1)/DBLE(NSUB)
        DO IG = 1, NGP
           DO JG = 1, NGP
              S = SA + XG(IG)/NSUB
              T = SB + XG(JG)/NSUB
              W = WG(IG)*WG(JG)/NSUB**2 * AR(J)/4.D0
              Q = XC(:,J) + S*E1(:,J) + T*E2(:,J)
              D  = Q - P  ; R  = SQRT(SUM(D**2))
              DM = Q - PM ; RM = SQRT(SUM(DM**2))
              IF (.NOT. LSELF) THEN
                 GIJ = GIJ + W/R
                 HIJ = HIJ - W*SUM(D*XNR(:,J))/R**3
              ENDIF
              GIJ = GIJ + W/RM
              HIJ = HIJ - W*SUM(DM*XNR(:,J))/RM**3
           ENDDO
        ENDDO
     ENDDO
  ENDDO

  IF (LSELF) THEN        ! 矩形中心點 1/r 解析積分，半邊長 AA, BB
     AA = SQRT(SUM(E1(:,J)**2)) ; BB = SQRT(SUM(E2(:,J)**2)) ; DD = SQRT(AA**2+BB**2)
     GIJ = GIJ + 4.D0*( AA*LOG((BB+DD)/AA) + BB*LOG((AA+DD)/BB) )
  ENDIF

  GIJ = GIJ/(4.D0*PI)
  HIJ = HIJ/(4.D0*PI)
END SUBROUTINE KERNEL
