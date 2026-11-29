!=====================================================================================!
!  SnakeTD2_R1.f90  三維時間域邊界元素法 - 平面水池蛇形造波「二階攝動法」計算           !
!  R1 (2026-11-22, 第三本第 7 章)：
!   (1) x=0 牆面鏡像：phi_W = -PW*phi_F + PQ*q_P
!   (2) phi1_zz 以局部四階多項式計算，上端 phi_z(0) = q_FS、下端 phi_z(-h) = 0
!   (3) 造波板二階條件含 -xi_y*phi_y 項 (分段造波板接縫的通量，IYTERM = 1)
!   (4) X2H 預設為第 6、7 章二階理論值 (含 -xi_y*phi_y 項)
!  2026-10-23 由 SnakeTD.f90 (線性) 擴充；線性版保留不動                                 !
!                                                                                     !
!  計算域、網格、鏡像格林函數、消波區與 SnakeTD.f90 相同                                !
!  一階與二階使用同一 BEM 係數矩陣，只做一次 LU 分解；RK4 時間積分                      !
!  二階自由水面與造波板條件見主程式說明                                                 !
!                                                                                     !
!  編譯 (64 位元，記憶體約需 3.5 GB)：                                                 !
!     gfortran -O3 -fopenmp -fexternal-blas SnakeTD2_R1.f90 -llapack -lblas -o SnakeTD2   !
!     gfortran -O3 -fopenmp SnakeTD2_R1.f90 lapack_mini.f90 -o SnakeTD2                  !
!     ifx /O3 /Qopenmp /Qmkl SnakeTD2_R1.f90                                             !
!                                                                                     !
!  輸出檔 : SNAKE2_LOG.TXT        計算參數與時間                                        !
!           SNAKE2_GAUGE1.DAT     波高計一階 eta1(t)                                    !
!           SNAKE2_GAUGE2.DAT     波高計二階 eta2(t)                                    !
!           SNAKE2_SNAP_xxx.DAT   自由水面快照 (x, y, eta1, eta2, eta1+eta2)            !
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
  REAL(DP), PARAMETER :: TW    = 3.D0     ! 造波週期 (s)  (二階計算：倍頻自由波 L2=3.35 m，DX=0.5 m 可解析)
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
  REAL(DP), PARAMETER :: YDW   = 5.D0     ! 兩側消波區寬度 (m)；<= 0 不設側消波區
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
PROGRAM SNAKETD2
!  二階攝動法時間域計算：eta = eta1 + eta2 , phi = phi1 + phi2
!  一階、二階使用相同之 BEM 係數矩陣 (只做一次 LU 分解)
!
!  自由水面 (z=0)：
!     d(eta1)/dt = q1 - NU*eta1 ,                d(phi1)/dt = -g*eta1 - NU*phi1
!     d(eta2)/dt = q2 - div_h(eta1*grad_h phi1) - NU*eta2
!     d(phi2)/dt = -g*eta2 - 0.5*|grad phi1|^2 - eta1*d2phi1/dzdt - NU*phi2
!     其中 q = dphi/dz (由 BEM 求得)，|grad phi1|^2 = phi1x^2 + phi1y^2 + q1^2，
!          d2phi1/dzdt = dq1/dt = -MFS*(dphi1/dt) + WFS*dqw1/dt
!  造波板 (x = 0，外法向 -x)：
!     一階  dphi1/dn = -dX1/dt
!     二階  dphi2/dn = X1 * phi1_xx - X1_y*phi1_y ,  phi1_xx = -(phi1_yy + phi1_zz) (由造波板上 phi1 差分)
!           X1_y*phi1_y：分段造波板在接縫處位移不連續，接縫通量 -[X1]*phi1_y 平均分給兩側造波板
!     二階造波板修正運動 X2(y,t) = R(t)^2 * Re{ X2H * exp(2i(ky*(y_n-y_c) - omega*t)) }
!        用以抑制二階寄生自由波 (2omega, 2ky)；二階條件成為 dphi2/dn = X1*phi1_xx - dX2/dt
!        X2H = (X2RE, X2IM)；ICORR = 0 不加修正
!        預設值為無限長蛇形造波二階理論值 (第 6 章 so3.py / 第 7 章 so3m.py，含 -xi_y phi_y 項)
!           T=3 s, theta=20 deg, APAD=0.05 m：X2H = (1.196E-5, 1.2401E-3) m
!        改變 T、THETA、APAD 時需重新計算 X2H (so3m.py)
!  水平導數以元素形心規則網格之二階中央差分計算 (邊界用二階單邊差分)
  USE SNAKEPAR
  IMPLICIT NONE
  REAL(DP), ALLOCATABLE :: A(:,:), B(:,:), MFS(:,:), WFS(:,:), PW(:,:), PQ(:,:)
  REAL(DP), ALLOCATABLE :: S(:,:), K1(:,:), K2(:,:), K3(:,:), K4(:,:)
  REAL(DP), ALLOCATABLE :: PHASE(:), NU(:)
  INTEGER,  ALLOCATABLE :: IPIV(:), IPL(:)
  INTEGER,  PARAMETER :: ICORR = 1, IYTERM = 1
  REAL(DP), PARAMETER :: X2RE = 1.1963975D-5, X2IM = 1.2400705D-3   ! 理論值 (so3m.py, T=3 s, 20 deg, APAD=0.05 m)
  REAL(DP) :: DZZ(NZ,NZ+1)
  REAL(DP), ALLOCATABLE :: YREL(:)
  INTEGER :: INFO, I, J, NST, ISTEP, IS, IGID(NG), NRHS
  INTEGER :: IC0, IC1, IRATE
  REAL(DP) :: T, DMIN, D, YC
  CHARACTER(LEN=40) :: FNAME

  CALL SYSTEM_CLOCK(IC0, IRATE)
  OPEN(10, FILE='SNAKE2_LOG.TXT')
  CALL DISPER
  CALL MESH
  WRITE(10,'(A,F8.3,A,F8.4,A,F8.4,A,F8.3,A)') ' T=',TW,' s  kh=',WKH,'  k=',WK,'  L=',WL,' m'
  WRITE(10,'(A,I7,A,I7,A,I7,A,I5)') ' N=',N,'  NF=',NF,'  NW=',NW,'  NWM=',NWM
  WRITE(*,*) 'N =',N,'  NF =',NF,'  kh =',WKH,'  L =',WL

  NRHS = NF + NWM
  ALLOCATE(A(N,N), B(N,NRHS), IPIV(N))
  CALL ASSEMBLE(A, B, NRHS)
  CALL DGETRF(N, N, A, N, IPIV, INFO)
  IF (INFO /= 0) THEN
     WRITE(*,*) ' DGETRF INFO =', INFO ; STOP
  ENDIF
  CALL DGETRS('N', N, NRHS, A, N, IPIV, B, N, INFO)
  DEALLOCATE(A)
  CALL SYSTEM_CLOCK(IC1); WRITE(*,*) ' LU + solve done, s =', DBLE(IC1-IC0)/IRATE

!  自由水面算子 MFS, WFS ；x=0 牆面 phi 算子 PW, PQ (x=0 牆元素編號 NF+1 ~ NF+NYF*NZ)
  ALLOCATE(MFS(NF,NF), WFS(NF,NWM), PW(NYF*NZ,NF), PQ(NYF*NZ,NWM), IPL(NWM))
  DO J = 1, NF
     DO I = 1, NF
        MFS(I,J) = B(IFS(I), J)
     ENDDO
     DO I = 1, NYF*NZ
        PW(I,J) = B(NF+I, J)
     ENDDO
  ENDDO
  DO J = 1, NWM
     DO I = 1, NF
        WFS(I,J) = B(IFS(I), NF+J)
     ENDDO
     DO I = 1, NYF*NZ
        PQ(I,J) = B(NF+I, NF+J)
     ENDDO
     IPL(J) = IWM(J) - NF          ! 造波板元素在 x=0 牆 (y,z) 網格之位置
  ENDDO
  DEALLOCATE(B)

  CALL SETDZZ(DZZ)
  ALLOCATE(PHASE(NWM), NU(NF), YREL(NWM))
  YC = YPAD0 + NPAD*BPAD/2.D0
  DO I = 1, NWM
     YREL(I) = YPAD0+(IPAD(IWM(I))+0.5D0)*BPAD - YC
     PHASE(I) = WK*SIN(THETA*PI/180.D0)*(YPAD0+(IPAD(IWM(I))+0.5D0)*BPAD - YC)
  ENDDO
  NU = 0.D0
  DO I = 1, NF
     YC = XC(2,IFS(I))
     IF (XD0 > 0.D0 .AND. XC(1,IFS(I)) > XD0) NU(I) = ALPHA*OMEGA*((XC(1,IFS(I))-XD0)/(LX-XD0))**2
     IF (YDW > 0.D0) THEN
        IF (YC < YDW)    NU(I) = MAX(NU(I), ALPHA*OMEGA*((YDW-YC)/YDW)**2)
        IF (YC > LY-YDW) NU(I) = MAX(NU(I), ALPHA*OMEGA*((YC-(LY-YDW))/YDW)**2)
     ENDIF
  ENDDO

  DO IS = 1, NG
     DMIN = 1.D30
     DO I = 1, NF
        D = (XC(1,IFS(I))-GXP(IS))**2 + (XC(2,IFS(I))-GYP(IS))**2
        IF (D < DMIN) THEN
           DMIN = D ; IGID(IS) = I
        ENDIF
     ENDDO
  ENDDO
  OPEN(11, FILE='SNAKE2_GAUGE1.DAT')     ! 一階 eta1
  OPEN(14, FILE='SNAKE2_GAUGE2.DAT')     ! 二階 eta2
  WRITE(11,'(A,9(A,F6.1,A,F5.1,A))') '# eta1  t(s)', (' (',GXP(IS),',',GYP(IS),')', IS=1,NG)
  WRITE(14,'(A,9(A,F6.1,A,F5.1,A))') '# eta2  t(s)', (' (',GXP(IS),',',GYP(IS),')', IS=1,NG)

!  狀態 S(:,1)=phi1, S(:,2)=eta1, S(:,3)=phi2, S(:,4)=eta2
  ALLOCATE(S(NF,4), K1(NF,4), K2(NF,4), K3(NF,4), K4(NF,4))
  S = 0.D0
  NST = NINT(TEND/DT)
  DO ISTEP = 0, NST
     T = ISTEP*DT
     WRITE(11,'(F9.3,9ES15.6)') T, (S(IGID(IS),2), IS=1,NG)
     WRITE(14,'(F9.3,9ES15.6)') T, (S(IGID(IS),4), IS=1,NG)
     DO IS = 1, NSNAP
        IF (ABS(T-TSNAP(IS)) < 1.D-9) THEN
           WRITE(FNAME,'(A,I3.3,A)') 'SNAKE2_SNAP_', NINT(TSNAP(IS)), '.DAT'
           OPEN(12, FILE=FNAME)
           WRITE(12,'(A)') '#   x(m)      y(m)      eta1(m)        eta2(m)     eta1+eta2(m)'
           DO I = 1, NF
              WRITE(12,'(2F10.4,3ES15.6)') XC(1,IFS(I)), XC(2,IFS(I)), S(I,2), S(I,4), S(I,2)+S(I,4)
           ENDDO
           CLOSE(12)
        ENDIF
     ENDDO
     IF (ISTEP == NST) EXIT
     CALL RHS2(T,          S,              K1)
     CALL RHS2(T+DT/2.D0,  S+DT/2.D0*K1,   K2)
     CALL RHS2(T+DT/2.D0,  S+DT/2.D0*K2,   K3)
     CALL RHS2(T+DT,       S+DT*K3,        K4)
     S = S + DT/6.D0*(K1 + 2.D0*K2 + 2.D0*K3 + K4)
     IF (MOD(ISTEP+1,50) == 0) WRITE(*,'(A,F8.2,A,ES12.4,A,ES12.4)') ' t =', (ISTEP+1)*DT, &
        '  max|eta1| =', MAXVAL(ABS(S(:,2))), '  max|eta2| =', MAXVAL(ABS(S(:,4)))
  ENDDO
  CLOSE(11) ; CLOSE(14)
  CALL SYSTEM_CLOCK(IC1)
  WRITE(*,*)  ' finished, total s =', DBLE(IC1-IC0)/IRATE
  WRITE(10,*) ' finished, total s =', DBLE(IC1-IC0)/IRATE
  CLOSE(10)

CONTAINS

  SUBROUTINE RHS2(TT, SS, DS)
    REAL(DP), INTENT(IN)  :: TT, SS(NF,4)
    REAL(DP), INTENT(OUT) :: DS(NF,4)
    REAL(DP) :: R, R1, R2, AA, SN, CS, DZ, X2T
    COMPLEX(DP) :: EX2
    REAL(DP) :: X1(NWM), QW1(NWM), QW1T(NWM), QW2(NWM)
    REAL(DP) :: P1T(NF), Q1(NF), Q1T(NF), Q2(NF)
    REAL(DP) :: PWALL(NYF,NZ), PYY(NYF,NZ), PZZ(NYF,NZ)
    REAL(DP) :: P(NXF,NYF), E(NXF,NYF), PX(NXF,NYF), PY(NXF,NYF), EX(NXF,NYF), EY(NXF,NYF)
    REAL(DP) :: PXX(NXF,NYF), PYY2(NXF,NYF)
    REAL(DP) :: WORK(NF,3), QQ(NF,3), TMP(NYF*NZ), QTOP(NYF)
    REAL(DP) :: XP(0:NPAD+1), PYJ(NZ), FJ(NZ), ADD(NPAD,NZ), YJ
    INTEGER  :: M, I2, J2, JP, JC

    IF (TT < TRAMP) THEN
       AA = PI/TRAMP
       R  = 0.5D0*(1.D0-COS(AA*TT)) ; R1 = 0.5D0*AA*SIN(AA*TT) ; R2 = 0.5D0*AA*AA*COS(AA*TT)
    ELSE
       R = 1.D0 ; R1 = 0.D0 ; R2 = 0.D0
    ENDIF
    DO M = 1, NWM
       SN = SIN(OMEGA*TT-PHASE(M)) ; CS = COS(OMEGA*TT-PHASE(M))
       X1(M)   = APAD*R*SN
       QW1(M)  = -APAD*(R1*SN + R*OMEGA*CS)
       QW1T(M) = -APAD*(R2*SN + 2.D0*R1*OMEGA*CS - R*OMEGA**2*SN)
    ENDDO

    P1T = -GRAV*SS(:,2) - NU*SS(:,1)
    WORK(:,1) = SS(:,1) ; WORK(:,2) = P1T ; WORK(:,3) = SS(:,3)
    QQ = MATMUL(MFS, WORK)                       ! 一次矩陣乘三個向量
    Q1  = -QQ(:,1) + MATMUL(WFS, QW1)
    Q1T = -QQ(:,2) + MATMUL(WFS, QW1T)

!   造波板上 phi1_xx = -(phi1_yy + phi1_zz)
    TMP = -MATMUL(PW, SS(:,1)) + MATMUL(PQ, QW1)          ! R1: phi_W = -PW*phi_F + PQ*q_P
    DO J2 = 1, NYF
       DO I2 = 1, NZ
          PWALL(J2,I2) = TMP((J2-1)*NZ + I2)
       ENDDO
    ENDDO
    DZ = H/NZ
    CALL D2DIF(PWALL, NYF, NZ, DX, 1, PYY)
!   R1: phi_zz 由局部多項式 (上端 phi_z(0) = q_FS 外插至 x = 0，下端 phi_z(-h) = 0)
    DO J2 = 1, NYF
       QTOP(J2) = 1.5D0*Q1(J2) - 0.5D0*Q1(NYF+J2)
       DO I2 = 1, NZ
          PZZ(J2,I2) = DOT_PRODUCT(DZZ(I2,1:NZ), PWALL(J2,:)) + DZZ(I2,NZ+1)*QTOP(J2)
       ENDDO
    ENDDO
!   R1: -X1_y*phi1_y 項 (接縫通量)
    ADD = 0.D0
    IF (IYTERM /= 0) THEN
       XP = 0.D0
       DO JP = 1, NPAD
          XP(JP) = APAD*R*SIN(OMEGA*TT - WK*SIN(THETA*PI/180.D0)*(YPAD0+(JP-0.5D0)*BPAD-(YPAD0+NPAD*BPAD/2.D0)))
       ENDDO
       DO JP = 0, NPAD                       ! 接縫 JP 位於第 JP 與 JP+1 片之間
          YJ = YPAD0 + JP*BPAD
          IF (YJ < 1.D-9 .OR. YJ > LY-1.D-9) CYCLE      ! 靠側壁：無此項
          JC = NINT(YJ/DX)
          PYJ = (PWALL(JC+1,:) - PWALL(JC,:))/DX
          FJ = -(XP(JP+1) - XP(JP))*PYJ
          IF (JP >= 1)    ADD(JP,:)   = ADD(JP,:)   + 0.5D0*FJ
          IF (JP <= NPAD-1) ADD(JP+1,:) = ADD(JP+1,:) + 0.5D0*FJ
       ENDDO
    ENDIF
    DO M = 1, NWM
       J2 = (IPL(M)-1)/NZ + 1 ; I2 = IPL(M) - (J2-1)*NZ
       QW2(M) = X1(M) * ( -(PYY(J2,I2) + PZZ(J2,I2)) ) + ADD(IPAD(IWM(M))+1, I2)/BPAD
       IF (ICORR /= 0) THEN
          EX2 = CMPLX(X2RE, X2IM, KIND=DP) * EXP( (0.D0,2.D0)*(WK*SIN(THETA*PI/180.D0)*YREL(M) - OMEGA*TT) )
          X2T = 2.D0*R*R1*DBLE(EX2) + R*R*DBLE( (0.D0,-2.D0)*OMEGA*EX2 )
          QW2(M) = QW2(M) - X2T
       ENDIF
    ENDDO
    Q2 = -QQ(:,3) + MATMUL(WFS, QW2)

!   自由水面水平導數 (FS 元素順序：i 沿 x，j 沿 y，編號 (i-1)*NYF+j)
    DO I2 = 1, NXF
       DO J2 = 1, NYF
          P(I2,J2) = SS((I2-1)*NYF+J2,1)
          E(I2,J2) = SS((I2-1)*NYF+J2,2)
       ENDDO
    ENDDO
    CALL D1DIF(P, NXF, NYF, DX, 1, PX) ; CALL D1DIF(P, NXF, NYF, DX, 2, PY)
    CALL D1DIF(E, NXF, NYF, DX, 1, EX) ; CALL D1DIF(E, NXF, NYF, DX, 2, EY)
    CALL D2DIF(P, NXF, NYF, DX, 1, PXX); CALL D2DIF(P, NXF, NYF, DX, 2, PYY2)

    DO I2 = 1, NXF
       DO J2 = 1, NYF
          M = (I2-1)*NYF + J2
          DS(M,1) = P1T(M)
          DS(M,2) = Q1(M) - NU(M)*SS(M,2)
          DS(M,3) = -GRAV*SS(M,4) - 0.5D0*(PX(I2,J2)**2 + PY(I2,J2)**2 + Q1(M)**2) &
                    - SS(M,2)*Q1T(M) - NU(M)*SS(M,3)
          DS(M,4) = Q2(M) - ( EX(I2,J2)*PX(I2,J2) + EY(I2,J2)*PY(I2,J2) &
                    + E(I2,J2)*(PXX(I2,J2)+PYY2(I2,J2)) ) - NU(M)*SS(M,4)
       ENDDO
    ENDDO
  END SUBROUTINE RHS2

END PROGRAM SNAKETD2

!=====================================================================================
SUBROUTINE SETDZZ(DZZ)
!  R1：造波板上 phi_zz 的權重。第 K 層形心的 phi_zz 由鄰近 (|M-K|<=2) 各層的 phi 值，
!  加上 phi_z(0) (K<=2) 與 phi_z(-h)=0 (K>=NZ-1) 的條件，以四次多項式最小二乘求得。
!  DZZ(K,1:NZ) 乘 phi 值，DZZ(K,NZ+1) 乘 phi_z(0)
  USE SNAKEPAR
  IMPLICIT NONE
  REAL(DP), INTENT(OUT) :: DZZ(NZ,NZ+1)
  REAL(DP) :: V(NZ+2,5), ZC(NZ), DZ, ATA(5,5), ATB(5,NZ+2), ZZ
  INTEGER  :: K, M, NR, JCOL(NZ+2), NDEG, P, IPV(5), INFO
  DZ = H/NZ
  DO K = 1, NZ
     ZC(K) = -(K-0.5D0)*DZ
  ENDDO
  DZZ = 0.D0
  DO K = 1, NZ
     NR = 0 ; V = 0.D0
     DO M = 1, NZ
        IF (ABS(M-K) <= 2) THEN
           NR = NR+1 ; JCOL(NR) = M
           DO P = 0, 4
              V(NR,P+1) = (ZC(M)-ZC(K))**P
           ENDDO
        ENDIF
     ENDDO
     IF (K <= 2) THEN
        NR = NR+1 ; JCOL(NR) = NZ+1 ; ZZ = 0.D0-ZC(K)
        V(NR,1) = 0.D0
        DO P = 1, 4
           V(NR,P+1) = P*ZZ**(P-1)
        ENDDO
     ENDIF
     IF (K >= NZ-1) THEN
        NR = NR+1 ; JCOL(NR) = 0 ; ZZ = -H-ZC(K)
        V(NR,1) = 0.D0
        DO P = 1, 4
           V(NR,P+1) = P*ZZ**(P-1)
        ENDDO
     ENDIF
     NDEG = MIN(5, NR)
!    正規方程式 (V^T V) c = V^T e_r ，取二次項係數 *2
     ATA = 0.D0 ; ATB = 0.D0
     ATA(1:NDEG,1:NDEG) = MATMUL(TRANSPOSE(V(1:NR,1:NDEG)), V(1:NR,1:NDEG))
     ATB(1:NDEG,1:NR)   = TRANSPOSE(V(1:NR,1:NDEG))
     CALL DGETRF(NDEG, NDEG, ATA, 5, IPV, INFO)
     CALL DGETRS('N', NDEG, NR, ATA, 5, IPV, ATB, 5, INFO)
     DO M = 1, NR
        IF (JCOL(M) >= 1) DZZ(K,JCOL(M)) = DZZ(K,JCOL(M)) + 2.D0*ATB(3,M)
     ENDDO
  ENDDO
END SUBROUTINE SETDZZ

!=====================================================================================
SUBROUTINE D1DIF(F, N1, N2, HH, IAX, G)
!  一階導數：內部二階中央差分，邊界二階單邊差分
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: N1, N2, IAX
  DOUBLE PRECISION, INTENT(IN)  :: F(N1,N2), HH
  DOUBLE PRECISION, INTENT(OUT) :: G(N1,N2)
  INTEGER :: I, J
  IF (IAX == 1) THEN
     DO J = 1, N2
        DO I = 2, N1-1
           G(I,J) = (F(I+1,J)-F(I-1,J))/(2.D0*HH)
        ENDDO
        G(1,J)  = (-3.D0*F(1,J)+4.D0*F(2,J)-F(3,J))/(2.D0*HH)
        G(N1,J) = ( 3.D0*F(N1,J)-4.D0*F(N1-1,J)+F(N1-2,J))/(2.D0*HH)
     ENDDO
  ELSE
     DO I = 1, N1
        DO J = 2, N2-1
           G(I,J) = (F(I,J+1)-F(I,J-1))/(2.D0*HH)
        ENDDO
        G(I,1)  = (-3.D0*F(I,1)+4.D0*F(I,2)-F(I,3))/(2.D0*HH)
        G(I,N2) = ( 3.D0*F(I,N2)-4.D0*F(I,N2-1)+F(I,N2-2))/(2.D0*HH)
     ENDDO
  ENDIF
END SUBROUTINE D1DIF

SUBROUTINE D2DIF(F, N1, N2, HH, IAX, G)
!  二階導數：內部中央差分，邊界二階單邊差分 (需至少 4 點)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: N1, N2, IAX
  DOUBLE PRECISION, INTENT(IN)  :: F(N1,N2), HH
  DOUBLE PRECISION, INTENT(OUT) :: G(N1,N2)
  INTEGER :: I, J
  IF (IAX == 1) THEN
     DO J = 1, N2
        DO I = 2, N1-1
           G(I,J) = (F(I+1,J)-2.D0*F(I,J)+F(I-1,J))/HH**2
        ENDDO
        G(1,J)  = (2.D0*F(1,J)-5.D0*F(2,J)+4.D0*F(3,J)-F(4,J))/HH**2
        G(N1,J) = (2.D0*F(N1,J)-5.D0*F(N1-1,J)+4.D0*F(N1-2,J)-F(N1-3,J))/HH**2
     ENDDO
  ELSE
     DO I = 1, N1
        DO J = 2, N2-1
           G(I,J) = (F(I,J+1)-2.D0*F(I,J)+F(I,J-1))/HH**2
        ENDDO
        G(I,1)  = (2.D0*F(I,1)-5.D0*F(I,2)+4.D0*F(I,3)-F(I,4))/HH**2
        G(I,N2) = (2.D0*F(I,N2)-5.D0*F(I,N2-1)+4.D0*F(I,N2-2)-F(I,N2-3))/HH**2
     ENDDO
  ENDIF
END SUBROUTINE D2DIF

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
