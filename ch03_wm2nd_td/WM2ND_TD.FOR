C------------------------------------------------------------------+
C    PROGRAM WM2ND                                                 |
C    TWO-DIMENSIONAL SECOND-ORDER (STOKES PERTURBATION) PISTON     |
C    WAVEMAKER IN A NUMERICAL TANK, TIME-DOMAIN BIEM,              |
C    CONSTANT ELEMENTS, RANKINE SOURCE  G = LN(1/R)                |
C                                                                  |
C    WRITTEN BY JAW-FANG LEE -- 01/01/88  (NONLINEAR VERSION)      |
C    NONLINEAR TERMS DELETED                   -- 2018/07/27       |
C    LINEAR VERSION REVISED (LinearWM2)        -- 2026/10/14       |
C    SECOND-ORDER VERSION (WM2ND)              -- 2026/10/14       |
C    WM2ND-TD (BOOK 3, CH.3): FLAP  IWM=2, 2ND-ORDER PADDLE MOTION |
C       XI2=RE{X2*EXP(-2I*SIGMA*T)}*R**2, PADDLE FORCING OUTPUT  |
C       dataf12/13, FREE-FORMAT INPUT           -- 2026/11/22      |
C------------------------------------------------------------------+
C  PERTURBATION  PHI = PHI1 + PHI2 , ETA = ETA1 + ETA2 ,           |
C                XI  = XI1  + XI2   (PISTON DISPLACEMENT)          |
C  BOTH ORDERS ARE SOLVED ON THE SAME FIXED DOMAIN WITH THE SAME   |
C  SYSTEM MATRIX [A] (LU-FACTORED ONCE). EACH TIME STEP:           |
C    (1) SOLVE 1ST-ORDER PROBLEM AT T(K+1)                         |
C    (2) FORM 2ND-ORDER FORCING FROM 1ST-ORDER SOLUTION AT T(K+1)  |
C    (3) SOLVE 2ND-ORDER PROBLEM AT T(K+1)  (NO ITERATION)         |
C------------------------------------------------------------------+
C  SIGN CONVENTION OF THIS CODE: U = -GRAD(PHI), N = OUTWARD NORMAL|
C  1ST ORDER                                                       |
C     WAVEMAKER : DPHI1/DN = -NX*XI1_T                             |
C     FREE SURF.: DPHI1/DN = -ETA1_T ,  PHI1_T = G*ETA1            |
C  2ND ORDER                                                       |
C     WAVEMAKER : DPHI2/DN = -NX*( XI2_T + XI1*PHI1_XX )           |
C                 PHI1_XX = -PHI1_ZZ  (ALONG THE WAVEMAKER)        |
C     FREE SURF.: DPHI2/DN = -ETA2_T + ( ETA1*PHI1_X )_X           |
C                 PHI2_T   =  G*ETA2 + PD                          |
C                 PD = 0.5*(PHI1_X**2+ETA1_T**2) + ETA1*ETA1_TT    |
C     BOTTOM, B3: DPHI2/DN = 0                                     |
C  (EQUIVALENT, WITH U=+GRAD(PHI):                                 |
C     ETA2_T - PHI2_Z = -(ETA1*PHI1_X)_X                           |
C     PHI2_T + G*ETA2 = -0.5*|GRAD PHI1|**2 - ETA1*PHI1_TZ         |
C     PHI2_X = XI2_T - XI1*PHI1_XX  AT X=0 )                       |
C  XI1 = -S*R(T)*COS(SIGMA*T), R(T)=RAMP; XI2 = 0 IN THIS VERSION  |
C------------------------------------------------------------------+
C  FILES:  dataf.txt   INPUT                                       |
C          dataf2.txt  LISTING + PROFILES X, ETA1, ETA2 (EVERY NOUT)|
C          dataf7.txt  ERROR CORRECTION TERMS D1, D2               |
C          dataf9.txt  ETA1 AT WAVE GAUGES                         |
C          dataf10.txt ETA2 AT WAVE GAUGES                         |
C          dataf11.txt HARMONIC ANALYSIS ALONG THE FREE SURFACE    |
C                      OVER  TW1 < T <= TW2 :                      |
C                      ETA1 = RE{E1*EXP(I*SIGMA*T)}                |
C                      ETA2 = E20 + RE{E2*EXP(2I*SIGMA*T)}         |
C------------------------------------------------------------------+
C  NT1:領域邊界的結點個數           NT:領域邊界的元素個數          |
C  NF:自由液面邊界的元素個數上限    NS:造波板和輻射邊界元素個數上限|
C  N1:造波板  N2:自由液面  N3:末端(輻射)  N4:底床  元素個數        |
C------------------------------------------------------------------+
      PROGRAM WM2ND
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      PARAMETER(NT1=1701,NT=1700,NF=820,NS=100,NG=20)
      COMMON /IO/ LEC,IMP
      INTEGER B1,B2,B3
      DOUBLE PRECISION KSI,KSID
      DIMENSION X(NT1),Y(NT1),XM(NT),YM(NT)
      DIMENSION G(NT,NT),H(NT,NT),A(NT,NT),IPV(NT)
      DIMENSION B1(NS),B2(NF),B3(NS),KSI(NS),KSID(NS),ENX(NS)
      DIMENSION DSF(NF),RK(NF),RL(NF),XN(0:NF),ZN(0:NS)
C     1ST ORDER
      DIMENSION FI(NT),FID(NT),FK(NT),ET(NF),ETD(NF),FD(NF),D(NF)
      DIMENSION QW1(NS),QK1(NF),PD1(NF)
C     2ND ORDER
      DIMENSION FI2(NT),FID2(NT),FK2(NT),ET2(NF),ETD2(NF),FD2(NF),
     &          D2(NF),QW2(NS),QK2(NF),PD2(NF)
C     ETA1_T HISTORY AND ETA1_TT
      DIMENSION ETDO1(NF),ETDO2(NF),ETT(NF)
C     GAUGES AND HARMONIC ANALYSIS
      DIMENSION XHIST(NG),IHIST(NG),WHIST(NG),EH1(NG),EH2(NG)
      DIMENSION GM(5,5),BS(5),SH1(5,NF),SH2(5,NF)
      DIMENSION FW(NS),SW(5,NS)
      COMMON /PAD/ IWM,X2R,X2I
C
      OPEN(1,FILE='dataf.txt',STATUS='OLD')
      OPEN(2,FILE='dataf2.txt')
      OPEN(7,FILE='dataf7.txt')
      OPEN(9,FILE='dataf9.txt')
      OPEN(10,FILE='dataf10.txt')
      OPEN(11,FILE='dataf11.txt')
      OPEN(12,FILE='dataf12.txt')
      OPEN(13,FILE='dataf13.txt')
      LEC=1
      IMP=2
      PI2=8.D0*DATAN(1.D0)
C----------------------------------------------+
C   1.  INPUT DATA READ-IN  輸入資料讀入       |
C----------------------------------------------+
      CALL INPUT(NT1,NT,NS,NF,NG,N,N1,N2,N3,N4,B1,B2,B3,X,Y,
     &           XM,YM,HD,TT,S,NDT,DT,GVT,NOUT,IRBC,
     &           TRAMP,TW1,TW2,NHIST,XHIST)
      SIGMA=PI2/TT
C----------------------------------------------+
C   2.  GEOMETRY OF WAVEMAKER AND FREE SURFACE |
C       ENX : OUTWARD NORMAL NX OF WAVEMAKER   |
C       DSF : LENGTH OF FREE-SURFACE ELEMENTS  |
C       XN(0:N2): FREE-SURFACE NODES, X INCR.  |
C       ZN(0:N1): WAVEMAKER NODES, Z INCR.     |
C----------------------------------------------+
      DO 5 J=1,N1
        K=B1(J)
        DS=DSQRT((X(K+1)-X(K))**2+(Y(K+1)-Y(K))**2)
        ENX(J)=(Y(K+1)-Y(K))/DS
        IP=N1+1-J
        ZN(IP)=Y(K)
        ZN(IP-1)=Y(K+1)
        FW(J)=1.D0
        IF(IWM.EQ.2) FW(J)=(YM(K)+HD)/HD
    5 CONTINUE
      DFW=0.D0
      IF(IWM.EQ.2) DFW=1.D0/HD
      DO 6 J=1,N2
        K=B2(J)
        DSF(J)=DSQRT((X(K+1)-X(K))**2+(Y(K+1)-Y(K))**2)
        M=N2+1-J
        XN(M)=X(K)
        XN(M-1)=X(K+1)
    6 CONTINUE
      CALL GAUGE(NT,NF,NG,N2,B2,XM,NHIST,XHIST,IHIST,WHIST)
C----------------------------------------------+
C   3.  G AND H MATRICES (ONCE ONLY)           |
C----------------------------------------------+
      CALL FMAT(NT1,NT,X,Y,XM,YM,G,H,N)
C----------------------------------------------+
C   4.  FREE-SURFACE COEFFICIENTS (CONSTANT)   |
C       RK*DPHI + RL*DETA = FD                 |
C----------------------------------------------+
      DO 8 J=1,N2
        RK(J)=-DSF(J)*2.D0/DT
        RL(J)=GVT*DSF(J)
    8 CONTINUE
C----------------------------------------------+
C   5.  SYSTEM MATRIX [A]=[H]-[G'][K]/[S]      |
C       G'=G*2/DT ON FREE SURFACE, LU ONCE     |
C       (SAME MATRIX FOR 1ST AND 2ND ORDER)    |
C----------------------------------------------+
      DO 10 J=1,N
        DO 9 I=1,N
          A(I,J)=H(I,J)
    9   CONTINUE
   10 CONTINUE
      DO 12 J=1,N2
        K=B2(J)
        DO 11 I=1,N
          A(I,K)=A(I,K)-G(I,K)*2.D0/DT*RK(J)/RL(J)
   11   CONTINUE
   12 CONTINUE
      CALL LUDEC(A,N,NT,IPV,IERR)
      IF(IERR.NE.0) THEN
        WRITE(*,*)'**** SINGULAR SYSTEM MATRIX, ROW ',IERR
        STOP
      ENDIF
C----------------------------------------------+
C   6.  INITIAL VALUES  初始值                 |
C----------------------------------------------+
      CALL INITL(NT,NF,FI,FID,FK,ET,ETD,FD,D)
      CALL INITL(NT,NF,FI2,FID2,FK2,ET2,ETD2,FD2,D2)
      DO 14 J=1,N2
        QK1(J)=0.D0
        PD1(J)=0.D0
        ETDO1(J)=0.D0
        ETDO2(J)=0.D0
        DO 13 L=1,5
          SH1(L,J)=0.D0
          SH2(L,J)=0.D0
   13   CONTINUE
   14 CONTINUE
      DO 17 J=1,NS
        DO 17 L=1,5
          SW(L,J)=0.D0
   17 CONTINUE
      DO 16 L=1,5
        DO 15 M=1,5
          GM(L,M)=0.D0
   15   CONTINUE
   16 CONTINUE
      NHARM=0
      WRITE(9,'(A,20F14.4)')'#   TIME  /  X =',(XHIST(I),I=1,NHIST)
      WRITE(10,'(A,20F14.4)')'#   TIME  /  X =',(XHIST(I),I=1,NHIST)
C
      ICOUNT=1
C------------------------------------------------+
C   TIME MARCHING  時間步進                      |
C------------------------------------------------+
      DO 100 IJ=1,NDT
        T=IJ*DT
        IF(MOD(IJ,100).EQ.0 .OR. IJ.EQ.NDT)
     &    WRITE(*,*)IJ,'-TH TIME STEP, T=',T
C--------------------------------------------------+
C  7. PISTON DISPLACEMENT/VELOCITY AT T(K+1)       |
C--------------------------------------------------+
        CALL CALV(NS,PI2,S,TT,TRAMP,T,N1,KSI,KSID,FW,XITOP,UTOP,
     &            XI2T)
C==================================================+
C  8. FIRST-ORDER PROBLEM  一階問題                |
C==================================================+
        DO 20 J=1,N1
          QW1(J)=-ENX(J)*KSID(J)
   20   CONTINUE
        CALL CALRHS(NT,NF,NS,N,N1,N2,B1,B2,G,H,FI,FID,ET,ETD,D,
     &              QW1,QK1,PD1,DSF,RL,FD,FK,DT,GVT)
        CALL LUSOL(A,N,NT,IPV,FK)
        CALL UPDSOL(NT,NF,N,N2,B2,RK,RL,FK,FD,ET,ETD,FI,FID,D,
     &              PD1,GVT,DT)
C       ETA1_TT AT T(K+1): 2ND-ORDER BACKWARD DIFFERENCE OF ETA1_T
        DO 22 J=1,N2
          IF(IJ.EQ.1) THEN
            ETT(J)=(ETD(J)-ETDO1(J))/DT
          ELSE
            ETT(J)=(3.D0*ETD(J)-4.D0*ETDO1(J)+ETDO2(J))/(2.D0*DT)
          ENDIF
          ETDO2(J)=ETDO1(J)
          ETDO1(J)=ETD(J)
   22   CONTINUE
C==================================================+
C  9. SECOND-ORDER PROBLEM  二階問題               |
C==================================================+
        CALL FORCE2(NT,NF,NS,N1,N2,B1,B2,XM,YM,XN,ZN,ENX,
     &              FI,ET,ETD,ETT,XITOP,UTOP,XI2T,FW,DFW,
     &              QW2,QK2,PD2)
        WRITE(13,'(F10.4,200E13.5)')T,(QW2(J),J=1,N1)
        CALL CALRHS(NT,NF,NS,N,N1,N2,B1,B2,G,H,FI2,FID2,ET2,ETD2,D2,
     &              QW2,QK2,PD2,DSF,RL,FD2,FK2,DT,GVT)
        CALL LUSOL(A,N,NT,IPV,FK2)
        CALL UPDSOL(NT,NF,N,N2,B2,RK,RL,FK2,FD2,ET2,ETD2,FI2,FID2,D2,
     &              PD2,GVT,DT)
C--------------------------------------------------+
C 10. OUTPUT                                       |
C--------------------------------------------------+
        IF(NHIST.GT.0) THEN
          DO 30 I=1,NHIST
            K=IHIST(I)
            EH1(I)=(1.D0-WHIST(I))*ET(K) +WHIST(I)*ET(K+1)
            EH2(I)=(1.D0-WHIST(I))*ET2(K)+WHIST(I)*ET2(K+1)
   30     CONTINUE
          WRITE(9,'(F10.4,20E15.6)')T,(EH1(I),I=1,NHIST)
          WRITE(10,'(F10.4,20E15.6)')T,(EH2(I),I=1,NHIST)
        ENDIF
        IF(ICOUNT.EQ.NOUT) THEN
          CALL OUTPUT(NT,NF,IJ,T,N2,B2,XM,D,ET,D2,ET2)
          ICOUNT=1
        ELSE
          ICOUNT=ICOUNT+1
        ENDIF
C--------------------------------------------------+
C 11. HARMONIC ANALYSIS (LEAST SQUARES) TW1<T<=TW2 |
C     BASIS: 1, COS(WT), SIN(WT), COS(2WT), SIN(2WT)|
C--------------------------------------------------+
        IF(T.GT.TW1+1.D-9 .AND. T.LE.TW2+1.D-9) THEN
          NHARM=NHARM+1
          BS(1)=1.D0
          BS(2)=DCOS(SIGMA*T)
          BS(3)=DSIN(SIGMA*T)
          BS(4)=DCOS(2.D0*SIGMA*T)
          BS(5)=DSIN(2.D0*SIGMA*T)
          DO 42 L=1,5
            DO 40 M=1,5
              GM(L,M)=GM(L,M)+BS(L)*BS(M)
   40       CONTINUE
            DO 41 J=1,N2
              SH1(L,J)=SH1(L,J)+BS(L)*ET(J)
              SH2(L,J)=SH2(L,J)+BS(L)*ET2(J)
   41       CONTINUE
            DO 43 J=1,N1
              SW(L,J)=SW(L,J)+BS(L)*QW2(J)
   43       CONTINUE
   42     CONTINUE
        ENDIF
  100 CONTINUE
C
      IF(NHARM.GE.5) THEN
        CALL HARM(NF,N2,NT,B2,XM,GM,SH1,SH2,NHARM,TW1,TW2)
        CALL HARMW(NS,N1,NT,B1,YM,SW,NHARM,TW1,TW2,TT,DT)
      ELSE
        WRITE(*,*)'NO HARMONIC ANALYSIS: WINDOW TW1-TW2 TOO SHORT'
      ENDIF
      WRITE(*,*)'---   END OF EXECUTION   ---'
      STOP
      END
C
C-SUB FORCE2********************************************************+
C   SECOND-ORDER FORCING FROM THE FIRST-ORDER SOLUTION AT T(K+1)    |
C   FREE SURFACE (ELEMENTS ORDERED BY INCREASING X, INDEX M):       |
C     PHI1_X AT NODES : CENTRAL DIFFERENCES OF PHI1 AT MID-POINTS;  |
C                       X=0 : PHI1_X = -XI1_T ,  X=L : PHI1_X = 0   |
C     QK2 = (ETA1*PHI1_X)_X  (CONSERVATIVE DIFFERENCE OVER ELEMENT) |
C     PD2 = 0.5*(PHI1_X**2 + ETA1_T**2) + ETA1*ETA1_TT              |
C   WAVEMAKER (ELEMENTS ORDERED BY INCREASING Z, INDEX P):          |
C     PHI1_Z AT NODES : DIFFERENCES OF PHI1; BOTTOM PHI1_Z=0,       |
C                       TOP (Z=0) PHI1_Z = -ETA1_T(X=0)             |
C     PHI1_XX = -PHI1_ZZ                                            |
C     QW2 = -NX*(XI2_T + XI1*PHI1_XX)                               |
C*******************************************************************+
      SUBROUTINE FORCE2(NT,NF,NS,N1,N2,B1,B2,XM,YM,XN,ZN,ENX,
     &                  FI,ET,ETD,ETT,XI1,XI1T,XI2T,FW,DFW,QW2,QK2,PD2)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      PARAMETER(NFW=1000)
      INTEGER B1,B2
      DIMENSION B1(NS),B2(NF),XM(NT),YM(NT),XN(0:NF),ZN(0:NS),
     &          ENX(NS),FI(NT),ET(NF),ETD(NF),ETT(NF),
     &          QW2(NS),QK2(NF),PD2(NF),FW(NS)
      DIMENSION XC(NFW),PC(NFW),EC(NFW),PXN(0:NFW),ENN(0:NFW),
     &          FLX(0:NFW),ZC(NFW),QC(NFW),PZN(0:NFW)
C
C---- FREE SURFACE, X INCREASING
      DO 10 M=1,N2
        J=N2+1-M
        XC(M)=XM(B2(J))
        PC(M)=FI(B2(J))
        EC(M)=ET(J)
   10 CONTINUE
      PXN(0)=-XI1T
      PXN(N2)=0.D0
      DO 20 M=1,N2-1
        PXN(M)=(PC(M+1)-PC(M))/(XC(M+1)-XC(M))
        W=(XN(M)-XC(M))/(XC(M+1)-XC(M))
        ENN(M)=(1.D0-W)*EC(M)+W*EC(M+1)
   20 CONTINUE
C     LINEAR EXTRAPOLATION OF ETA1 TO THE TWO END NODES
      ENN(0)=EC(1)+(EC(2)-EC(1))*(XN(0)-XC(1))/(XC(2)-XC(1))
      ENN(N2)=EC(N2)+(EC(N2)-EC(N2-1))*(XN(N2)-XC(N2))
     &        /(XC(N2)-XC(N2-1))
      DO 30 M=0,N2
        FLX(M)=ENN(M)*PXN(M)
   30 CONTINUE
      DO 40 M=1,N2
        J=N2+1-M
        QK2(J)=(FLX(M)-FLX(M-1))/(XN(M)-XN(M-1))
        W=(XC(M)-XN(M-1))/(XN(M)-XN(M-1))
        PXM=(1.D0-W)*PXN(M-1)+W*PXN(M)
        PD2(J)=0.5D0*(PXM**2+ETD(J)**2)+ET(J)*ETT(J)
   40 CONTINUE
C
C---- ETA1_T AT X=0 (EXTRAPOLATED) -> PHI1_Z AT THE TOP OF WAVEMAKER
      E1=ETD(N2)
      E2=ETD(N2-1)
      ETD0=E1+(E1-E2)*(XN(0)-XC(1))/(XC(2)-XC(1))
C
C---- WAVEMAKER, Z INCREASING
      DO 50 IP=1,N1
        J=N1+1-IP
        ZC(IP)=YM(B1(J))
        QC(IP)=FI(B1(J))
   50 CONTINUE
      PZN(0)=0.D0
      PZN(N1)=-ETD0
      DO 60 IP=1,N1-1
        PZN(IP)=(QC(IP+1)-QC(IP))/(ZC(IP+1)-ZC(IP))
   60 CONTINUE
      DO 70 IP=1,N1
        J=N1+1-IP
        PZZ=(PZN(IP)-PZN(IP-1))/(ZN(IP)-ZN(IP-1))
        PXX=-PZZ
        PZ=0.5D0*(PZN(IP)+PZN(IP-1))
        QW2(J)=-ENX(J)*(XI2T*FW(J)+XI1*FW(J)*PXX-XI1*DFW*PZ)
   70 CONTINUE
      RETURN
      END
C
C-SUB HARM**********************************************************+
C   LEAST-SQUARES HARMONIC ANALYSIS OVER THE WINDOW, dataf11.txt    |
C   ETA1 = RE{E1*EXP(I*W*T)}, ETA2 = E20 + RE{E2*EXP(2I*W*T)}       |
C   COS/SIN COEFFICIENTS (C,S):  E = C - I*S                        |
C*******************************************************************+
      SUBROUTINE HARM(NF,N2,NT,B2,XM,GM,SH1,SH2,NHARM,TW1,TW2)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      INTEGER B2
      DIMENSION B2(NF),XM(NT),GM(5,5),SH1(5,NF),SH2(5,NF)
      DIMENSION C1(5),C2(5),IPV(5)
      CALL LUDEC(GM,5,5,IPV,IERR)
      WRITE(11,'(A,2F10.3,A,I6)')'# HARMONIC ANALYSIS  TW1,TW2 =',
     &      TW1,TW2,'   SAMPLES =',NHARM
      WRITE(11,'(A)')'#      X        RE(E1)        IM(E1)'//
     &  '         |E1|        RE(E2)        IM(E2)         |E2|'//
     &  '     MEAN ETA2'
      DO 20 M=1,N2
        J=N2+1-M
        DO 10 L=1,5
          C1(L)=SH1(L,J)
          C2(L)=SH2(L,J)
   10   CONTINUE
        CALL LUSOL(GM,5,5,IPV,C1)
        CALL LUSOL(GM,5,5,IPV,C2)
        WRITE(11,'(F9.4,7E14.6)')XM(B2(J)),C1(2),-C1(3),
     &      DSQRT(C1(2)**2+C1(3)**2),C2(4),-C2(5),
     &      DSQRT(C2(4)**2+C2(5)**2),C2(1)
   20 CONTINUE
      RETURN
      END
C
C-SUB CALV**********************************************************+
C    PISTON WAVEMAKER, FIRST ORDER, WITH RAMP FUNCTION R(T)         |
C    XI1 = -S*R(T)*COS(SIGMA*T) ,  KSID = D(XI1)/DT  (CONSISTENT)   |
C    R = 0.5*(1-COS(PI*T/TR)) FOR T<TR,  R=1 FOR T>=TR              |
C    TR = TRAMP*TT  (TRAMP IN WAVE PERIODS; TRAMP=0 : NO RAMP)      |
C    SIGMA:角頻率  S:造波板位移振幅 (衝程 STROKE = 2S)              |
C*******************************************************************+
      SUBROUTINE CALV(NS,PI2,S,TT,TRAMP,T,N1,KSI,KSID,FW,XITOP,UTOP,
     &                XI2T)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      DOUBLE PRECISION KSI,KSID
      DIMENSION KSI(NS),KSID(NS),FW(NS)
      COMMON /PAD/ IWM,X2R,X2I
      SIGMA=PI2/TT
      TR=TRAMP*TT
      IF(TR.GT.0.D0 .AND. T.LT.TR) THEN
        R =0.5D0*(1.D0-DCOS(0.5D0*PI2*T/TR))
        RD=0.25D0*PI2/TR*DSIN(0.5D0*PI2*T/TR)
      ELSE
        R =1.D0
        RD=0.D0
      ENDIF
      S0=-S*R*DCOS(SIGMA*T)
      U0=-S*(RD*DCOS(SIGMA*T)-R*SIGMA*DSIN(SIGMA*T))
      DO 10 I=1,N1
        KSI(I)=S0*FW(I)
        KSID(I)=U0*FW(I)
   10 CONTINUE
      XITOP=S0
      UTOP=U0
C     2ND-ORDER PADDLE VELOCITY AT Z=0: XI2=R**2*RE{X2*EXP(-2I*SIGMA*T)}
      C2=DCOS(2.D0*SIGMA*T)
      S2=DSIN(2.D0*SIGMA*T)
      XI2T=2.D0*R*RD*(X2R*C2+X2I*S2)
     &    +R*R*2.D0*SIGMA*(-X2R*S2+X2I*C2)
      RETURN
      END
C
C-SUB CALRHS********************************************************+
C   RIGHT-HAND SIDE OF  [A]{DPHI} = {B}  (USED FOR BOTH ORDERS)     |
C   B = - H*PHI(K)                                  (OLD PHI)       |
C       + G_B1*QW                                   (WAVEMAKER FLUX)|
C       + G_B2*(ETD(K) + QK - 2/DT*FD/RL)           (FREE SURFACE)  |
C   FD = (-PHI_T(K) - G*ETA(K) - D/DT - PD)*DS                      |
C   1ST ORDER: QW=-NX*XI1_T, QK=PD=0;  2ND ORDER: FROM FORCE2       |
C*******************************************************************+
      SUBROUTINE CALRHS(NT,NF,NS,N,N1,N2,B1,B2,G,H,FI,FID,ET,ETD,D,
     &                  QW,QK,PD,DSF,RL,FD,FK,DT,GVT)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      INTEGER B1,B2
      DIMENSION B1(NS),B2(NF),G(NT,NT),H(NT,NT),FI(NT),FID(NT),
     &          ET(NF),ETD(NF),D(NF),QW(NS),QK(NF),PD(NF),DSF(NF),
     &          RL(NF),FD(NF),FK(NT)
C
      DO 5 J=1,N2
        FD(J)=(-FID(B2(J))-GVT*ET(J)-D(J)/DT-PD(J))*DSF(J)
    5 CONTINUE
C
      DO 10 I=1,N
        FK(I)=0.D0
   10 CONTINUE
      DO 20 J=1,N
        IF(FI(J).NE.0.D0) THEN
          DO 15 I=1,N
            FK(I)=FK(I)-H(I,J)*FI(J)
   15     CONTINUE
        ENDIF
   20 CONTINUE
      DO 30 J=1,N1
        Q=QW(J)
        K=B1(J)
        DO 25 I=1,N
          FK(I)=FK(I)+G(I,K)*Q
   25   CONTINUE
   30 CONTINUE
      DO 40 J=1,N2
        Q=ETD(J)+QK(J)-2.D0/DT*FD(J)/RL(J)
        K=B2(J)
        DO 35 I=1,N
          FK(I)=FK(I)+G(I,K)*Q
   35   CONTINUE
   40 CONTINUE
      RETURN
      END
C
C-SUB UPDSOL********************************************************+
C   DETA = (FD - RK*DPHI)/RL                                        |
C   ETD(K+1) = -ETD(K) + 2*DETA/DT ,  ET(K+1) = ET(K) + DETA        |
C   FI (K+1) =  FI(K)  + DPHI,        FID(K+1)= -FID(K)+2*DPHI/DT   |
C   D  (K+1) =  D(K) + DT*(-FID(K+1) + G*ET(K+1) + PD)  修正項      |
C*******************************************************************+
      SUBROUTINE UPDSOL(NT,NF,N,N2,B2,RK,RL,FK,FD,ET,ETD,FI,FID,D,
     &                  PD,GVT,DT)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      INTEGER B2
      DIMENSION B2(NF),RK(NF),RL(NF),FK(NT),FD(NF),ET(NF),ETD(NF),
     &          FI(NT),FID(NT),D(NF),PD(NF)
      DO 10 I=1,N2
        ZET=(FD(I)-RK(I)*FK(B2(I)))/RL(I)
        ETD(I)=-ETD(I)+2.D0*ZET/DT
        ET(I)=ET(I)+ZET
   10 CONTINUE
      DO 20 I=1,N
        FI(I)=FI(I)+FK(I)
        FID(I)=-FID(I)+2.D0*FK(I)/DT
   20 CONTINUE
      DO 30 I=1,N2
        D(I)=D(I)+DT*(-FID(B2(I))+GVT*ET(I)+PD(I))
   30 CONTINUE
      RETURN
      END
C
C-SUB OUTPUT********************************************************+
C   PROFILES (X INCREASING): X, ETA1, ETA2 TO dataf2.txt            |
C                            X, D1, D2     TO dataf7.txt            |
C*******************************************************************+
      SUBROUTINE OUTPUT(NT,NF,IJ,T,N2,B2,XM,D,ET,D2,ET2)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /IO/ LEC,IMP
      INTEGER B2
      DIMENSION B2(NF),XM(NT),D(NF),ET(NF),D2(NF),ET2(NF)
      WRITE(IMP,100)IJ,T
      WRITE(7,100)IJ,T
      DO 10 J=1,N2
        I=N2-J+1
        WRITE(7,200)  XM(B2(I)),D(I),D2(I)
        WRITE(IMP,200)XM(B2(I)),ET(I),ET2(I)
   10 CONTINUE
  100 FORMAT(//I6,' -TH TIME STEP', ' TIME= ',F10.4,' SEC'//)
  200 FORMAT(3(4X,E15.7))
      RETURN
      END
C-SUB INPUT*********************************************************+
C   (1)讀入基本參數:各邊界元素數目                                  |
C   (2)讀入輻射邊界條件代號 IRBC (目前一律視為全反射直立壁)         |
C   (3)讀入B1,B2,B3邊界元素編號                                     |
C   (4)讀入元素節點座標,計算元素中點座標                            |
C   (5)讀入造波參數:水深HD,週期TT,振幅S,重力加速度GVT               |
C   (6)讀入時間步總數NDT,時間間隔DT,輸出間隔NOUT                    |
C      讀入RAMP週期數TRAMP, 調和分析時間窗TW1,TW2                  |
C   (7)(選用) 波高計個數NHIST及其X座標XHIST                         |
C*******************************************************************+
      SUBROUTINE INPUT(NT1,NT,NS,NF,NG,N,N1,N2,N3,N4,B1,B2,B3,
     &   X,Y,XM,YM,HD,TT,S,NDT,DT,GVT,NOUT,IRBC,TRAMP,TW1,TW2,
     &   NHIST,XHIST)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /IO/ LEC,IMP
      COMMON /PAD/ IWM,X2R,X2I
      INTEGER B1,B2,B3
      DIMENSION X(NT1),Y(NT1),XM(NT),YM(NT)
      DIMENSION B1(NS),B2(NF),B3(NS),XHIST(NG)
C
      WRITE(IMP,100)
  100 FORMAT(80('*'))
      READ(LEC,200)N,N1,N2,N3,N4
  200 FORMAT(5I5)
      WRITE(*,*)'N,N1,N2,N3,N4=',N,N1,N2,N3,N4
      WRITE(IMP,300) N,N1,N2,N3,N4
  300 FORMAT(/2X,'N,N1,N2,N3,N4'/2X,5I5)
      IF(N.GT.NT .OR. N1.GT.NS .OR. N2.GT.NF .OR. N3.GT.NS) THEN
        WRITE(*,*)'**** ARRAY SIZE EXCEEDED: CHECK NT,NS,NF'
        STOP
      ENDIF
      IF(N1+N2+N3+N4 .NE. N) THEN
        WRITE(*,*)'**** WARNING: N1+N2+N3+N4 .NE. N'
      ENDIF
C
      READ(LEC,200)IRBC
      WRITE(IMP,'(2X,A,I5)')'IRBC=',IRBC
      IF(IRBC.EQ.1) THEN
        WRITE(*,*)'IRBC=1: RADIATION BC NOT YET IMPLEMENTED,'
        WRITE(*,*)'        B3 IS TREATED AS A REFLECTING WALL'
      ENDIF
C
      READ(LEC,400)(B1(I),I=1,N1)
      READ(LEC,400)(B2(I),I=1,N2)
      WRITE(IMP,'(2X,A)')'B1 (WAVEMAKER)'
      WRITE(IMP,400)(B1(I),I=1,N1)
      WRITE(IMP,'(2X,A)')'B2 (FREE SURFACE)'
      WRITE(IMP,400)(B2(I),I=1,N2)
      IF(IRBC .EQ. 1) THEN
        READ(LEC,400)(B3(I),I=1,N3)
        WRITE(IMP,'(2X,A)')'B3 (RADIATION)'
        WRITE(IMP,400)(B3(I),I=1,N3)
      ENDIF
  400 FORMAT(10I5)
C
      WRITE(IMP,500)
  500 FORMAT(//2X,'COORDINATES OF THE EXTREME POINTS OF THE ',
     &      'BOUNDARY ELEMENTS',//4X,'POINT',10X,'X',18X,'Y')
      DO 10 I=1,N
        READ(LEC,*)X(I),Y(I)
        WRITE(IMP,700) I, X(I), Y(I)
   10 CONTINUE
  600 FORMAT(2F10.4)
  700 FORMAT(5X,I4,2(5X,E14.7))
      X(N+1)=X(1)
      Y(N+1)=Y(1)
      DO 20 I=1,N
        XM(I)=(X(I)+X(I+1))/2.D0
        YM(I)=(Y(I)+Y(I+1))/2.D0
   20 CONTINUE
C
      READ(LEC,*)HD,TT,S,GVT
      WRITE(IMP,'(/2X,A)')'HD, TT, S, GVT'
      WRITE(IMP,900)HD,TT,S,GVT
  900 FORMAT(4F10.4)
      READ(LEC,*)NDT,DT,NOUT
      WRITE(IMP,'(2X,A)')'NDT, DT, NOUT'
      WRITE(IMP,910)NDT,DT,NOUT
  910 FORMAT(I6,F10.5,I5)
C     RAMP DURATION (IN WAVE PERIODS) AND HARMONIC-ANALYSIS WINDOW
      READ(LEC,*)TRAMP,TW1,TW2
      WRITE(IMP,'(2X,A)')'TRAMP(PERIODS), TW1, TW2 (SEC)'
      WRITE(IMP,'(3F10.4)')TRAMP,TW1,TW2
C
C     OPTIONAL WAVE GAUGES (MAY BE ABSENT IN OLD INPUT FILES)
      NHIST=0
      READ(LEC,*,END=50,ERR=50)NHIST
      IF(NHIST.GT.NG) NHIST=NG
      IF(NHIST.GT.0) READ(LEC,*)(XHIST(I),I=1,NHIST)
   50 CONTINUE
      IWM=1
      X2R=0.D0
      X2I=0.D0
      READ(LEC,*,END=55,ERR=55)IWM,X2R,X2I
   55 CONTINUE
      WRITE(*,'(A,I2,A,2E14.6)')' IWM=',IWM,'  X2=',X2R,X2I
      WRITE(IMP,'(2X,A,I3)')'NUMBER OF WAVE GAUGES =',NHIST
      IF(NHIST.GT.0) WRITE(IMP,'(2X,10F10.4)')(XHIST(I),I=1,NHIST)
      RETURN
      END
C
C-SUB GAUGE*********************************************************+
C   LOCATE EACH GAUGE BETWEEN TWO FREE-SURFACE ELEMENT MIDPOINTS     |
C   ETA(XG) = (1-W)*ET(K) + W*ET(K+1)                               |
C*******************************************************************+
      SUBROUTINE GAUGE(NT,NF,NG,N2,B2,XM,NHIST,XHIST,IHIST,WHIST)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      INTEGER B2
      DIMENSION B2(NF),XM(NT),XHIST(NG),IHIST(NG),WHIST(NG)
      DO 20 I=1,NHIST
        XG=XHIST(I)
        IHIST(I)=1
        WHIST(I)=0.D0
        DMIN=1.D30
        DO 10 K=1,N2-1
          XA=XM(B2(K))
          XB=XM(B2(K+1))
          IF((XA-XG)*(XB-XG).LE.0.D0) THEN
            IHIST(I)=K
            WHIST(I)=(XG-XA)/(XB-XA)
            GOTO 20
          ENDIF
          IF(DABS(XA-XG).LT.DMIN) THEN
            DMIN=DABS(XA-XG)
            IHIST(I)=K
          ENDIF
   10   CONTINUE
   20 CONTINUE
      RETURN
      END
C
C-SUB INITL*********************************************************+
C  初始值: FI 速度勢, FID 速度勢時間微分, ET 水位, ETD 水位時間微分 |
C          D 修正項                                                 |
C*******************************************************************+
      SUBROUTINE INITL(NT,NF,FI,FID,FK,ET,ETD,FD,D)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      DIMENSION FI(NT),FID(NT),FK(NT)
      DIMENSION ET(NF),ETD(NF),FD(NF),D(NF)
      DO 10 I=1,NT
        FI(I)=0.D0
        FID(I)=0.D0
        FK(I)=0.D0
   10 CONTINUE
      DO 20 I=1,NF
        ET(I)=0.D0
        ETD(I)=0.D0
        FD(I)=0.D0
        D(I)=0.D0
   20 CONTINUE
      RETURN
      END
C
C-SUB FMAT**********************************************************+
C   COMPUTE G AND H MATRICES  計算G和H矩陣                          |
C   H(I,I)=PI (SMOOTH POINT, MID-POINT COLLOCATION)                 |
C   CHECK: SUM OF EACH ROW OF H MUST BE ZERO (PHI=CONST SOLUTION)   |
C*******************************************************************+
      SUBROUTINE FMAT(NT1,NT,X,Y,XM,YM,G,H,N)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /IO/ LEC,IMP
      DIMENSION X(NT1),Y(NT1),XM(NT),YM(NT),G(NT,NT),H(NT,NT)
      PI=4.D0*DATAN(1.D0)
      DO 30 I=1,N
      DO 29 J=1,N
        IF(I.NE.J) THEN
          CALL INTE(XM(I),YM(I),X(J),Y(J),X(J+1),Y(J+1),H(I,J),
     &              G(I,J))
        ELSE
          CALL INLO(X(J),Y(J),X(J+1),Y(J+1),G(I,J))
          H(I,J)=PI
        ENDIF
   29 CONTINUE
   30 CONTINUE
C
      ERRMAX=0.D0
      DO 50 I=1,N
        SUM=0.D0
        DO 40 J=1,N
          SUM=SUM+H(I,J)
   40   CONTINUE
        ERRMAX=DMAX1(ERRMAX,DABS(SUM))
   50 CONTINUE
      WRITE(*,'(A,E12.4)')' MAX |ROW SUM OF H| =',ERRMAX
      WRITE(IMP,'(/A,E12.4)')' MAX |ROW SUM OF H| =',ERRMAX
      IF(ERRMAX.GT.1.D0) THEN
        WRITE(*,*)'**** NODES ARE PROBABLY ORDERED CLOCKWISE !'
        WRITE(IMP,*)'**** NODES ARE PROBABLY ORDERED CLOCKWISE !'
      ENDIF
      RETURN
      END
C
C-SUB INTE**********************************************************+
C   OFF-DIAGONAL H AND G BY 4-POINT GAUSS QUADRATURE                |
C   G = INT LN(1/R) DS ,   H = INT D/DN LN(1/R) DS = -INT DIST/R**2 |
C   DIST: SIGNED DISTANCE FROM COLLOCATION POINT TO ELEMENT LINE    |
C   ELEMENT IS SUBDIVIDED WHEN THE POINT IS CLOSE TO IT             |
C*******************************************************************+
      SUBROUTINE INTE(XP,YP,X1,Y1,X2,Y2,H,G)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      DIMENSION GI(4),OME(4)
      DATA GI /0.861136311594052575D0,-0.861136311594052575D0,
     &         0.339981043584856265D0,-0.339981043584856265D0/
      DATA OME/0.347854845137453857D0, 0.347854845137453857D0,
     &         0.652145154862546143D0, 0.652145154862546143D0/
      EL=DSQRT((X2-X1)**2+(Y2-Y1)**2)
C     SIGNED DISTANCE (POSITIVE WHEN POINT LIES ON THE LEFT SIDE)
      SIG=(X1-XP)*(Y2-YP)-(X2-XP)*(Y1-YP)
      DIST=SIG/EL
C     MINIMUM DISTANCE FROM POINT TO THE SEGMENT
      TX=(X2-X1)/EL
      TY=(Y2-Y1)/EL
      SP=(XP-X1)*TX+(YP-Y1)*TY
      SP=DMAX1(0.D0,DMIN1(EL,SP))
      DMIN=DSQRT((X1+SP*TX-XP)**2+(Y1+SP*TY-YP)**2)
      NSUB=1
      IF(DMIN.LT.EL) NSUB=MIN(32,INT(2.D0*EL/DMIN)+1)
C
      G=0.D0
      H=0.D0
      DO 50 M=1,NSUB
        XA=X1+(X2-X1)*(M-1)/DBLE(NSUB)
        YA=Y1+(Y2-Y1)*(M-1)/DBLE(NSUB)
        XB=X1+(X2-X1)*M/DBLE(NSUB)
        YB=Y1+(Y2-Y1)*M/DBLE(NSUB)
        AX=(XB-XA)/2.D0
        BX=(XB+XA)/2.D0
        AY=(YB-YA)/2.D0
        BY=(YB+YA)/2.D0
        AJ=DSQRT(AX**2+AY**2)
        DO 40 I=1,4
          XCO=AX*GI(I)+BX
          YCO=AY*GI(I)+BY
          RA2=(XP-XCO)**2+(YP-YCO)**2
          G=G-0.5D0*DLOG(RA2)*OME(I)*AJ
          H=H-DIST*OME(I)*AJ/RA2
   40   CONTINUE
   50 CONTINUE
      RETURN
      END
C
C-SUB INLO**********************************************************+
C   DIAGONAL ELEMENTS OF G (ANALYTICAL)  G矩陣的對角線元素          |
C   INT_{-L/2}^{L/2} LN(1/|S|) DS = L*(LN(2/L)+1)                    |
C*******************************************************************+
      SUBROUTINE INLO(X1,Y1,X2,Y2,G)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      SR=0.5D0*DSQRT((X2-X1)**2+(Y2-Y1)**2)
      G=2.D0*SR*(DLOG(1.D0/SR)+1.D0)
      RETURN
      END
C
C-SUB LUDEC*********************************************************+
C   GAUSS ELIMINATION WITH PARTIAL PIVOTING, STORED AS LU FACTORS   |
C   (DOUBLE PRECISION). A IS OVERWRITTEN BY L AND U, IPV = PIVOTS.  |
C   DONE ONCE; THEN LUSOL SOLVES FOR EACH NEW RIGHT-HAND SIDE.      |
C   IERR=0 : O.K.;  IERR=K : ZERO PIVOT IN COLUMN K                 |
C*******************************************************************+
      SUBROUTINE LUDEC(A,N,NX,IPV,IERR)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      DIMENSION A(NX,NX),IPV(NX)
      IERR=0
      DO 100 K=1,N
C       FIND PIVOT
        P=0.D0
        IP=K
        DO 10 I=K,N
          IF(DABS(A(I,K)).GT.P) THEN
            P=DABS(A(I,K))
            IP=I
          ENDIF
   10   CONTINUE
        IPV(K)=IP
        IF(P.EQ.0.D0) THEN
          IERR=K
          RETURN
        ENDIF
C       INTERCHANGE ROWS K AND IP
        IF(IP.NE.K) THEN
          DO 20 J=1,N
            C=A(K,J)
            A(K,J)=A(IP,J)
            A(IP,J)=C
   20     CONTINUE
        ENDIF
C       ELIMINATION (COLUMN-ORIENTED FOR SPEED)
        DO 30 I=K+1,N
          A(I,K)=A(I,K)/A(K,K)
   30   CONTINUE
        DO 50 J=K+1,N
          C=A(K,J)
          IF(C.NE.0.D0) THEN
            DO 40 I=K+1,N
              A(I,J)=A(I,J)-A(I,K)*C
   40       CONTINUE
          ENDIF
   50   CONTINUE
  100 CONTINUE
      RETURN
      END
C
C-SUB LUSOL*********************************************************+
C   SOLVE A*X=B USING THE LU FACTORS FROM LUDEC. B IS REPLACED BY X |
C*******************************************************************+
      SUBROUTINE LUSOL(A,N,NX,IPV,B)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      DIMENSION A(NX,NX),IPV(NX),B(NX)
C     ROW INTERCHANGES AND FORWARD SUBSTITUTION (L HAS UNIT DIAGONAL)
      DO 20 K=1,N
        IP=IPV(K)
        IF(IP.NE.K) THEN
          C=B(K)
          B(K)=B(IP)
          B(IP)=C
        ENDIF
   20 CONTINUE
      DO 40 J=1,N-1
        C=B(J)
        IF(C.NE.0.D0) THEN
          DO 30 I=J+1,N
            B(I)=B(I)-A(I,J)*C
   30     CONTINUE
        ENDIF
   40 CONTINUE
C     BACK SUBSTITUTION
      DO 60 J=N,1,-1
        B(J)=B(J)/A(J,J)
        C=B(J)
        DO 50 I=1,J-1
          B(I)=B(I)-A(I,J)*C
   50   CONTINUE
   60 CONTINUE
      RETURN
      END
C
C-SUB HARMW*********************************************************+
C   HARMONIC ANALYSIS OF THE 2ND-ORDER PADDLE FORCING QW2=DPHI2/DN  |
C   (= HORIZONTAL VELOCITY U2 ON THE PADDLE), dataf12.txt:          |
C   Z, MEAN, RE(W2), IM(W2), |W2| ; QW2 = MEAN + RE{W2*EXP(-2IWT)}  |
C*******************************************************************+
      SUBROUTINE HARMW(NS,N1,NT,B1,YM,SW,NHARM,TW1,TW2,TT,DT)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      INTEGER B1
      DIMENSION B1(NS),YM(NT),SW(5,NS)
      WRITE(12,'(A,2F10.3,I7)')'# PADDLE FORCING TW1,TW2,NS=',TW1,TW2,
     &   NHARM
      WRITE(12,'(A)')'#   Z   MEAN   RE(W2)   IM(W2)   ABS(W2)'
      FN=DBLE(NHARM)
      DO 10 J=N1,1,-1
        A0=SW(1,J)/FN
        A2=2.D0*SW(4,J)/FN
        B2=2.D0*SW(5,J)/FN
        WRITE(12,'(F10.5,4E15.6)')YM(B1(J)),A0,A2,B2,DSQRT(A2*A2+B2*B2)
   10 CONTINUE
      RETURN
      END
