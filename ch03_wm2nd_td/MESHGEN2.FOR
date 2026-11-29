C------------------------------------------------------------------+
C    PROGRAM MESHGEN2                                              |
C    GENERATE INPUT FILE dataf.txt FOR WM2ND                       |
C    RECTANGULAR TANK 0<X<XL, -HD<Y<0, PISTON AT X=0,              |
C    REFLECTING WALL AT X=XL.  NODES ORDERED COUNTER-CLOCKWISE:    |
C      BOTTOM       (X: 0 -> XL)                                   |
C      END WALL     (Y: -HD -> 0)                                  |
C      FREE SURFACE (X: XL -> 0)                                   |
C      WAVEMAKER    (Y: 0 -> -HD)                                  |
C                                                                  |
C    GRADED MESH NEAR THE WAVEMAKER (OPTIONAL, RG > 1):            |
C      BOTTOM AND FREE-SURFACE ELEMENTS START WITH SIZE DY AT X=0  |
C      AND GROW BY THE RATIO RG UNTIL THEY REACH DX = XL/NX; THE   |
C      REST OF THE TANK IS UNIFORM. THE CORNER ELEMENTS ON BOTH    |
C      SIDES THEN HAVE EQUAL SIZE, WHICH AVOIDS SPURIOUS ERRORS IN |
C      THE 2ND-ORDER WAVEMAKER FORCING (PHI1_ZZ NEAR THE CORNERS). |
C      THE NUMBER OF HORIZONTAL ELEMENTS BECOMES SLIGHTLY > NX.    |
C                                                                  |
C    INPUT  mesh.in (FREE FORMAT):                                 |
C      XL  HD  NX  NV  [RG]   (RG OMITTED OR <=1 : UNIFORM MESH)   |
C      TT  S   GVT                                                 |
C      NDT DT  NOUT                                                |
C      TRAMP TW1 TW2  (RAMP IN PERIODS, HARMONIC-ANALYSIS WINDOW)  |
C      NHIST                                                       |
C      XHIST(1) ... XHIST(NHIST)                                   |
C------------------------------------------------------------------+
      PROGRAM MESHGEN2
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      PARAMETER(MX=2000)
      CHARACTER*200 LINE
      DIMENSION XH(20),XS(0:MX)
      OPEN(1,FILE='mesh.in',STATUS='OLD')
      OPEN(2,FILE='dataf.txt')
      READ(1,'(A)')LINE
      RG=0.D0
      READ(LINE,*,ERR=5,END=5)XL,HD,NX,NV,RG
      GOTO 6
    5 READ(LINE,*)XL,HD,NX,NV
      RG=0.D0
    6 CONTINUE
      READ(1,*)TT,S,GVT
      READ(1,*)NDT,DT,NOUT
      READ(1,*)TRAMP,TW1,TW2
      READ(1,*)NHIST
      IF(NHIST.GT.0) READ(1,*)(XH(I),I=1,NHIST)
C
      DX=XL/NX
      DY=HD/NV
C---- HORIZONTAL NODE POSITIONS XS(0:NH), XS(0)=0, XS(NH)=XL
      NH=0
      XS(0)=0.D0
      IF(RG.GT.1.D0 .AND. DY.LT.DX) THEN
        SZ=DY
   10   CONTINUE
        IF(SZ.LT.DX .AND. XS(NH)+SZ.LT.XL) THEN
          NH=NH+1
          XS(NH)=XS(NH-1)+SZ
          SZ=SZ*RG
          GOTO 10
        ENDIF
      ENDIF
      NG=NH
      NU=MAX(1,NINT((XL-XS(NG))/DX))
      DXU=(XL-XS(NG))/NU
      DO 15 I=1,NU
        NH=NH+1
        IF(NH.GT.MX) STOP '**** TOO MANY ELEMENTS, INCREASE MX'
        XS(NH)=XS(NG)+I*DXU
   15 CONTINUE
      XS(NH)=XL
C
      N =2*(NH+NV)
      N1=NV
      N2=NH
      N3=NV
      N4=NH
      IRBC=0
      WRITE(2,'(5I5)')N,N1,N2,N3,N4
      WRITE(2,'(5I5)')IRBC
      WRITE(2,'(10I5)')(2*NH+NV+I,I=1,NV)
      WRITE(2,'(10I5)')(NH+NV+I,I=1,NH)
C
      DO 20 I=1,NH
        WRITE(2,'(2F15.7)')XS(I-1),-HD
   20 CONTINUE
      DO 30 I=1,NV
        WRITE(2,'(2F15.7)')XL,-HD+(I-1)*DY
   30 CONTINUE
      DO 40 I=1,NH
        WRITE(2,'(2F15.7)')XS(NH-I+1),0.D0
   40 CONTINUE
      DO 50 I=1,NV
        WRITE(2,'(2F15.7)')0.D0,-(I-1)*DY
   50 CONTINUE
C
      WRITE(2,'(4F10.4)')HD,TT,S,GVT
      WRITE(2,'(I6,F10.5,I5)')NDT,DT,NOUT
      WRITE(2,'(3F10.4)')TRAMP,TW1,TW2
      WRITE(2,'(I5)')NHIST
      IF(NHIST.GT.0) WRITE(2,'(10F10.4)')(XH(I),I=1,NHIST)
      WRITE(*,'(A,I6,A,I5,A,I5)')' dataf.txt WRITTEN:  N =',N,
     &      '   HORIZONTAL ELEMENTS =',NH,'   GRADED =',NG
      WRITE(*,'(A,F8.4,A,F8.4,A,F8.4)')' DY =',DY,'   FIRST DX =',
     &      XS(1)-XS(0),'   UNIFORM DX =',DXU
      END
