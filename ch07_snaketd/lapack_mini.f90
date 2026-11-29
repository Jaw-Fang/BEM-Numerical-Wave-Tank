!=====================================================================!
!  lapack_mini.f90                                                    !
!  電腦上沒有 LAPACK/MKL 時使用：與 LAPACK 同名同引數的簡易版本       !
!  DGETRF : 部分樞軸 LU 分解 (未分塊，速度較 LAPACK/MKL 慢許多)       !
!  DGETRS : 以 LU 結果求解 A X = B (TRANS = 'N')                      !
!  有 MKL/OpenBLAS 時請勿編譯此檔，直接連結 LAPACK                   !
!=====================================================================!
SUBROUTINE DGETRF(M, N, A, LDA, IPIV, INFO)
  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: M, N, LDA
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA,*)
  INTEGER, INTENT(OUT) :: IPIV(*), INFO
  INTEGER :: I, J, K, P
  DOUBLE PRECISION :: AMAX, TMP, F
  INFO = 0
  DO K = 1, MIN(M,N)
     P = K ; AMAX = ABS(A(K,K))
     DO I = K+1, M
        IF (ABS(A(I,K)) > AMAX) THEN
           AMAX = ABS(A(I,K)) ; P = I
        ENDIF
     ENDDO
     IPIV(K) = P
     IF (AMAX == 0.D0) THEN
        IF (INFO == 0) INFO = K
        CYCLE
     ENDIF
     IF (P /= K) THEN
        DO J = 1, N
           TMP = A(K,J) ; A(K,J) = A(P,J) ; A(P,J) = TMP
        ENDDO
     ENDIF
     F = 1.D0/A(K,K)
     DO I = K+1, M
        A(I,K) = A(I,K)*F
     ENDDO
!$OMP PARALLEL DO PRIVATE(I,J,TMP) SCHEDULE(STATIC)
     DO J = K+1, N
        TMP = A(K,J)
        IF (TMP /= 0.D0) THEN
           DO I = K+1, M
              A(I,J) = A(I,J) - A(I,K)*TMP
           ENDDO
        ENDIF
     ENDDO
!$OMP END PARALLEL DO
  ENDDO
END SUBROUTINE DGETRF

SUBROUTINE DGETRS(TRANS, N, NRHS, A, LDA, IPIV, B, LDB, INFO)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: TRANS
  INTEGER, INTENT(IN)  :: N, NRHS, LDA, LDB, IPIV(*)
  DOUBLE PRECISION, INTENT(IN)    :: A(LDA,*)
  DOUBLE PRECISION, INTENT(INOUT) :: B(LDB,*)
  INTEGER, INTENT(OUT) :: INFO
  INTEGER :: I, J, K
  DOUBLE PRECISION :: TMP
  INFO = 0
!$OMP PARALLEL DO PRIVATE(I,J,K,TMP) SCHEDULE(DYNAMIC,8)
  DO J = 1, NRHS
     DO K = 1, N                       ! 列交換
        IF (IPIV(K) /= K) THEN
           TMP = B(K,J) ; B(K,J) = B(IPIV(K),J) ; B(IPIV(K),J) = TMP
        ENDIF
     ENDDO
     DO K = 1, N                       ! L y = b (單位下三角)
        TMP = B(K,J)
        IF (TMP /= 0.D0) THEN
           DO I = K+1, N
              B(I,J) = B(I,J) - A(I,K)*TMP
           ENDDO
        ENDIF
     ENDDO
     DO K = N, 1, -1                   ! U x = y
        B(K,J) = B(K,J)/A(K,K)
        TMP = B(K,J)
        IF (TMP /= 0.D0) THEN
           DO I = 1, K-1
              B(I,J) = B(I,J) - A(I,K)*TMP
           ENDDO
        ENDIF
     ENDDO
  ENDDO
!$OMP END PARALLEL DO
END SUBROUTINE DGETRS
