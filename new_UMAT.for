      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     &     RPL,DDSDDT,DRPLDE,DRPLDT,STRAN,DSTRAN,
     &     TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     &     NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,
     &     DROT,PNEWDT,CELENT,DFGRD0,DFGRD1,NOEL,NPT,
     &     LAYER,KSPT,JSTEP,KINC)

      INCLUDE 'ABA_PARAM.INC'

      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(NSTATV),DDSDDE(NTENS,NTENS),
     &     DDSDDT(NTENS),DRPLDE(NTENS),STRAN(NTENS),DSTRAN(NTENS),
     &     TIME(2),PREDEF(*),DPRED(*),PROPS(NPROPS),COORDS(3),
     &     DROT(3,3),DFGRD0(3,3),DFGRD1(3,3),JSTEP(4)

      INTEGER, PARAMETER :: NBACK=3, NSTATVREQ=45
      INTEGER I, J
      DOUBLE PRECISION SSE, SPD, SCD, RPL, DRPLDT, PNEWDT
      DOUBLE PRECISION EEND(6), EPERT(6), STRESS_NEW(6), STRESS_P(6)
      DOUBLE PRECISION STATEV_OLD(NSTATVREQ), STATEV_NEW(NSTATVREQ)
      DOUBLE PRECISION STATEV_TMP(NSTATVREQ), H

      SSE = 0.D0
      SPD = 0.D0
      SCD = 0.D0
      RPL = 0.D0
      DRPLDT = 0.D0
      DO I=1,NTENS
         DDSDDT(I)=0.D0
         DRPLDE(I)=0.D0
      END DO
      PNEWDT = 1.D0

      IF (NDI.NE.3 .OR. NSHR.NE.3 .OR. NTENS.NE.6) THEN
         WRITE(6,*) 'UMAT ERROR: This UMAT supports 3D solid elements only.'
         CALL XIT
      END IF

      IF (NSTATV .LT. NSTATVREQ) THEN
         WRITE(6,*) 'UMAT ERROR: NSTATV must be at least ', NSTATVREQ
         CALL XIT
      END IF

C     Copy old STATEV
      DO I=1,NSTATVREQ
         STATEV_OLD(I) = STATEV(I)
      END DO

C     Total strain at end of increment (Abaqus engineering shear convention)
      DO I=1,6
         EEND(I) = STRAN(I) + DSTRAN(I)
      END DO

C     Main constitutive update
      CALL UPDATE_FROM_STATEV(EEND, STATEV_OLD, PROPS, NPROPS,
     &     STRESS_NEW, STATEV_NEW)

C     Return updated stress/state
      DO I=1,6
         STRESS(I) = STRESS_NEW(I)
      END DO
      DO I=1,NSTATVREQ
         STATEV(I) = STATEV_NEW(I)
      END DO

C     Numerical tangent DDSDDE
      DO I=1,6
         DO J=1,6
            DDSDDE(I,J) = 0.D0
         END DO
      END DO

      DO J=1,6
         DO I=1,6
            EPERT(I) = EEND(I)
         END DO

         H = MAX(1.D-10, 1.D-7*(1.D0 + ABS(EEND(J))))
         EPERT(J) = EPERT(J) + H

         CALL UPDATE_FROM_STATEV(EPERT, STATEV_OLD, PROPS, NPROPS,
     &        STRESS_P, STATEV_TMP)

         DO I=1,6
            DDSDDE(I,J) = (STRESS_P(I) - STRESS_NEW(I)) / H
         END DO
      END DO

      RETURN
      END SUBROUTINE UMAT


C======================================================================
      SUBROUTINE UPDATE_FROM_STATEV(EPS_END_ENG, STATEV_OLD, PROPS,
     &     NPROPS, STRESS_OUT, STATEV_NEW)

      INCLUDE 'ABA_PARAM.INC'

      INTEGER, PARAMETER :: NBACK=3, NSTATVREQ=45
      DOUBLE PRECISION EPS_END_ENG(6), STATEV_OLD(NSTATVREQ)
      DOUBLE PRECISION PROPS(NPROPS), STRESS_OUT(6), STATEV_NEW(NSTATVREQ)

      DOUBLE PRECISION EP_OLD(3,3), EPBAR_OLD, R_OLD, EPSA_OLD
      DOUBLE PRECISION ALPHA_OLD(3,3,NBACK), BVAR_OLD(3,3,NBACK)
      DOUBLE PRECISION EPS_TOT_NEW(3,3), SIGMA_NEW(3,3)

      DOUBLE PRECISION EP_NEW(3,3), EPBAR_NEW, R_NEW, EPSA_NEW
      DOUBLE PRECISION ALPHA_NEW(3,3,NBACK), BVAR_NEW(3,3,NBACK)

      CALL ENGSTRAIN6_TO_TENSOR(EPS_END_ENG, EPS_TOT_NEW)
      CALL UNPACK_STATEV(STATEV_OLD, EP_OLD, EPBAR_OLD, R_OLD,
     &     ALPHA_OLD, BVAR_OLD, EPSA_OLD)

      CALL UPDATE_3D_Q235(EPS_TOT_NEW, EP_OLD, EPBAR_OLD, R_OLD,
     &     ALPHA_OLD, BVAR_OLD, EPSA_OLD, PROPS, NPROPS,
     &     SIGMA_NEW, EP_NEW, EPBAR_NEW, R_NEW, ALPHA_NEW,
     &     BVAR_NEW, EPSA_NEW)

      CALL STRESS_TENSOR_TO_VEC6(SIGMA_NEW, STRESS_OUT)
      CALL PACK_STATEV(STATEV_NEW, EP_NEW, EPBAR_NEW, R_NEW,
     &     ALPHA_NEW, BVAR_NEW, EPSA_NEW)

      RETURN
      END SUBROUTINE UPDATE_FROM_STATEV


C======================================================================
      SUBROUTINE UPDATE_3D_Q235(EPS_TOT_NEW, EP_OLD, EPBAR_OLD, R_OLD,
     &     ALPHA_OLD, BVAR_OLD, EPSA_OLD, PROPS, NPROPS,
     &     SIGMA_NEW, EP_NEW, EPBAR_NEW, R_NEW, ALPHA_NEW,
     &     BVAR_NEW, EPSA_NEW)

      INCLUDE 'ABA_PARAM.INC'

      INTEGER, PARAMETER :: NBACK=3
      INTEGER I, K, ITMAX
      DOUBLE PRECISION EPS_TOT_NEW(3,3), EP_OLD(3,3), EPBAR_OLD, R_OLD
      DOUBLE PRECISION ALPHA_OLD(3,3,NBACK), BVAR_OLD(3,3,NBACK)
      DOUBLE PRECISION EPSA_OLD, EPSA_NEW
      DOUBLE PRECISION PROPS(NPROPS)
      DOUBLE PRECISION SIGMA_NEW(3,3), EP_NEW(3,3), EPBAR_NEW, R_NEW
      DOUBLE PRECISION ALPHA_NEW(3,3,NBACK), BVAR_NEW(3,3,NBACK)

      DOUBLE PRECISION E, NU, SIG0, QISO_FIX, HISO_FIX
      DOUBLE PRECISION CARR(NBACK), BETARR(NBACK), GAMARR(NBACK), DELARR(NBACK)
      DOUBLE PRECISION G, BULK, TOL, H, FP, DF, DLAM, DLAM_NEW
      DOUBLE PRECISION I3(3,3), EE_TR(3,3), SIGMA_TR(3,3), S_TR(3,3)
      DOUBLE PRECISION ALPHA_SUM_OLD(3,3), ETA_TR(3,3), NFLOW(3,3)
      DOUBLE PRECISION SEQ_TR, FTR
      DOUBLE PRECISION DUM_SIG(3,3), DUM_ALPHA_SUM(3,3)
      DOUBLE PRECISION DUM_ALPHA(3,3,NBACK), DUM_B(3,3,NBACK)
      DOUBLE PRECISION DUM_R, DUM_SEQ, FVAL
      DOUBLE PRECISION EPSA_CUR, QEFF, HEFF

      CALL READ_PROPS(PROPS, NPROPS, E, NU, SIG0, CARR, BETARR,
     &     GAMARR, DELARR, QISO_FIX, HISO_FIX)

      G    = E / (2.D0*(1.D0+NU))
      BULK = E / (3.D0*(1.D0-2.D0*NU))
      TOL  = 1.D-10
      ITMAX = 80

      CALL IDENTITY3(I3)

C     Current historical maximum absolute axial total strain
      EPSA_CUR = MAX(EPSA_OLD, ABS(EPS_TOT_NEW(1,1)))

C     Amplitude-dependent isotropic hardening parameters
      CALL GET_AMP_DEP_ISO(EPSA_CUR, PROPS, NPROPS, QEFF, HEFF)

C     Elastic predictor
      CALL TENSOR_SUB(EPS_TOT_NEW, EP_OLD, EE_TR)
      CALL ELASTIC_STRESS(BULK, G, EE_TR, SIGMA_TR)
      CALL DEVIATOR(SIGMA_TR, S_TR)

      CALL ZERO33(ALPHA_SUM_OLD)
      DO I=1,NBACK
         CALL TENSOR_ADD(ALPHA_SUM_OLD, ALPHA_OLD(:,:,I), ALPHA_SUM_OLD)
      END DO

      CALL TENSOR_SUB(S_TR, ALPHA_SUM_OLD, ETA_TR)
      SEQ_TR = SQRT(1.5D0 * INNER33(ETA_TR, ETA_TR))
      FTR = SEQ_TR - (SIG0 + R_OLD)

      IF (FTR .LE. TOL) THEN
C        Elastic step
         CALL COPY33(SIGMA_TR, SIGMA_NEW)
         CALL COPY33(EP_OLD, EP_NEW)
         EPBAR_NEW = EPBAR_OLD
         R_NEW     = R_OLD
         EPSA_NEW  = EPSA_CUR
         DO I=1,NBACK
            CALL COPY33(ALPHA_OLD(:,:,I), ALPHA_NEW(:,:,I))
            CALL COPY33(BVAR_OLD(:,:,I),  BVAR_NEW(:,:,I))
         END DO
         RETURN
      END IF

C     Plastic step: fixed trial flow direction
      IF (SEQ_TR .LT. 1.D-20) THEN
         CALL ZERO33(NFLOW)
      ELSE
         CALL SCALE33(ETA_TR, 1.5D0/SEQ_TR, NFLOW)
      END IF

C     Initial guess
      DLAM = MAX(FTR / (3.D0*G + CARR(1)+CARR(2)+CARR(3)
     &       + HEFF*QEFF), 0.D0)

      DO K=1,ITMAX
         CALL CONSTITUTIVE_RESIDUAL_Q235(DLAM, EPS_TOT_NEW, EP_OLD,
     &        EPBAR_OLD, R_OLD, ALPHA_OLD, BVAR_OLD, NFLOW,
     &        EPSA_CUR, PROPS, NPROPS, DUM_SIG, DUM_ALPHA_SUM,
     &        DUM_ALPHA, DUM_B, DUM_R, FVAL)

         H = MAX(1.D-9, 1.D-6*(1.D0+DLAM))
         CALL CONSTITUTIVE_RESIDUAL_Q235(DLAM+H, EPS_TOT_NEW, EP_OLD,
     &        EPBAR_OLD, R_OLD, ALPHA_OLD, BVAR_OLD, NFLOW,
     &        EPSA_CUR, PROPS, NPROPS, DUM_SIG, DUM_ALPHA_SUM,
     &        DUM_ALPHA, DUM_B, DUM_R, FP)

         DF = (FP - FVAL)/H

         IF (ABS(DF) .LT. 1.D-20) EXIT

         DLAM_NEW = DLAM - FVAL/DF
         DLAM = MAX(DLAM_NEW, 0.D0)

         IF (ABS(FVAL) .LT. TOL) EXIT
      END DO

      CALL CONSTITUTIVE_STATE_Q235(DLAM, EPS_TOT_NEW, EP_OLD,
     &     EPBAR_OLD, R_OLD, ALPHA_OLD, BVAR_OLD, NFLOW,
     &     EPSA_CUR, PROPS, NPROPS, SIGMA_NEW, DUM_ALPHA_SUM,
     &     ALPHA_NEW, BVAR_NEW, R_NEW, DUM_SEQ, EP_NEW)

      EPBAR_NEW = EPBAR_OLD + DLAM
      EPSA_NEW  = EPSA_CUR

      RETURN
      END SUBROUTINE UPDATE_3D_Q235


C======================================================================
      SUBROUTINE CONSTITUTIVE_RESIDUAL_Q235(DLAM, EPS_TOT_NEW, EP_OLD,
     &     EPBAR_OLD, R_OLD, ALPHA_OLD, BVAR_OLD, NFLOW,
     &     EPSA_CUR, PROPS, NPROPS, SIGMA_K, ALPHA_SUM_K,
     &     ALPHA_K, B_K, R_K, F)

      INCLUDE 'ABA_PARAM.INC'

      INTEGER, PARAMETER :: NBACK=3
      DOUBLE PRECISION DLAM, EPS_TOT_NEW(3,3), EP_OLD(3,3), EPBAR_OLD, R_OLD
      DOUBLE PRECISION ALPHA_OLD(3,3,NBACK), BVAR_OLD(3,3,NBACK), NFLOW(3,3)
      DOUBLE PRECISION EPSA_CUR
      DOUBLE PRECISION PROPS(NPROPS), SIGMA_K(3,3), ALPHA_SUM_K(3,3)
      DOUBLE PRECISION ALPHA_K(3,3,NBACK), B_K(3,3,NBACK), R_K, F
      DOUBLE PRECISION SEQ_K, ETA_K(3,3), EP_TMP(3,3)

      CALL CONSTITUTIVE_STATE_Q235(DLAM, EPS_TOT_NEW, EP_OLD, EPBAR_OLD,
     &     R_OLD, ALPHA_OLD, BVAR_OLD, NFLOW, EPSA_CUR,
     &     PROPS, NPROPS, SIGMA_K, ALPHA_SUM_K, ALPHA_K, B_K,
     &     R_K, SEQ_K, EP_TMP)

      CALL DEVIATOR(SIGMA_K, ETA_K)
      CALL TENSOR_SUB(ETA_K, ALPHA_SUM_K, ETA_K)
      SEQ_K = SQRT(1.5D0 * INNER33(ETA_K, ETA_K))

      F = SEQ_K - (PROPS(3) + R_K)

      RETURN
      END SUBROUTINE CONSTITUTIVE_RESIDUAL_Q235


C======================================================================
      SUBROUTINE CONSTITUTIVE_STATE_Q235(DLAM, EPS_TOT_NEW, EP_OLD,
     &     EPBAR_OLD, R_OLD, ALPHA_OLD, BVAR_OLD, NFLOW,
     &     EPSA_CUR, PROPS, NPROPS, SIGMA_K, ALPHA_SUM_K,
     &     ALPHA_K, B_K, R_K, SEQ_K, EP_K)

      INCLUDE 'ABA_PARAM.INC'

      INTEGER, PARAMETER :: NBACK=3
      INTEGER I
      DOUBLE PRECISION DLAM, EPS_TOT_NEW(3,3), EP_OLD(3,3), EPBAR_OLD, R_OLD
      DOUBLE PRECISION ALPHA_OLD(3,3,NBACK), BVAR_OLD(3,3,NBACK), NFLOW(3,3)
      DOUBLE PRECISION EPSA_CUR
      DOUBLE PRECISION PROPS(NPROPS), SIGMA_K(3,3), ALPHA_SUM_K(3,3)
      DOUBLE PRECISION ALPHA_K(3,3,NBACK), B_K(3,3,NBACK), R_K, SEQ_K, EP_K(3,3)

      DOUBLE PRECISION E, NU, SIG0, QISO, HISO, G, BULK
      DOUBLE PRECISION QISO_FIX, HISO_FIX
      DOUBLE PRECISION CARR(NBACK), BETARR(NBACK), GAMARR(NBACK), DELARR(NBACK)
      DOUBLE PRECISION CI, BETAI, GAMI, DELI
      DOUBLE PRECISION A11, A12, A21, A22, DETA
      DOUBLE PRECISION RHS1(3,3), RHS2(3,3), TMP1(3,3), TMP2(3,3)
      DOUBLE PRECISION EE_K(3,3), ETA_K(3,3)

      CALL READ_PROPS(PROPS, NPROPS, E, NU, SIG0, CARR, BETARR,
     &     GAMARR, DELARR, QISO_FIX, HISO_FIX)

      CALL GET_AMP_DEP_ISO(EPSA_CUR, PROPS, NPROPS, QISO, HISO)

      G    = E / (2.D0*(1.D0+NU))
      BULK = E / (3.D0*(1.D0-2.D0*NU))

C     Plastic strain update
      CALL COPY33(EP_OLD, EP_K)
      CALL AXPY33(DLAM, NFLOW, EP_K)

C     Isotropic hardening (backward Euler)
      IF (HISO .GT. 0.D0) THEN
         R_K = (R_OLD + HISO*QISO*DLAM) / (1.D0 + HISO*DLAM)
      ELSE
         R_K = R_OLD
      END IF

C     Update each alpha_i and b_i
      CALL ZERO33(ALPHA_SUM_K)

      DO I=1,NBACK
         CI    = CARR(I)
         BETAI = BETARR(I)
         GAMI  = GAMARR(I)
         DELI  = DELARR(I)

C        Backward Euler:
C        alpha_new = alpha_old + [(2/3)Ci*n - betai(alpha_new - deli*b_new)] dlam
C        b_new     = b_old     + [gami(alpha_new - b_new)] dlam

         A11 = 1.D0 + BETAI*DLAM
         A12 = -BETAI*DELI*DLAM
         A21 = -GAMI*DLAM
         A22 = 1.D0 + GAMI*DLAM
         DETA = A11*A22 - A12*A21
         IF (ABS(DETA) .LT. 1.D-20) DETA = 1.D-20

         CALL COPY33(ALPHA_OLD(:,:,I), RHS1)
         CALL AXPY33((2.D0/3.D0)*CI*DLAM, NFLOW, RHS1)

         CALL COPY33(BVAR_OLD(:,:,I), RHS2)

C        alpha_new = (A22*rhs1 - A12*rhs2)/det
         CALL SCALE33(RHS1, A22, TMP1)
         CALL SCALE33(RHS2, -A12, TMP2)
         CALL TENSOR_ADD(TMP1, TMP2, ALPHA_K(:,:,I))
         CALL SCALE33(ALPHA_K(:,:,I), 1.D0/DETA, ALPHA_K(:,:,I))

C        b_new = (-A21*rhs1 + A11*rhs2)/det
         CALL SCALE33(RHS1, -A21, TMP1)
         CALL SCALE33(RHS2,  A11, TMP2)
         CALL TENSOR_ADD(TMP1, TMP2, B_K(:,:,I))
         CALL SCALE33(B_K(:,:,I), 1.D0/DETA, B_K(:,:,I))

         CALL DEVIATOR(ALPHA_K(:,:,I), ALPHA_K(:,:,I))
         CALL DEVIATOR(B_K(:,:,I),     B_K(:,:,I))

         CALL TENSOR_ADD(ALPHA_SUM_K, ALPHA_K(:,:,I), ALPHA_SUM_K)
      END DO

C     Stress from total strain
      CALL TENSOR_SUB(EPS_TOT_NEW, EP_K, EE_K)
      CALL ELASTIC_STRESS(BULK, G, EE_K, SIGMA_K)

      CALL DEVIATOR(SIGMA_K, ETA_K)
      CALL TENSOR_SUB(ETA_K, ALPHA_SUM_K, ETA_K)
      SEQ_K = SQRT(1.5D0 * INNER33(ETA_K, ETA_K))

      RETURN
      END SUBROUTINE CONSTITUTIVE_STATE_Q235


C======================================================================
      SUBROUTINE READ_PROPS(PROPS, NPROPS, E, NU, SIG0, CARR, BETARR,
     &     GAMARR, DELARR, QISO, HISO)

      INCLUDE 'ABA_PARAM.INC'

      INTEGER, PARAMETER :: NBACK=3
      DOUBLE PRECISION PROPS(NPROPS), E, NU, SIG0, QISO, HISO
      DOUBLE PRECISION CARR(NBACK), BETARR(NBACK), GAMARR(NBACK), DELARR(NBACK)

C     PROPS order:
C     1  E
C     2  NU
C     3  SIG0
C     4  C1
C     5  C2
C     6  C3
C     7  BETA1
C     8  BETA2
C     9  BETA3
C     10 GAMMA1
C     11 GAMMA2
C     12 GAMMA3
C     13 DELTA1
C     14 DELTA2
C     15 DELTA3
C     16 QISO_FIXED
C     17 HISO_FIXED
C     18 EPSA1
C     19 EPSA2
C     20 Q1
C     21 Q2
C     22 H1
C     23 H2

      E    = PROPS(1)
      NU   = PROPS(2)
      SIG0 = PROPS(3)

      CARR(1) = PROPS(4)
      CARR(2) = PROPS(5)
      CARR(3) = PROPS(6)

      BETARR(1) = PROPS(7)
      BETARR(2) = PROPS(8)
      BETARR(3) = PROPS(9)

      GAMARR(1) = PROPS(10)
      GAMARR(2) = PROPS(11)
      GAMARR(3) = PROPS(12)

      DELARR(1) = PROPS(13)
      DELARR(2) = PROPS(14)
      DELARR(3) = PROPS(15)

      QISO = PROPS(16)
      HISO = PROPS(17)

      RETURN
      END SUBROUTINE READ_PROPS


C======================================================================
      SUBROUTINE GET_AMP_DEP_ISO(EPSA_CUR, PROPS, NPROPS, QISO, HISO)

      INCLUDE 'ABA_PARAM.INC'

      DOUBLE PRECISION EPSA_CUR, PROPS(NPROPS), QISO, HISO
      DOUBLE PRECISION EPSA1, EPSA2, Q1, Q2, H1, H2, RATIO, DEN

C     Default: use fixed values in PROPS(16:17)
      QISO = PROPS(16)
      HISO = PROPS(17)

C     If extra props are provided, use linear interpolation/extrapolation
C     PROPS(18)=EPSA1, PROPS(19)=EPSA2,
C     PROPS(20)=Q1,    PROPS(21)=Q2,
C     PROPS(22)=H1,    PROPS(23)=H2
      IF (NPROPS .GE. 23) THEN
         EPSA1 = PROPS(18)
         EPSA2 = PROPS(19)
         Q1    = PROPS(20)
         Q2    = PROPS(21)
         H1    = PROPS(22)
         H2    = PROPS(23)

         DEN = EPSA2 - EPSA1
         IF (ABS(DEN) .GT. 1.D-20) THEN
            RATIO = (EPSA_CUR - EPSA1) / DEN
            QISO  = Q1 + (Q2 - Q1) * RATIO
            HISO  = H1 + (H2 - H1) * RATIO
         ELSE
            QISO = Q1
            HISO = H1
         END IF
      END IF

      IF (QISO .LT. 0.D0) QISO = 0.D0
      IF (HISO .LT. 0.D0) HISO = 0.D0

      RETURN
      END SUBROUTINE GET_AMP_DEP_ISO


C======================================================================
      SUBROUTINE UNPACK_STATEV(STATEV, EP, EPBAR, R, ALPHA, BVAR,
     &     EPSA_MAX)

      INCLUDE 'ABA_PARAM.INC'

      INTEGER, PARAMETER :: NBACK=3
      DOUBLE PRECISION STATEV(45), EP(3,3), EPBAR, R, EPSA_MAX
      DOUBLE PRECISION ALPHA(3,3,NBACK), BVAR(3,3,NBACK)
      DOUBLE PRECISION V(6)

C     STATEV layout:
C     1:6   plastic strain ep (tensor shear convention)
C     7     epbar
C     8     R
C     9:14  alpha1
C     15:20 b1
C     21:26 alpha2
C     27:32 b2
C     33:38 alpha3
C     39:44 b3
C     45    max abs axial total strain

      V(1)=STATEV(1)
      V(2)=STATEV(2)
      V(3)=STATEV(3)
      V(4)=STATEV(4)
      V(5)=STATEV(5)
      V(6)=STATEV(6)
      CALL VEC6_TO_TENSOR(V, EP)

      EPBAR = STATEV(7)
      R     = STATEV(8)

      V(1)=STATEV(9);  V(2)=STATEV(10); V(3)=STATEV(11)
      V(4)=STATEV(12); V(5)=STATEV(13); V(6)=STATEV(14)
      CALL VEC6_TO_TENSOR(V, ALPHA(:,:,1))

      V(1)=STATEV(15); V(2)=STATEV(16); V(3)=STATEV(17)
      V(4)=STATEV(18); V(5)=STATEV(19); V(6)=STATEV(20)
      CALL VEC6_TO_TENSOR(V, BVAR(:,:,1))

      V(1)=STATEV(21); V(2)=STATEV(22); V(3)=STATEV(23)
      V(4)=STATEV(24); V(5)=STATEV(25); V(6)=STATEV(26)
      CALL VEC6_TO_TENSOR(V, ALPHA(:,:,2))

      V(1)=STATEV(27); V(2)=STATEV(28); V(3)=STATEV(29)
      V(4)=STATEV(30); V(5)=STATEV(31); V(6)=STATEV(32)
      CALL VEC6_TO_TENSOR(V, BVAR(:,:,2))

      V(1)=STATEV(33); V(2)=STATEV(34); V(3)=STATEV(35)
      V(4)=STATEV(36); V(5)=STATEV(37); V(6)=STATEV(38)
      CALL VEC6_TO_TENSOR(V, ALPHA(:,:,3))

      V(1)=STATEV(39); V(2)=STATEV(40); V(3)=STATEV(41)
      V(4)=STATEV(42); V(5)=STATEV(43); V(6)=STATEV(44)
      CALL VEC6_TO_TENSOR(V, BVAR(:,:,3))

      EPSA_MAX = STATEV(45)

      RETURN
      END SUBROUTINE UNPACK_STATEV


C======================================================================
      SUBROUTINE PACK_STATEV(STATEV, EP, EPBAR, R, ALPHA, BVAR,
     &     EPSA_MAX)

      INCLUDE 'ABA_PARAM.INC'

      INTEGER, PARAMETER :: NBACK=3
      DOUBLE PRECISION STATEV(45), EP(3,3), EPBAR, R, EPSA_MAX
      DOUBLE PRECISION ALPHA(3,3,NBACK), BVAR(3,3,NBACK)
      DOUBLE PRECISION V(6)

      CALL TENSOR_TO_VEC6(EP, V)
      STATEV(1)=V(1)
      STATEV(2)=V(2)
      STATEV(3)=V(3)
      STATEV(4)=V(4)
      STATEV(5)=V(5)
      STATEV(6)=V(6)

      STATEV(7)=EPBAR
      STATEV(8)=R

      CALL TENSOR_TO_VEC6(ALPHA(:,:,1), V)
      STATEV(9)=V(1);  STATEV(10)=V(2); STATEV(11)=V(3)
      STATEV(12)=V(4); STATEV(13)=V(5); STATEV(14)=V(6)

      CALL TENSOR_TO_VEC6(BVAR(:,:,1), V)
      STATEV(15)=V(1); STATEV(16)=V(2); STATEV(17)=V(3)
      STATEV(18)=V(4); STATEV(19)=V(5); STATEV(20)=V(6)

      CALL TENSOR_TO_VEC6(ALPHA(:,:,2), V)
      STATEV(21)=V(1); STATEV(22)=V(2); STATEV(23)=V(3)
      STATEV(24)=V(4); STATEV(25)=V(5); STATEV(26)=V(6)

      CALL TENSOR_TO_VEC6(BVAR(:,:,2), V)
      STATEV(27)=V(1); STATEV(28)=V(2); STATEV(29)=V(3)
      STATEV(30)=V(4); STATEV(31)=V(5); STATEV(32)=V(6)

      CALL TENSOR_TO_VEC6(ALPHA(:,:,3), V)
      STATEV(33)=V(1); STATEV(34)=V(2); STATEV(35)=V(3)
      STATEV(36)=V(4); STATEV(37)=V(5); STATEV(38)=V(6)

      CALL TENSOR_TO_VEC6(BVAR(:,:,3), V)
      STATEV(39)=V(1); STATEV(40)=V(2); STATEV(41)=V(3)
      STATEV(42)=V(4); STATEV(43)=V(5); STATEV(44)=V(6)

      STATEV(45)=EPSA_MAX

      RETURN
      END SUBROUTINE PACK_STATEV


C======================================================================
      SUBROUTINE ELASTIC_STRESS(BULK, G, ESTR, SIG)
      DOUBLE PRECISION BULK, G, ESTR(3,3), SIG(3,3), DEV(3,3), I3(3,3)
      CALL IDENTITY3(I3)
      CALL DEVIATOR(ESTR, DEV)
      CALL SCALE33(I3, BULK*TRACE33(ESTR), SIG)
      CALL AXPY33(2.D0*G, DEV, SIG)
      RETURN
      END SUBROUTINE ELASTIC_STRESS

C======================================================================
      SUBROUTINE IDENTITY3(A)
      DOUBLE PRECISION A(3,3)
      INTEGER I,J
      DO I=1,3
         DO J=1,3
            A(I,J)=0.D0
         END DO
      END DO
      A(1,1)=1.D0
      A(2,2)=1.D0
      A(3,3)=1.D0
      RETURN
      END SUBROUTINE IDENTITY3

C======================================================================
      SUBROUTINE ZERO33(A)
      DOUBLE PRECISION A(3,3)
      INTEGER I,J
      DO I=1,3
         DO J=1,3
            A(I,J)=0.D0
         END DO
      END DO
      RETURN
      END SUBROUTINE ZERO33

C======================================================================
      SUBROUTINE COPY33(A,B)
      DOUBLE PRECISION A(3,3), B(3,3)
      INTEGER I,J
      DO I=1,3
         DO J=1,3
            B(I,J)=A(I,J)
         END DO
      END DO
      RETURN
      END SUBROUTINE COPY33

C======================================================================
      SUBROUTINE SCALE33(A,SCAL,B)
      DOUBLE PRECISION A(3,3), B(3,3), SCAL
      INTEGER I,J
      DO I=1,3
         DO J=1,3
            B(I,J)=SCAL*A(I,J)
         END DO
      END DO
      RETURN
      END SUBROUTINE SCALE33

C======================================================================
      SUBROUTINE AXPY33(A, X, Y)
      DOUBLE PRECISION A, X(3,3), Y(3,3)
      INTEGER I,J
      DO I=1,3
         DO J=1,3
            Y(I,J)=Y(I,J)+A*X(I,J)
         END DO
      END DO
      RETURN
      END SUBROUTINE AXPY33

C======================================================================
      SUBROUTINE TENSOR_ADD(A,B,C)
      DOUBLE PRECISION A(3,3), B(3,3), C(3,3)
      INTEGER I,J
      DO I=1,3
         DO J=1,3
            C(I,J)=A(I,J)+B(I,J)
         END DO
      END DO
      RETURN
      END SUBROUTINE TENSOR_ADD

C======================================================================
      SUBROUTINE TENSOR_SUB(A,B,C)
      DOUBLE PRECISION A(3,3), B(3,3), C(3,3)
      INTEGER I,J
      DO I=1,3
         DO J=1,3
            C(I,J)=A(I,J)-B(I,J)
         END DO
      END DO
      RETURN
      END SUBROUTINE TENSOR_SUB

C======================================================================
      SUBROUTINE DEVIATOR(A,ADEV)
      DOUBLE PRECISION A(3,3), ADEV(3,3), TR
      INTEGER I,J
      TR = TRACE33(A)/3.D0
      DO I=1,3
         DO J=1,3
            ADEV(I,J)=A(I,J)
         END DO
      END DO
      ADEV(1,1)=ADEV(1,1)-TR
      ADEV(2,2)=ADEV(2,2)-TR
      ADEV(3,3)=ADEV(3,3)-TR
      RETURN
      END SUBROUTINE DEVIATOR

C======================================================================
      DOUBLE PRECISION FUNCTION TRACE33(A)
      DOUBLE PRECISION A(3,3)
      TRACE33 = A(1,1)+A(2,2)+A(3,3)
      RETURN
      END FUNCTION TRACE33

C======================================================================
      DOUBLE PRECISION FUNCTION INNER33(A,B)
      DOUBLE PRECISION A(3,3), B(3,3)
      INTEGER I,J
      INNER33 = 0.D0
      DO I=1,3
         DO J=1,3
            INNER33 = INNER33 + A(I,J)*B(I,J)
         END DO
      END DO
      RETURN
      END FUNCTION INNER33

C======================================================================
      SUBROUTINE ENGSTRAIN6_TO_TENSOR(EV, T)
C     Abaqus strain vector uses engineering shear strains:
C     EV = [e11,e22,e33,g12,g23,g13]
C     tensor shear strain = 0.5*engineering shear
      DOUBLE PRECISION EV(6), T(3,3)
      T(1,1)=EV(1)
      T(2,2)=EV(2)
      T(3,3)=EV(3)
      T(1,2)=0.5D0*EV(4)
      T(2,1)=T(1,2)
      T(2,3)=0.5D0*EV(5)
      T(3,2)=T(2,3)
      T(1,3)=0.5D0*EV(6)
      T(3,1)=T(1,3)
      RETURN
      END SUBROUTINE ENGSTRAIN6_TO_TENSOR

C======================================================================
      SUBROUTINE VEC6_TO_TENSOR(V, T)
C     Internal storage uses tensor shear convention:
C     V = [11,22,33,12,23,13]
      DOUBLE PRECISION V(6), T(3,3)
      T(1,1)=V(1)
      T(2,2)=V(2)
      T(3,3)=V(3)
      T(1,2)=V(4)
      T(2,1)=V(4)
      T(2,3)=V(5)
      T(3,2)=V(5)
      T(1,3)=V(6)
      T(3,1)=V(6)
      RETURN
      END SUBROUTINE VEC6_TO_TENSOR

C======================================================================
      SUBROUTINE TENSOR_TO_VEC6(T, V)
      DOUBLE PRECISION T(3,3), V(6)
      V(1)=T(1,1)
      V(2)=T(2,2)
      V(3)=T(3,3)
      V(4)=T(1,2)
      V(5)=T(2,3)
      V(6)=T(1,3)
      RETURN
      END SUBROUTINE TENSOR_TO_VEC6

C======================================================================
      SUBROUTINE STRESS_TENSOR_TO_VEC6(T, V)
C     Abaqus stress vector uses physical shear stresses directly
      DOUBLE PRECISION T(3,3), V(6)
      V(1)=T(1,1)
      V(2)=T(2,2)
      V(3)=T(3,3)
      V(4)=T(1,2)
      V(5)=T(2,3)
      V(6)=T(1,3)
      RETURN
      END SUBROUTINE STRESS_TENSOR_TO_VEC6