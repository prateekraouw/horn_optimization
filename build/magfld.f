*
*===magfld=============================================================*
*
      SUBROUTINE MAGFLD ( X, Y, Z, T, BTX, BTY, BTZ, B, NREG, IDISC )
      INCLUDE '(DBLPRC)'
      INCLUDE '(DIMPAR)'
      INCLUDE '(IOUNIT)'
      INCLUDE '(CMEMFL)'
      INCLUDE '(CSMCRY)'
*
*     Monopole:   B = 0.02 [T] * I[kA] / r[cm]
*     Quadrupole: G = 0.02 * I * (a^2 - b^2) / (a^2 * b^2)  [T/cm]
*       a = X semi-axis (REC R1), b = Y semi-axis (REC R2)
*       G > 0 (a>b, horn body): defocuses X, focuses   Y
*       G < 0 (a<b, neck):      focuses   X, defocuses Y
*
*     Field convention (local frame):
*       BXL = -DSIGN * B_mono * sin(phi) - DSIGN * G * YL
*       BYL = +DSIGN * B_mono * cos(phi) - DSIGN * G * XL   <- MINUS
*       BZL = 0
*
* --- Shared parameters ------------------------------------------
      INTEGER MAXLUT
      PARAMETER (MAXLUT=600)
* --- COMMON: field parameters -----------------------------------
      DOUBLE PRECISION ICURR, BDIR
      COMMON /BPARS/ ICURR, BDIR
* --- COMMON: ellipse lookup table (z_local, a, b) in cm ---------
      DOUBLE PRECISION ZLUT(MAXLUT), ALUT(MAXLUT), BLUT(MAXLUT)
      INTEGER NLUT
      COMMON /BELLUT/ ZLUT, ALUT, BLUT, NLUT
* --- Local variables --------------------------------------------
      DOUBLE PRECISION BX, BY, BZ
      DOUBLE PRECISION R, PHI, T, DSIGN
      DOUBLE PRECISION IH1, IH2, IEFF
      DOUBLE PRECISION XL, YL, ZL
      DOUBLE PRECISION BXL, BYL, BZL
      DOUBLE PRECISION B_MONO, G_QUAD, A_ELL, B_ELL
      PARAMETER (CTH = 0.998629534754574D0)   ! cos(3 deg)
      PARAMETER (STH = 0.0523359562429438D0)   ! sin(3 deg)
      LOGICAL INHORN1, INHORN2
      LOGICAL FIRSTCALL
      DATA FIRSTCALL / .TRUE. /
      SAVE FIRSTCALL
*
      IF (FIRSTCALL) THEN
         CALL SUFI
         FIRSTCALL = .FALSE.
      ENDIF
*
      INHORN1 = (NREG .EQ. 3)
      INHORN2 = .FALSE.
      B     = 0.0D0
      BTX   = 1.0D0
      BTY   = 0.0D0
      BTZ   = 0.0D0
      IDISC = 0
      IH1   = ICURR
      IH2   = ICURR
      IF (.NOT.(INHORN1 .OR. INHORN2)) RETURN
*
      IF (INHORN1) THEN
         DSIGN = BDIR
         IEFF  = IH1
      ELSE IF (INHORN2) THEN
         DSIGN = -BDIR
         IEFF  = IH2
      ENDIF
*
*     Transform global → tilted horn local frame (Ry(3°), X-Z plane)
*     T0001/T0002 have a +45 cm Z-translation that must be subtracted.
      XL = CTH*X - STH*Z
      YL = Y
      ZL = STH*X + CTH*Z - 45.0D0
*
*     Transverse radius in local frame
      R = SQRT(XL*XL + YL*YL)
      IF (R .LE. 0.0D0) RETURN
*
*     Monopole field magnitude
      B_MONO = 0.02D0 * IEFF / R
*
*     Interpolate inner conductor semi-axes at this local Z
      CALL LUTINTERP(ZL, A_ELL, B_ELL)
*
*     Quadrupole gradient from elliptical inner conductor
      IF (A_ELL .GT. 0.0D0 .AND. B_ELL .GT. 0.0D0) THEN
         G_QUAD = 0.02D0 * IEFF * (A_ELL**2 - B_ELL**2)
     &           / (A_ELL**2 * B_ELL**2)
      ELSE
         G_QUAD = 0.0D0
      ENDIF
*
*     Local field components: monopole + quadrupole correction
      PHI = ATAN2(YL, XL)
      BXL = -DSIGN * B_MONO * SIN(PHI) - DSIGN * G_QUAD * YL
      BYL =  DSIGN * B_MONO * COS(PHI) - DSIGN * G_QUAD * XL
      BZL = 0.0D0
*
*     Rotate back to global frame: inverse Ry(3°)
      BX = CTH*BXL + STH*BZL
      BY = BYL
      BZ = -STH*BXL + CTH*BZL
*
*     Field magnitude and direction cosines
      B = SQRT(BX*BX + BY*BY + BZ*BZ)
      IF (B .GT. 1.0D-6) THEN
         BTX = BX / B
         BTY = BY / B
         BTZ = BZ / B
      ENDIF
      RETURN
      END

*
*===lutinterp==========================================================*
*     Binary search + linear interpolation of a(z) and b(z).
*     ZL is in the local horn frame [cm].
*     Returns a and b of the INNER conductor at that z position.
*     Outside the table range: returns endpoint values (constant extrapolation).
*
      SUBROUTINE LUTINTERP(ZL, A_ELL, B_ELL)
      IMPLICIT NONE
      INTEGER MAXLUT
      PARAMETER (MAXLUT=600)
      DOUBLE PRECISION ZLUT(MAXLUT), ALUT(MAXLUT), BLUT(MAXLUT)
      INTEGER NLUT
      COMMON /BELLUT/ ZLUT, ALUT, BLUT, NLUT
      DOUBLE PRECISION ZL, A_ELL, B_ELL, FRAC
      INTEGER LO, HI, MID
*
*     Degenerate or uninitialised table: return circular (G = 0)
      IF (NLUT .LE. 0) THEN
         A_ELL = 1.0D0
         B_ELL = 1.0D0
         RETURN
      ENDIF
*     Clamp below
      IF (ZL .LE. ZLUT(1)) THEN
         A_ELL = ALUT(1)
         B_ELL = BLUT(1)
         RETURN
      ENDIF
*     Clamp above
      IF (ZL .GE. ZLUT(NLUT)) THEN
         A_ELL = ALUT(NLUT)
         B_ELL = BLUT(NLUT)
         RETURN
      ENDIF
*     Binary search for bracketing interval [LO, HI]
      LO = 1
      HI = NLUT
   10 CONTINUE
      IF (HI - LO .GT. 1) THEN
         MID = (LO + HI) / 2
         IF (ZL .GE. ZLUT(MID)) THEN
            LO = MID
         ELSE
            HI = MID
         ENDIF
         GO TO 10
      ENDIF
*     Linear interpolation
      FRAC  = (ZL - ZLUT(LO)) / (ZLUT(HI) - ZLUT(LO))
      A_ELL = ALUT(LO) + FRAC * (ALUT(HI) - ALUT(LO))
      B_ELL = BLUT(LO) + FRAC * (BLUT(HI) - BLUT(LO))
      RETURN
      END

*
*===sufi===============================================================*
*     Read FieldPars.dat (current, direction) and ellipse_lut.dat (a,b table).
*     Called once on first MAGFLD entry.
*
      SUBROUTINE SUFI
      IMPLICIT NONE
      INCLUDE '(IOUNIT)'
      INTEGER MAXLUT
      PARAMETER (MAXLUT=600)
      DOUBLE PRECISION ZLUT(MAXLUT), ALUT(MAXLUT), BLUT(MAXLUT)
      INTEGER NLUT
      COMMON /BELLUT/ ZLUT, ALUT, BLUT, NLUT
      DOUBLE PRECISION ICURR, BDIR
      COMMON /BPARS/ ICURR, BDIR
      INTEGER IERR, I
      CHARACTER*80 HEADER
*
*     ---- FieldPars.dat ----------------------------------------
      CALL OAUXFI('FieldPars.dat', LUNRDB, 'OLD', IERR)
      IF (IERR .NE. 0) THEN
         ICURR = 220.0D0
         BDIR  = 1.0D0
         WRITE(*,*) 'WARNING: FieldPars.dat not found; using ICURR=220'
      ELSE
         READ(LUNRDB, *) ICURR, BDIR
         WRITE(*,'(A,F8.2,A,F4.1)')
     &      ' Horn I = ', ICURR, ' kA, dir = ', BDIR
      ENDIF
*
*     ---- ellipse_lut.dat (z_cm  a_cm  b_cm) -------------------
      NLUT = 0
      CALL OAUXFI('ellipse_lut.dat', 45, 'OLD', IERR)
      IF (IERR .NE. 0) THEN
         WRITE(*,*) 'WARNING: ellipse_lut.dat not found;'
         WRITE(*,*) '         quadrupole correction disabled.'
         RETURN
      ENDIF
*     Skip header line (starts with #)
      READ(45, '(A)', IOSTAT=IERR) HEADER
      IF (IERR .NE. 0) THEN
         WRITE(*,*) 'WARNING: Cannot read ellipse_lut.dat header.'
         CLOSE(45)
         RETURN
      ENDIF
*     Read entries until EOF or table full
      DO I = 1, MAXLUT
         READ(45, *, IOSTAT=IERR) ZLUT(I), ALUT(I), BLUT(I)
         IF (IERR .NE. 0) GOTO 20
         NLUT = NLUT + 1
      ENDDO
   20 CONTINUE
      CLOSE(45)
      WRITE(*,'(A,I4,A,F8.3,A,F8.3,A)')
     &   ' Ellipse LUT: ', NLUT, ' entries, z = [',
     &   ZLUT(1), ', ', ZLUT(NLUT), '] cm'
      RETURN
      END
