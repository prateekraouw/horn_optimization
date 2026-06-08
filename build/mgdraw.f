*                                                                      *
*=== mgdraw ===========================================================*
*                                                                      *
      SUBROUTINE MGDRAW ( ICODE, MREG )

      INCLUDE '(DBLPRC)'
      INCLUDE '(DIMPAR)'
      INCLUDE '(IOUNIT)'

*----------------------------------------------------------------------*
*                                                                      *
*     Copyright (C) 2003-2019:  CERN & INFN                            *
*     All Rights Reserved.                                             *
*                                                                      *
*     MaGnetic field trajectory DRAWing: actually this entry manages   *
*                                        all trajectory dumping for    *
*                                        drawing                       *
*                                                                      *
*     Created on   01 March 1990   by        Alfredo Ferrari           *
*                                              INFN - Milan            *
*                                                                      *
*----------------------------------------------------------------------*
*
      INCLUDE '(CASLIM)'
      INCLUDE '(COMPUT)'
      INCLUDE '(SOURCM)'
      INCLUDE '(FHEAVY)'
      INCLUDE '(FLKSTK)'
      INCLUDE '(GENSTK)'
      INCLUDE '(MGDDCM)'
      INCLUDE '(PAPROP)'
      INCLUDE '(QUEMGD)'
      INCLUDE '(SUMCOU)'
      INCLUDE '(TRACKR)'
*
      DIMENSION DTQUEN ( MXTRCK, MAXQMG )
*
      CHARACTER*20 FILNAM
*     Region numbers for aperture and surrounding horn and air
      INTEGER HORN1CON, HORN1AG, HORN2CON, HORN2AG
      INTEGER DET1, DET2, TAR, AIR, REG8, PRTCNT, DETAP0
      LOGICAL LFCOPE, LCROSS, LTRJOP
      SAVE LFCOPE, LCROSS, LTRJOP, PRTCNT
      DATA LFCOPE / .FALSE. /
      DATA LCROSS / .FALSE. /
      DATA LTRJOP / .FALSE. /
      DATA PRTCNT / 0 /
      DATA HORN1CON, HORN1AG /2,3/
      DATA DET1, DET2, TAR, AIR, REG8, DETAP0 /4,0,5,7,8,10/
*
*----------------------------------------------------------------------*
*     Per-step trajectory and binary dump output disabled to keep optimizer
*     trials small. Boundary-crossing scoring is handled in BXDRAW below.
      RETURN


*  +-------------------------------------------------------------------*
*  |  Quenching is activated
      IF ( LQEMGD ) THEN
         IF ( MTRACK .GT. 0 ) THEN
            RULLL  = ZERZER
            CALL QUENMG ( ICODE, MREG, RULLL, DTQUEN )
            WRITE (IODRAW) ( ( SNGL (DTQUEN (I,JBK)), I = 1, MTRACK ),
     &                         JBK = 1, NQEMGD )
         END IF
      END IF
*  |  End of quenching
*  +-------------------------------------------------------------------*
      RETURN
*
*======================================================================*
*                                                                      *
*     Boundary-(X)crossing DRAWing:                                    *
*                                                                      *
*     Icode = 1x: call from Kaskad                                     *
*             19: boundary crossing                                    *
*     Icode = 2x: call from Emfsco                                     *
*             29: boundary crossing                                    *
*     Icode = 3x: call from Kasneu                                     *
*             39: boundary crossing                                    *
*     Icode = 4x: call from Kashea                                     *
*             49: boundary crossing                                    *
*     Icode = 5x: call from Kasoph                                     *
*             59: boundary crossing                                    *
*                                                                      *
*======================================================================*
*                                                                      *
      ENTRY BXDRAW ( ICODE, MREG, NEWREG, XSCO, YSCO, ZSCO )

*     Print out particles exiting Target (Region 5) and entering Region 8
      IF (MREG .EQ. TAR .AND. NEWREG .EQ. REG8) THEN

* Filter for specific particles: Muons(10,11), Pions(13,14), Protons(1)
            IF (JTRACK.EQ.10.OR.JTRACK.EQ.11.OR.
     &          JTRACK.EQ.13.OR.JTRACK.EQ.14.OR.JTRACK.EQ.1) THEN

               WRITE(43,104) NCASE,NEWREG,JTRACK,ETRACK,
     &                       ETRACK-AM(JTRACK),WTRACK,
     &                       XSCO,YSCO,ZSCO,CXTRCK,CYTRCK,CZTRCK,
     &                       PTRACK,ATRACK
 104           FORMAT(I11,I5,I7,6(1PE13.5),3(1PE15.7),2(1PE15.7))
            ENDIF
         ENDIF

*     Print out particles crossing the horn 1 aperture boundary
      IF (NEWREG .EQ. DET1) THEN

* Filter for specific particles: Muons(10,11), Pions(13,14), Protons(1)
            IF (JTRACK.EQ.10.OR.JTRACK.EQ.11.OR.
     &          JTRACK.EQ.13.OR.JTRACK.EQ.14.OR.JTRACK.EQ.1) THEN
     
               WRITE(41,102) NCASE,NEWREG,JTRACK,ETRACK,
     &                       ETRACK-AM(JTRACK),WTRACK,
     &                       XSCO,YSCO,ZSCO,CXTRCK,CYTRCK,CZTRCK,
     &                       PTRACK,ATRACK
 102           FORMAT(I11,I5,I7,6(1PE13.5),3(1PE15.7),2(1PE15.7))
            ENDIF
         ENDIF

*     Print out particles crossing the horn 2 aperture boundary      
      IF (NEWREG .EQ. DET2) THEN

* Filter for specific particles: Muons(10,11), Pions(13,14), Protons(1)
            IF (JTRACK.EQ.10.OR.JTRACK.EQ.11.OR.
     &          JTRACK.EQ.13.OR.JTRACK.EQ.14.OR.JTRACK.EQ.1) THEN
     
               WRITE(42,103) NCASE,NEWREG,JTRACK,ETRACK,
     &                       ETRACK-AM(JTRACK),WTRACK,
     &                       XSCO,YSCO,ZSCO,CXTRCK,CYTRCK,CZTRCK,
     &                       PTRACK,ATRACK
 103           FORMAT(I11,I5,I7,6(1PE13.5),3(1PE15.7),2(1PE15.7))
            ENDIF
         ENDIF
*     Print out particles crossing the AP0 output window detector.
      IF (NEWREG .EQ. DETAP0) THEN
            IF (JTRACK.EQ.10.OR.JTRACK.EQ.11.OR.
     &          JTRACK.EQ.13.OR.JTRACK.EQ.14.OR.JTRACK.EQ.1) THEN
               WRITE(44,105) NCASE,NEWREG,JTRACK,ETRACK,
     &                       ETRACK-AM(JTRACK),WTRACK,
     &                       XSCO,YSCO,ZSCO,CXTRCK,CYTRCK,CZTRCK,
     &                       PTRACK,ATRACK
            ENDIF
         ENDIF
 105     FORMAT(I11,I5,I7,6(1PE13.5),3(1PE15.7),2(1PE15.7))
      RETURN
*
*======================================================================*
*                                                                      *
*     Event End DRAWing:                                               *
*                                                                      *
*======================================================================*
*                                                                      *
      ENTRY EEDRAW ( ICODE )
      RETURN
*
*======================================================================*
*                                                                      *
*     ENergy deposition DRAWing:                                       *
*                                                                      *
*     Icode = 1x: call from Kaskad                                     *
*             10: elastic interaction recoil                           *
*             11: inelastic interaction recoil                         *
*             12: stopping particle                                    *
*             13: pseudo-neutron deposition                            *
*             14: escape                                               *
*             15: time kill                                            *
*             16: recoil from (heavy) bremsstrahlung                   *
*     Icode = 2x: call from Emfsco                                     *
*             20: local energy deposition (i.e. photoelectric)         *
*             21: below threshold, iarg=1                              *
*             22: below threshold, iarg=2                              *
*             23: escape                                               *
*             24: time kill                                            *
*     Icode = 3x: call from Kasneu                                     *
*             30: target recoil                                        *
*             31: below threshold                                      *
*             32: escape                                               *
*             33: time kill                                            *
*     Icode = 4x: call from Kashea                                     *
*             40: escape                                               *
*             41: time kill                                            *
*             42: delta ray stack overflow                             *
*     Icode = 5x: call from Kasoph                                     *
*             50: optical photon absorption                            *
*             51: escape                                               *
*             52: time kill                                            *
*                                                                      *
*======================================================================*
*                                                                      *
      ENTRY ENDRAW ( ICODE, MREG, RULL, XSCO, YSCO, ZSCO )
*      IF ( .NOT. LFCOPE ) THEN
*         LFCOPE = .TRUE.
*         IF ( KOMPUT .EQ. 2 ) THEN
*            FILNAM = '/'//CFDRAW(1:8)//' DUMP A'
*         ELSE
*            FILNAM = CFDRAW
*         END IF
*         OPEN ( UNIT = IODRAW, FILE = FILNAM, STATUS = 'NEW', FORM =
*     &          'UNFORMATTED' )
*      END IF
*      WRITE (IODRAW)  0, ICODE, JTRACK, SNGL (ETRACK), SNGL (WTRACK)
*      WRITE (IODRAW)  SNGL (XSCO), SNGL (YSCO), SNGL (ZSCO), SNGL (RULL)
*  +-------------------------------------------------------------------*
*  |  Quenching is activated : calculate quenching factor
*  |  and store quenched energy in DTQUEN(1, jbk)
*      IF ( LQEMGD ) THEN
*         RULLL = RULL
*         CALL QUENMG ( ICODE, MREG, RULLL, DTQUEN )
*         WRITE (IODRAW) ( SNGL (DTQUEN(1, JBK)), JBK = 1, NQEMGD )
*      END IF
*  |  end quenching
*  +-------------------------------------------------------------------*
      RETURN
*
*======================================================================*
*                                                                      *
*     SOurce particle DRAWing:                                         *
*                                                                      *
*======================================================================*
*
      ENTRY SODRAW
      RETURN
*  +-------------------------------------------------------------------*
*  |  (Radioactive) isotope: it works only for 1 source particle on
*  |  the stack for the time being
      IF ( ILOFLK (NPFLKA) .GE. 100000 .AND. LRADDC (NPFLKA) ) THEN
         IARES  = MOD ( ILOFLK (NPFLKA), 100000  )  / 100
         IZRES  = MOD ( ILOFLK (NPFLKA), 10000000 ) / 100000
         IISRES = ILOFLK (NPFLKA) / 10000000
         IONID  = ILOFLK (NPFLKA)
         WRITE (IODRAW) ( IONID,SNGL(-TKEFLK(I)),
     &                    SNGL (WTFLK(I)), SNGL (XFLK (I)),
     &                    SNGL (YFLK (I)), SNGL (ZFLK (I)),
     &                    SNGL (TXFLK(I)), SNGL (TYFLK(I)),
     &                    SNGL (TZFLK(I)), I = 1, NPFLKA )
*  |
*  +-------------------------------------------------------------------*
*  |  Patch for heavy ions: it works only for 1 source particle on
*  |  the stack for the time being
      ELSE IF ( ABS (ILOFLK (NPFLKA)) .GE. 10000 ) THEN
         IONID = ILOFLK (NPFLKA)
         CALL DCDION ( IONID )
         WRITE (IODRAW) ( IONID,SNGL(TKEFLK(I)+AMNHEA(-IONID)),
     &                    SNGL (WTFLK(I)), SNGL (XFLK (I)),
     &                    SNGL (YFLK (I)), SNGL (ZFLK (I)),
     &                    SNGL (TXFLK(I)), SNGL (TYFLK(I)),
     &                    SNGL (TZFLK(I)), I = 1, NPFLKA )
*  |
*  +-------------------------------------------------------------------*
*  |  Patch for heavy ions: ???
      ELSE IF ( ILOFLK (NPFLKA) .LT. -6 ) THEN
         WRITE (IODRAW) ( IONID,SNGL(TKEFLK(I)+AMNHEA(-ILOFLK(NPFLKA))),
     &                    SNGL (WTFLK(I)), SNGL (XFLK (I)),
     &                    SNGL (YFLK (I)), SNGL (ZFLK (I)),
     &                    SNGL (TXFLK(I)), SNGL (TYFLK(I)),
     &                    SNGL (TZFLK(I)), I = 1, NPFLKA )
*  |
*  +-------------------------------------------------------------------*
*  |
      ELSE
         WRITE (IODRAW) ( ILOFLK(I), SNGL (TKEFLK(I)+AM(ILOFLK(I))),
     &                    SNGL (WTFLK(I)), SNGL (XFLK (I)),
     &                    SNGL (YFLK (I)), SNGL (ZFLK (I)),
     &                    SNGL (TXFLK(I)), SNGL (TYFLK(I)),
     &                    SNGL (TZFLK(I)), I = 1, NPFLKA )
      END IF
*  |
*  +-------------------------------------------------------------------*
      RETURN
*
*======================================================================*
*                                                                      *
*     USer dependent DRAWing:                                          *
*                                                                      *
*     Icode = 10x: call from Kaskad                                    *
*             100: elastic   interaction secondaries                   *
*             101: inelastic interaction secondaries                   *
*             102: particle decay  secondaries                         *
*             103: delta ray  generation secondaries                   *
*             104: pair production secondaries                         *
*             105: bremsstrahlung  secondaries                         *
*             110: radioactive decay products                          *
*     Icode = 20x: call from Emfsco                                    *
*             208: bremsstrahlung secondaries                          *
*             210: Moller secondaries                                  *
*             212: Bhabha secondaries                                  *
*             214: in-flight annihilation secondaries                  *
*             215: annihilation at rest   secondaries                  *
*             217: pair production        secondaries                  *
*             219: Compton scattering     secondaries                  *
*             221: photoelectric          secondaries                  *
*             225: Rayleigh scattering    secondaries                  *
*             237: mu pair production     secondaries                  *
*     Icode = 30x: call from Kasneu                                    *
*             300: interaction secondaries                             *
*     Icode = 40x: call from Kashea                                    *
*             400: delta ray  generation secondaries                   *
*  For all interactions secondaries are put on GENSTK common (kp=1,np) *
*  but for KASHEA delta ray generation where only the secondary elec-  *
*  tron is present and stacked on FLKSTK common for kp=npflka          *
*                                                                      *
*======================================================================*
*
      ENTRY USDRAW ( ICODE, MREG, XSCO, YSCO, ZSCO )
      RETURN
*=== End of subrutine Mgdraw ==========================================*
      END
