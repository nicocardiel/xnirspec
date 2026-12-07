! CAXIS: indica si el corte se va a hacer en el eje X o en el eje Y
! MODECUT: single, region, all
! K1,K2: (output) region sumada para hacer el corte
! XP,YP: corte calculado y dibujado
! The rows (CAXIS='X') or columns (CAXIS='Y') are selected with the cursor
! within the displayed region, and the cut is computed and displayed by
! PCUTPLOT. With CAXIS='Y', if the IFU button is TRUE (LIFU in the COMMON
! block BLKIFU) and the IFU reconstruction is available for the current
! buffer (IFU_AVAILABLE), the IFU image of the selected columns is
! displayed (PLOTIFU) instead of the 1D cut (which is computed anyway and
! stored in XPB, YPB for HPLOT).
        SUBROUTINE PCUT(CAXIS,MODECUT,K1,K2,XP,YP)
        USE Dynamic_Arrays_XYPB
        IMPLICIT NONE
        INCLUDE 'interface_xypb.inc'
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'largest.inc'
! subroutine parameters
        CHARACTER*1 CAXIS
        INTEGER MODECUT
        INTEGER K1,K2
        REAL XP(NXYMAX*NOVERSAMPMAX),YP(NXYMAX*NOVERSAMPMAX)
!
        INTEGER I
        INTEGER NX1,NX2,NY1,NY2
        INTEGER IX1,IX2,IY1,IY2
        INTEGER NCBUFF
        INTEGER NAXIS(2,NMAXBUFF)
        REAL XC,YC
        CHARACTER*1 CH
        LOGICAL LPB(NMAXBUFF)
        LOGICAL IFU_AVAILABLE
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
!
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKXYLIMPLOT/NX1,NX2,NY1,NY2
        COMMON/BLKP_ALLBUFF_L/LPB
!------------------------------------------------------------------------------
! Segun la opcion elegida, seleccionamos el corte
        IF(CAXIS.EQ.'X')THEN
          IF(MODECUT.EQ.1)THEN
            CALL PGSCI(5)
            CALL RPGBAND(5,0,0.,0.,XC,YC,CH)
            CALL PGSCI(1)
            IY1=NINT(YC)
            IF(IY1.LT.NY1) IY1=NY1
            IF(IY1.GT.NY2) IY1=NY2
            IY2=IY1
            WRITE(*,*)
            WRITE(*,100) 'Selecting Y='
            WRITE(*,*) IY1
          ELSEIF(MODECUT.EQ.2)THEN
            CALL PGSCI(5)
            CALL RPGBAND(5,0,0.,0.,XC,YC,CH)
            CALL PGSCI(1)
            IY1=NINT(YC)
            IF(IY1.LT.NY1) IY1=NY1
            IF(IY1.GT.NY2) IY1=NY2
            WRITE(*,*)
            WRITE(*,100) 'Selecting Y='
            WRITE(*,*) IY1
            CALL PGSCI(5)
            CALL RPGBAND(3,0,0.,REAL(IY1),XC,YC,CH)
            CALL PGSCI(1)
            IY2=NINT(YC)
            IF(IY2.LT.NY1) IY2=NY1
            IF(IY2.GT.NY2) IY2=NY2
            WRITE(*,100) 'Selecting Y='
            WRITE(*,*) IY2
          ELSE
            IY1=NY1
            IY2=NY2
            WRITE(*,*)
            WRITE(*,100) 'Selecting Y='
            WRITE(*,*) IY1
            WRITE(*,100) 'Selecting Y='
            WRITE(*,*) IY2
          END IF
        ELSE
          IF(MODECUT.EQ.1)THEN
            CALL PGSCI(5)
            CALL RPGBAND(6,0,0.,0.,XC,YC,CH)
            CALL PGSCI(1)
            IX1=NINT(XC)
            IF(IX1.LT.NX1) IX1=NX1
            IF(IX1.GT.NX2) IX1=NX2
            IX2=IX1
            WRITE(*,*)
            WRITE(*,100) 'Selecting X='
            WRITE(*,*) IX1
          ELSEIF(MODECUT.EQ.2)THEN
            CALL PGSCI(5)
            CALL RPGBAND(6,0,0.,0.,XC,YC,CH)
            CALL PGSCI(1)
            IX1=NINT(XC)
            IF(IX1.LT.NX1) IX1=NX1
            IF(IX1.GT.NX2) IX1=NX2
            WRITE(*,*)
            WRITE(*,100) 'Selecting X='
            WRITE(*,*) IX1
            CALL PGSCI(5)
            CALL RPGBAND(4,0,REAL(IX1),0.,XC,YC,CH)
            CALL PGSCI(1)
            IX2=NINT(XC)
            IF(IX2.LT.NX1) IX2=NX1
            IF(IX2.GT.NX2) IX2=NX2
            WRITE(*,100) 'Selecting X='
            WRITE(*,*) IX2
          ELSE
            IX1=NX1
            IX2=NX2
            WRITE(*,*)
            WRITE(*,100) 'Selecting X='
            WRITE(*,*) IX1
            WRITE(*,100) 'Selecting X='
            WRITE(*,*) IX2
          END IF
        END IF
!------------------------------------------------------------------------------
        IF(CAXIS.EQ.'X')THEN
          CALL PCUTPLOT('X',IY1,IY2,XP,YP)
          K1=IY1
          K2=IY2
        ELSEIF(LIFU.AND.IFU_AVAILABLE(NCBUFF))THEN
! IFU reconstruction of the selected columns instead of the 1D cut (no
! overplot of the cuts of other buffers); the 1D cut is stored for HPLOT
          DO I=1,NMAXBUFF
            LPB(I)=.FALSE.
          END DO
          CALL YCUT(NCBUFF,IX1,IX2,YP)
          DO I=1,NAXIS(2,NCBUFF)
            XP(I)=REAL(I)
            XPB(I,NCBUFF)=XP(I)
            YPB(I,NCBUFF)=YP(I)
          END DO
          LPB(NCBUFF)=.TRUE.
          CALL PLOTIFU(NCBUFF,IX1,IX2)
          K1=IX1
          K2=IX2
        ELSE
          CALL PCUTPLOT('Y',IX1,IX2,XP,YP)
          K1=IX1
          K2=IX2
        END IF
!------------------------------------------------------------------------------
100     FORMAT(A,$)
        END
