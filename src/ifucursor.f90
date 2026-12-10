!------------------------------------------------------------------------------
! SUBROUTINE IFUCURSOR(XC,YC,LIN,XIFU,YIFU,SIGNAL,IFIB)
!
! Convert a cursor position into coordinates of the IFU image displayed in
! the upper-left plot area (PLOTIFU), and return the value of the pixel.
!
! Parameters
! ----------
! XC, YC : REAL
!     Cursor position in the world coordinates of the current viewport
!     and window (those of the main image, as returned by RPGBAND).
!
! Returns
! -------
! LIN : LOGICAL
!     .TRUE. if an IFU image is displayed (LIFUSHOWN in the COMMON block
!     BLKIFU), its reconstruction is still available (IFU_AVAILABLE) and
!     the cursor is on it (for a MEGARA image, on the hexagon of a
!     displayed fibre); otherwise the other arguments are not changed.
! XIFU, YIFU : REAL
!     Cursor position in the IFU image: pixel coordinates along NAXIS1
!     and NAXIS2 of the original cube (1-based; pixel J spans J-0.5 to
!     J+0.5), or position in the focal plane for a MEGARA image (units of
!     the fibre positions, see MEGARA_FIBERS).
! SIGNAL : REAL
!     Value of the IFU pixel (NINT(XIFU),NINT(YIFU)), computed as the
!     displayed image (IFUIMAGE, mean of the columns IFUJ1 to IFUJ2 of the
!     buffer IFUBUFF); for a MEGARA image, mean of those columns in the
!     row of the fibre (YCUT).
! IFIB : INTEGER
!     Fibre (row of the buffer) under the cursor for a MEGARA image, or 0
!     for an RSS image of a cube.
!
! Notes
! -----
! The cursor position is converted into normalized device coordinates
! (NDC) with the current viewport and window, and then into the
! coordinates of the IFU image with the viewport where PLOTIFU drew it
! (COMMON block BLKIFUVP) and its window (COMMON block BLKIFUWIN; 0.5 to
! NAXIS1+0.5, 0.5 to NAXIS2+0.5 for a cube). For a MEGARA image (LMEGARA
! in the COMMON block BLKMEGARA), the fibre is the displayed one (sky
! fibres excluded) whose hexagon (MEGARA_PLOT) contains the cursor.
!------------------------------------------------------------------------------
        SUBROUTINE IFUCURSOR(XC,YC,LIN,XIFU,YIFU,SIGNAL,IFIB)
        IMPLICIT NONE
        REAL XC,YC
        LOGICAL LIN
        REAL XIFU,YIFU,SIGNAL
        INTEGER IFIB
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        REAL SQRT3
        PARAMETER (SQRT3=1.7320508)
!
        LOGICAL IFU_AVAILABLE
!
        INTEGER I,J,NC1,NC2
        REAL XV1,XV2,YV1,YV2,XW1,XW2,YW1,YW2
        REAL XN,YN
        INTEGER K,KFIB
        REAL XF,YF,DX,DY,H,R
        REAL, SAVE :: SY(NYMAX)
        REAL, ALLOCATABLE :: FIFU(:,:)
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        REAL XVIFU1,XVIFU2,YVIFU1,YVIFU2
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        COMMON/BLKIFUVP/XVIFU1,XVIFU2,YVIFU1,YVIFU2
        REAL XWIFU1,XWIFU2,YWIFU1,YWIFU2
        COMMON/BLKIFUWIN/XWIFU1,XWIFU2,YWIFU1,YWIFU2
!------------------------------------------------------------------------------
        LIN=.FALSE.
        IF(.NOT.LIFUSHOWN) RETURN
        IF(.NOT.IFU_AVAILABLE(IFUBUFF)) RETURN
! world coordinates of the current window -> NDC
        CALL PGQVP(0,XV1,XV2,YV1,YV2)
        CALL PGQWIN(XW1,XW2,YW1,YW2)
        IF((XW2.EQ.XW1).OR.(YW2.EQ.YW1)) RETURN
        XN=XV1+(XC-XW1)/(XW2-XW1)*(XV2-XV1)
        YN=YV1+(YC-YW1)/(YW2-YW1)*(YV2-YV1)
        IF((XN.LT.XVIFU1).OR.(XN.GT.XVIFU2)) RETURN
        IF((YN.LT.YVIFU1).OR.(YN.GT.YVIFU2)) RETURN
! NDC -> IFU coordinates (window of PLOTIFU)
        XF=XWIFU1+(XN-XVIFU1)/(XVIFU2-XVIFU1)*(XWIFU2-XWIFU1)
        YF=YWIFU1+(YN-YVIFU1)/(YVIFU2-YVIFU1)*(YWIFU2-YWIFU1)
        IF(LMEGARA(IFUBUFF))THEN
! hexagon with flat sides at distance H (top, bottom) and corners at
! distance R (left, right) from its centre: |DY|<=H and |DX|<=R-|DY|/sqrt(3)
          H=0.5*HEXSIZE(IFUBUFF)
          R=HEXSIZE(IFUBUFF)/SQRT3
          KFIB=0
          DO K=1,NFIBMEGARA
            IF(IFIBFLAG(K,IFUBUFF).NE.0)THEN
              DX=ABS(XF-XFIB(K,IFUBUFF))
              DY=ABS(YF-YFIB(K,IFUBUFF))
              IF((DY.LE.H).AND.(DX.LE.R-DY/SQRT3))THEN
                KFIB=K
                EXIT
              END IF
            END IF
          END DO
          IF(KFIB.EQ.0) RETURN
          CALL YCUT(IFUBUFF,IFUJ1,IFUJ2,SY)
          XIFU=XF
          YIFU=YF
          SIGNAL=SY(KFIB)
          IFIB=KFIB
          LIN=.TRUE.
          RETURN
        END IF
        NC1=NCUBE(1,IFUBUFF)
        NC2=NCUBE(2,IFUBUFF)
        XIFU=XF
        YIFU=YF
        J=MIN(MAX(NINT(XIFU),1),NC1)
        I=MIN(MAX(NINT(YIFU),1),NC2)
        ALLOCATE(FIFU(NC1,NC2))
        CALL IFUIMAGE(IFUBUFF,IFUJ1,IFUJ2,NC1,NC2,FIFU)
        SIGNAL=FIFU(J,I)
        DEALLOCATE(FIFU)
        IFIB=0
        LIN=.TRUE.
        END
