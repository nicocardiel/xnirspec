!------------------------------------------------------------------------------
! SUBROUTINE PCUTPLOT(CAXIS,I1,I2,XP,YP)
!
! Compute and display in the upper-left plot area the 1D cut of the
! current buffer (NCBUFF) along the X axis (mean of the rows I1 to I2) or
! along the Y axis (mean of the columns I1 to I2), overplotting the cuts
! of the other data buffers with the same dimensions when LOVERCUTS is
! .TRUE. This is the drawing part of PCUT, which selects I1 and I2 with
! the cursor; it is also used to shift the displayed cut (buttons 57 and
! 58 of the main program).
!
! Parameters
! ----------
! CAXIS : CHARACTER*1
!     'X' for a cut along X (XCUT of the rows I1 to I2), 'Y' for a cut
!     along Y (YCUT of the columns I1 to I2).
! I1, I2 : INTEGER
!     First and last rows (CAXIS='X') or columns (CAXIS='Y') averaged.
!
! Returns
! -------
! XP, YP : REAL arrays
!     Pixel numbers and values of the cut of the current buffer.
!
! Notes
! -----
! The cuts of all the displayed buffers are stored in XPB, YPB (module
! Dynamic_Arrays_XYPB) and flagged in LPB (COMMON block BLKP_ALLBUFF_L),
! for HPLOT. The plot is drawn by SUBPLOT (and SUBPLOTBIS for the
! overplotted cuts), with the X (or Y) limits of the displayed region of
! the image and automatic limits for the signal, unless manual limits are
! in use for cuts along the same axis (button 44 of the main program:
! LMANLIM and IMANAXIS in the COMMON block BLKMANLIM, 1 for cuts along X, 2
! along Y). In that case the plot limits are XMINMAN, XMAXMAN, YMINMAN and
! YMAXMAN (same COMMON block), and the whole cuts are drawn (clipped at
! the edges of the plot); for a cut along the other axis, the manual
! limits are switched off (LMANLIM=.FALSE.). After that, the cut is
! recorded as the content of the upper-left plot area in the COMMON block
! BLKCUT (LCUTSHOWN; ICUTAXIS: 1 for a cut along X, 2 along Y; ICUTBUFF;
! ICUT1, ICUT2: averaged rows or columns), which is cleared by IFU_HIDE
! when something else is drawn there. For a cut along X of a wavelength
! calibrated buffer, the top axis of the plot is the wavelength scale of the
! current buffer, and the title (rows) is written inside the box (requested
! to SUBPLOT through pwvscale.inc).
!------------------------------------------------------------------------------
        SUBROUTINE PCUTPLOT(CAXIS,I1,I2,XP,YP)
        USE Dynamic_Arrays_XYPB
        IMPLICIT NONE
        INCLUDE 'interface_xypb.inc'
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'largest.inc'
        INCLUDE 'pwvscale.inc'
! subroutine parameters
        CHARACTER*1 CAXIS
        INTEGER I1,I2
        REAL XP(NXYMAX*NOVERSAMPMAX),YP(NXYMAX*NOVERSAMPMAX)
!
        INTEGER I,J,L
        INTEGER IAXIS,NC1,NC2
        LOGICAL LAUTO
        INTEGER NX1,NX2,NY1,NY2
        INTEGER NCBUFF,NBUFF
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER :: AllocateStatus, DeAllocateStatus
        REAL, DIMENSION(:), ALLOCATABLE :: YP_OVER
        REAL, DIMENSION(:), ALLOCATABLE :: XP_ERR
        REAL, DIMENSION(:), ALLOCATABLE :: YP_ERR
        CHARACTER*50 GLABEL
        LOGICAL LOVERCUTS,LOVERPLOT_USED
        LOGICAL LPB(NMAXBUFF)
        INTEGER ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTSHOWN
        LOGICAL LMANLIM
        INTEGER IMANAXIS
        REAL XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
        REAL XMIN,XMAX,YMIN,YMAX
!
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKXYLIMPLOT/NX1,NX2,NY1,NY2
        COMMON/BLKP_ALLBUFF_L/LPB
        COMMON/BLKLOVERCUTS/LOVERCUTS
        COMMON/BLKCUT/LCUTSHOWN,ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        COMMON/BLKMANLIM/LMANLIM,IMANAXIS,XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
        COMMON/BLKPLIMITS/XMIN,XMAX,YMIN,YMAX
!------------------------------------------------------------------------------
        ALLOCATE (YP_OVER(NXYMAX*NOVERSAMPMAX), STAT = AllocateStatus)
        IF (AllocateStatus /= 0) STOP "*** Not enough memory defining the array YP_OVER ***"
        ALLOCATE (XP_ERR(NXYMAX*NOVERSAMPMAX), STAT = AllocateStatus)
        IF (AllocateStatus /= 0) STOP "*** Not enough memory defining the array XP_ERR ***"
        ALLOCATE (YP_ERR(NXYMAX*NOVERSAMPMAX), STAT = AllocateStatus)
        IF (AllocateStatus /= 0) STOP "*** Not enough memory defining the array YP_ERR ***"
!------------------------------------------------------------------------------
        DO I=1,NXYMAX
          XP_ERR(I)=0.0
          YP_ERR(I)=0.0
        END DO
        DO I=1,NMAXBUFF
          LPB(I)=.FALSE.
        END DO
! cut of the current buffer
        IF(CAXIS.EQ.'X')THEN
          CALL XCUT(NCBUFF,I1,I2,YP)
          DO J=1,NAXIS(1,NCBUFF)
            XP(J)=REAL(J)
            XPB(J,NCBUFF)=XP(J)
            YPB(J,NCBUFF)=YP(J)
          END DO
        ELSE
          CALL YCUT(NCBUFF,I1,I2,YP)
          DO I=1,NAXIS(2,NCBUFF)
            XP(I)=REAL(I)
            XPB(I,NCBUFF)=XP(I)
            YPB(I,NCBUFF)=YP(I)
          END DO
        END IF
        LPB(NCBUFF)=.TRUE.
!------------------------------------------------------------------------------
! plot limits: automatic, with the X (or Y) limits of the displayed region
! of the image (pixels NC1 to NC2), or manual (whole cut, pixels NC1 to NC2
! drawn and clipped); manual limits of cuts along the other axis are
! switched off
        IF(CAXIS.EQ.'X')THEN
          IAXIS=1
        ELSE
          IAXIS=2
        END IF
        IF(LMANLIM.AND.(IMANAXIS.NE.IAXIS)) LMANLIM=.FALSE.
        LAUTO=(.NOT.LMANLIM)
        IF(LAUTO)THEN
          IF(IAXIS.EQ.1)THEN
            NC1=NX1
            NC2=NX2
          ELSE
            NC1=NY1
            NC2=NY2
          END IF
        ELSE
          NC1=1
          NC2=NAXIS(IAXIS,NCBUFF)
          XMIN=XMINMAN
          XMAX=XMAXMAN
          YMIN=YMINMAN
          YMAX=YMAXMAN
        END IF
        WRITE(GLABEL,'(A1,I5,A1,I5,A1)') '[',I1,',',I2,']'
        CALL RMBLANK(GLABEL,GLABEL,L)
        IF(CAXIS.EQ.'X')THEN
! wavelength scale of the current buffer along the top axis, if it is
! wavelength calibrated (see pwvscale.inc)
          LPWVREQ=.TRUE.
          NBPWVREQ=NCBUFF
          CALL SUBPLOT(NAXIS(1,NCBUFF),NC1,NC2,XP,YP,XP_ERR,YP_ERR, &
           LAUTO,LAUTO,.FALSE.,.FALSE.,'x axis','signal',GLABEL(1:L),NCBUFF,201,1.0)
        ELSE
          CALL SUBPLOT(NAXIS(2,NCBUFF),NC1,NC2,XP,YP,XP_ERR,YP_ERR, &
           LAUTO,LAUTO,.FALSE.,.FALSE.,'y axis','signal',GLABEL(1:L),NCBUFF,201,1.0)
        END IF
!------------------------------------------------------------------------------
! si hay mas buffers con las mismas dimensiones, dibujamos cortes superpuestos
! (solo lo hacemos con los buffers de datos)
        IF(LOVERCUTS)THEN
          LOVERPLOT_USED=.FALSE.
          DO NBUFF=1,NMAXBUFF/2
            IF(NBUFF.NE.NCBUFF)THEN
              IF((NAXIS(1,NBUFF).EQ.NAXIS(1,NCBUFF)).AND.(NAXIS(2,NBUFF).EQ.NAXIS(2,NCBUFF)))THEN
                LOVERPLOT_USED=.TRUE.
                LPB(NBUFF)=.TRUE.
                IF(CAXIS.EQ.'X')THEN
                  CALL XCUT(NBUFF,I1,I2,YP_OVER)
                  CALL SUBPLOTBIS(NAXIS(1,NBUFF),NC1,NC2,XP,YP_OVER,XP_ERR,YP_ERR,.FALSE.,.FALSE.,NBUFF,201,1.0)
                  DO J=1,NAXIS(1,NBUFF)
                    XPB(J,NBUFF)=XP(J)
                    YPB(J,NBUFF)=YP_OVER(J)
                  END DO
                ELSE
                  CALL YCUT(NBUFF,I1,I2,YP_OVER)
                  CALL SUBPLOTBIS(NAXIS(2,NBUFF),NC1,NC2,XP,YP_OVER,XP_ERR,YP_ERR,.FALSE.,.FALSE.,NBUFF,201,1.0)
                  DO I=1,NAXIS(2,NBUFF)
                    XPB(I,NBUFF)=XP(I)
                    YPB(I,NBUFF)=YP_OVER(I)
                  END DO
                END IF
              END IF
            END IF
          END DO
! dibujamos encima el corte del buffer activo
          IF(LOVERPLOT_USED)THEN
            IF(CAXIS.EQ.'X')THEN
              CALL SUBPLOTBIS(NAXIS(1,NCBUFF),NC1,NC2,XP,YP,XP_ERR,YP_ERR,.FALSE.,.FALSE.,NCBUFF,201,1.0)
            ELSE
              CALL SUBPLOTBIS(NAXIS(2,NCBUFF),NC1,NC2,XP,YP,XP_ERR,YP_ERR,.FALSE.,.FALSE.,NCBUFF,201,1.0)
            END IF
          END IF
        END IF
!------------------------------------------------------------------------------
! the upper-left plot area now displays this cut (SUBPLOT has cleared the
! previous content through IFU_HIDE)
        LCUTSHOWN=.TRUE.
        IF(CAXIS.EQ.'X')THEN
          ICUTAXIS=1
        ELSE
          ICUTAXIS=2
        END IF
        ICUTBUFF=NCBUFF
        ICUT1=I1
        ICUT2=I2
!------------------------------------------------------------------------------
        DEALLOCATE(YP_OVER, STAT = DeAllocateStatus)
        IF (DeAllocateStatus /= 0) STOP "*** Trouble deallocating the array YP_OVER ***"
        DEALLOCATE(XP_ERR, STAT = DeAllocateStatus)
        IF (DeAllocateStatus /= 0) STOP "*** Trouble deallocating the array XP_ERR ***"
        DEALLOCATE(YP_ERR, STAT = DeAllocateStatus)
        IF (DeAllocateStatus /= 0) STOP "*** Trouble deallocating the array YP_ERR ***"
        END
