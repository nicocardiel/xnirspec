!------------------------------------------------------------------------------
! SUBROUTINE CUT_NEWBUFF(LDONE)
!
! After changing the current buffer (NCBUFF), redraw the content of the
! upper-left plot area for the new buffer when it belongs to another
! buffer with the same properties: the IFU image (PLOTIFU) of the same
! columns IFUJ1 to IFUJ2 (COMMON block BLKIFU), or the 1D cut (PCUTPLOT)
! along the same axis of the same rows or columns ICUT1 to ICUT2 (COMMON
! block BLKCUT). If the range was marked on the image (LCUTMARK in the
! COMMON block BLKCUTMARK, after using the buttons 57 and 58 of the main
! program), it is marked on the new image too (PLOTCUTMARK).
!
! Returns
! -------
! LDONE : LOGICAL
!     .TRUE. if the upper-left plot area has been redrawn.
!
! Notes
! -----
! Both buffers must have the same dimensions (NAXIS1, NAXIS2). For the IFU
! image, the reconstruction must be available for the new buffer
! (IFU_AVAILABLE), and both buffers must be MEGARA LCB RSS images (each one
! is drawn with its own fibre positions; COMMON block BLKMEGARA), or RSS
! images of cubes with the same geometry (NCUBE(1:2), NOVERCUBE, IOPTCUBE
! and IROTCUBE in the COMMON block BLKRSSCUBE). Otherwise nothing is
! done, and the plot of the previous buffer is kept. The cuts BG and FG
! and, for the 1D cuts, the manual limits (button 44) are those in use.
! The current viewport and window must be those of the main image, which
! must have been drawn for the new buffer (SUBLOOK).
!------------------------------------------------------------------------------
        SUBROUTINE CUT_NEWBUFF(LDONE)
        IMPLICIT NONE
        LOGICAL LDONE
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'largest.inc'
        INCLUDE 'megara.inc'
!
        LOGICAL IFU_AVAILABLE
!
        INTEGER NOLD
        LOGICAL LSAME
        REAL, ALLOCATABLE :: XP(:),YP(:)
! global variables (COMMONs)
        INTEGER NCBUFF
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        INTEGER ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTSHOWN
        LOGICAL LCUTMARK,LCUTMARKDRAWN
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        COMMON/BLKCUT/LCUTSHOWN,ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        COMMON/BLKCUTMARK/LCUTMARK,LCUTMARKDRAWN
!------------------------------------------------------------------------------
        LDONE=.FALSE.
        IF(LIFUSHOWN)THEN
          NOLD=IFUBUFF
        ELSEIF(LCUTSHOWN)THEN
          NOLD=ICUTBUFF
        ELSE
          RETURN
        END IF
        IF((NOLD.LT.1).OR.(NOLD.GT.NMAXBUFF)) RETURN
        IF(NOLD.EQ.NCBUFF) RETURN
        IF((NAXIS(1,NOLD).NE.NAXIS(1,NCBUFF)).OR. &
         (NAXIS(2,NOLD).NE.NAXIS(2,NCBUFF))) RETURN
!------------------------------------------------------------------------------
        IF(LIFUSHOWN)THEN
          IF(.NOT.IFU_AVAILABLE(NCBUFF)) RETURN
          IF(LMEGARA(NOLD).NEQV.LMEGARA(NCBUFF)) RETURN
          IF(LMEGARA(NCBUFF))THEN
            LSAME=.TRUE.
          ELSE
            LSAME=((NCUBE(1,NOLD).EQ.NCUBE(1,NCBUFF)).AND. &
             (NCUBE(2,NOLD).EQ.NCUBE(2,NCBUFF)).AND. &
             (NOVERCUBE(NOLD).EQ.NOVERCUBE(NCBUFF)).AND. &
             (IOPTCUBE(NOLD).EQ.IOPTCUBE(NCBUFF)).AND. &
             (IROTCUBE(NOLD).EQ.IROTCUBE(NCBUFF)))
          END IF
          IF(.NOT.LSAME) RETURN
          CALL PLOTIFU(NCBUFF,IFUJ1,IFUJ2)
        ELSE
          ALLOCATE(XP(NXYMAX*NOVERSAMPMAX),YP(NXYMAX*NOVERSAMPMAX))
          IF(ICUTAXIS.EQ.1)THEN
            CALL PCUTPLOT('X',ICUT1,ICUT2,XP,YP)
          ELSE
            CALL PCUTPLOT('Y',ICUT1,ICUT2,XP,YP)
          END IF
          DEALLOCATE(XP,YP)
        END IF
        LDONE=.TRUE.
! the image of the new buffer was drawn when the range belonged to the
! previous buffer, so the marker is not on it yet
        IF(LCUTMARK) CALL PLOTCUTMARK
        END
