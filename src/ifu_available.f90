!------------------------------------------------------------------------------
! LOGICAL FUNCTION IFU_AVAILABLE(NBUFF)
!
! Tell whether the IFU reconstruction (button 52, see PLOTIFU) can be
! computed for the image in buffer NBUFF.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer number.
!
! Returns
! -------
! IFU_AVAILABLE : LOGICAL
!     .TRUE. if NBUFF is a valid buffer (1 to NMAXBUFF) containing either
!     an RSS image whose original cube can be rebuilt (RSSCUBE_STATUS=2)
!     and which was read with IROTATE=0 or +-180, so that the spectral axis
!     is X and each row of the image corresponds to one spatial pixel (or
!     to N pixels with oversampling) of the cube; or a MEGARA LCB RSS image
!     (LMEGARA in the COMMON block BLKMEGARA, see MEGARA_FIBERS) that still
!     has NFIBMEGARA rows (one per fibre).
!------------------------------------------------------------------------------
        LOGICAL FUNCTION IFU_AVAILABLE(NBUFF)
        IMPLICIT NONE
        INTEGER NBUFF
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        INTEGER RSSCUBE_STATUS
!
        INTEGER NAXIS(2,NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
!------------------------------------------------------------------------------
        IFU_AVAILABLE=.FALSE.
        IF((NBUFF.LT.1).OR.(NBUFF.GT.NMAXBUFF)) RETURN
        IF(LMEGARA(NBUFF))THEN
          IFU_AVAILABLE=(NAXIS(2,NBUFF).EQ.NFIBMEGARA)
          RETURN
        END IF
        IF(RSSCUBE_STATUS(NBUFF).NE.2) RETURN
        IF((IROTCUBE(NBUFF).NE.0).AND.(IROTCUBE(NBUFF).NE.180).AND. &
         (IROTCUBE(NBUFF).NE.-180)) RETURN
        IFU_AVAILABLE=.TRUE.
        END
