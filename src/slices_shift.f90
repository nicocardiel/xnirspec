!------------------------------------------------------------------------------
! SUBROUTINE SLICES_SHIFT(NBUFF,XSHIFT,YSHIFT)
!
! Update the slice information of buffer NBUFF (COMMON block BLKSLICES, see
! SLICES_COPY) after the image has been shifted: the original pixel (X,Y)
! is now at (X+XSHIFT,Y+YSHIFT). Nothing is done if the buffer has no
! slices.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer (1 to NMAXBUFF).
! XSHIFT, YSHIFT : REAL
!     Shift along X and Y, in pixels (only the one along the slice axis
!     ISLICEAXIS is used).
!
! Notes
! -----
! SLICE0 is kept in the interval [0.5,NSLICEPIX+0.5) (the boundaries are
! periodic), to avoid an unbounded growth after many shifts.
!------------------------------------------------------------------------------
        SUBROUTINE SLICES_SHIFT(NBUFF,XSHIFT,YSHIFT)
        IMPLICIT NONE
        INTEGER NBUFF
        REAL XSHIFT,YSHIFT
!
        INCLUDE 'dimensions.inc'
!
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
!------------------------------------------------------------------------------
        IF(NSLICEPIX(NBUFF).LE.0) RETURN
        IF(ISLICEAXIS(NBUFF).EQ.1)THEN
          SLICE0(NBUFF)=SLICE0(NBUFF)+XSHIFT
        ELSE
          SLICE0(NBUFF)=SLICE0(NBUFF)+YSHIFT
        END IF
        SLICE0(NBUFF)=0.5+MODULO(SLICE0(NBUFF)-0.5,REAL(NSLICEPIX(NBUFF)))
        END
