!------------------------------------------------------------------------------
! SUBROUTINE SLICES_FLIP(NBUFF,IAXIS,N1,N2)
!
! Update the slice information of buffer NBUFF (COMMON block BLKSLICES, see
! SLICES_COPY) after reversing the pixels N1 to N2 (1-based) along axis
! IAXIS (1: X, 2: Y): pixel I (N1 <= I <= N2) is now at N1+N2-I. Nothing is
! done if the buffer has no slices. Otherwise, the original cube is marked
! as not rebuildable (NCUBE=0 in the COMMON block BLKRSSCUBE, see
! RSSCUBE_STATUS), and the boundaries are updated if IAXIS is the slice
! axis.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer (1 to NMAXBUFF).
! IAXIS : INTEGER
!     Reversed axis (1 or 2).
! N1, N2 : INTEGER
!     First and last reversed pixels along IAXIS.
!
! Notes
! -----
! When the reversed pixels cover the whole axis (N1=1, N2=NAXIS), the
! boundary at coordinate C moves to N1+N2-C. Otherwise the boundaries are
! no longer periodic, and the slice information is removed.
!------------------------------------------------------------------------------
        SUBROUTINE SLICES_FLIP(NBUFF,IAXIS,N1,N2)
        IMPLICIT NONE
        INTEGER NBUFF,IAXIS,N1,N2
!
        INCLUDE 'dimensions.inc'
!
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        INTEGER NAXIS(2,NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        COMMON/BLKNAXIS/NAXIS
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
!------------------------------------------------------------------------------
        IF(NSLICEPIX(NBUFF).LE.0) RETURN
        NCUBE(:,NBUFF)=0
        IF(IAXIS.NE.ISLICEAXIS(NBUFF)) RETURN
        IF((N1.EQ.1).AND.(N2.EQ.NAXIS(IAXIS,NBUFF)))THEN
          SLICE0(NBUFF)=REAL(N1+N2)-SLICE0(NBUFF)
          SLICE0(NBUFF)=0.5+MODULO(SLICE0(NBUFF)-0.5,REAL(NSLICEPIX(NBUFF)))
        ELSE
          CALL SLICES_CLEAR(NBUFF)
        END IF
        END
