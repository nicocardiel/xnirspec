!------------------------------------------------------------------------------
! SUBROUTINE SLICES_CLEAR(NBUFF)
!
! Remove the slice information of buffer NBUFF (NSLICEPIX=0, ISLICEAXIS=2,
! SLICE0=0.5; COMMON block BLKSLICES, see SLICES_COPY) and the geometry of
! the original cube (NCUBE=0, NOVERCUBE=1, IOPTCUBE=0, IROTCUBE=0; COMMON
! block BLKRSSCUBE, see RSSCUBE_STATUS). To be used when a
! new image that is not an RSS image with the slice geometry of a previous
! one is stored in the buffer. With NBUFF=0, all the buffers are cleared.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer (1 to NMAXBUFF), or 0 for all the buffers.
!------------------------------------------------------------------------------
        SUBROUTINE SLICES_CLEAR(NBUFF)
        IMPLICIT NONE
        INTEGER NBUFF
!
        INCLUDE 'dimensions.inc'
!
        INTEGER N1,N2
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
!------------------------------------------------------------------------------
        IF(NBUFF.EQ.0)THEN
          N1=1
          N2=NMAXBUFF
        ELSE
          N1=NBUFF
          N2=NBUFF
        END IF
        NSLICEPIX(N1:N2)=0
        ISLICEAXIS(N1:N2)=2
        SLICE0(N1:N2)=0.5
        NCUBE(:,N1:N2)=0
        NOVERCUBE(N1:N2)=1
        IOPTCUBE(N1:N2)=0
        IROTCUBE(N1:N2)=0
        END
