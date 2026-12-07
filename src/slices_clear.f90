!------------------------------------------------------------------------------
! SUBROUTINE SLICES_CLEAR(NBUFF)
!
! Remove the slice information of buffer NBUFF (NSLICEPIX=0, ISLICEAXIS=2,
! SLICE0=0.5; COMMON block BLKSLICES, see SLICES_COPY) and the geometry of
! the original cube (NCUBE=0, NOVERCUBE=1, IOPTCUBE=0, IROTCUBE=0; COMMON
! block BLKRSSCUBE, see RSSCUBE_STATUS), and the numbering of the slices
! (NSLICES=0, ISLICE1=1, ISLICEDIR=1; COMMON block BLKSLICENUM), and mark
! the buffer as not containing a MEGARA LCB RSS image (LMEGARA=.FALSE.;
! COMMON block BLKMEGARA, see MEGARA_FIBERS), and remove the slice IDs of
! a FRIDA RSS image (LSLCID=.FALSE.; COMMON block BLKSLCID, see
! FRIDA_RSS). To be used when a new image
! that is not an RSS image with the slice geometry (or the fibres) of a
! previous one is stored in the buffer. With NBUFF=0, all the buffers are
! cleared.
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
        INCLUDE 'megara.inc'
        INCLUDE 'frida.inc'
!
        INTEGER N1,N2
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        INTEGER NSLICES(NMAXBUFF),ISLICE1(NMAXBUFF),ISLICEDIR(NMAXBUFF)
        COMMON/BLKSLICENUM/NSLICES,ISLICE1,ISLICEDIR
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
        NSLICES(N1:N2)=0
        ISLICE1(N1:N2)=1
        ISLICEDIR(N1:N2)=1
        LMEGARA(N1:N2)=.FALSE.
        LSLCID(N1:N2)=.FALSE.
        END
