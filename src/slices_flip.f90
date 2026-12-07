!------------------------------------------------------------------------------
! SUBROUTINE SLICES_FLIP(NBUFF,IAXIS,N1,N2)
!
! Update the slice information of buffer NBUFF (COMMON block BLKSLICES, see
! SLICES_COPY) after reversing the pixels N1 to N2 (1-based) along axis
! IAXIS (1: X, 2: Y): pixel I (N1 <= I <= N2) is now at N1+N2-I. Nothing is
! done if the buffer has no slices. Otherwise, the original cube is marked
! as not rebuildable (NCUBE=0 in the COMMON block BLKRSSCUBE, see
! RSSCUBE_STATUS), and the boundaries are updated if IAXIS is the slice
! axis. A flip along Y also marks the buffer as not containing a MEGARA
! LCB RSS image (LMEGARA=.FALSE.; COMMON block BLKMEGARA, see
! MEGARA_FIBERS), since its rows are no longer its fibres.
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
! no longer periodic, and the slice information is removed. The numbering
! of the slices (COMMON block BLKSLICENUM, see SLICES_COPY) is reversed:
! with SLICE0'=N1+N2-SLICE0, the new band M is the old band K=-M-1, so
! ISLICE1'=ISLICE1-ISLICEDIR and ISLICEDIR'=-ISLICEDIR (and ISLICE1 is
! corrected when SLICE0 is brought back to [0.5,NSLICEPIX+0.5), as in
! SLICES_SHIFT).
!------------------------------------------------------------------------------
        SUBROUTINE SLICES_FLIP(NBUFF,IAXIS,N1,N2)
        IMPLICIT NONE
        INTEGER NBUFF,IAXIS,N1,N2
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        INTEGER NAXIS(2,NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        COMMON/BLKNAXIS/NAXIS
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        INTEGER NSLICES(NMAXBUFF),ISLICE1(NMAXBUFF),ISLICEDIR(NMAXBUFF)
        COMMON/BLKSLICENUM/NSLICES,ISLICE1,ISLICEDIR
!
        INTEGER Q
        REAL SNEW
!------------------------------------------------------------------------------
        IF(IAXIS.EQ.2) LMEGARA(NBUFF)=.FALSE.
        IF(NSLICEPIX(NBUFF).LE.0) RETURN
        NCUBE(:,NBUFF)=0
        IF(IAXIS.NE.ISLICEAXIS(NBUFF)) RETURN
        IF((N1.EQ.1).AND.(N2.EQ.NAXIS(IAXIS,NBUFF)))THEN
          SLICE0(NBUFF)=REAL(N1+N2)-SLICE0(NBUFF)
          ISLICE1(NBUFF)=ISLICE1(NBUFF)-ISLICEDIR(NBUFF)
          ISLICEDIR(NBUFF)=-ISLICEDIR(NBUFF)
          SNEW=0.5+MODULO(SLICE0(NBUFF)-0.5,REAL(NSLICEPIX(NBUFF)))
          Q=NINT((SLICE0(NBUFF)-SNEW)/REAL(NSLICEPIX(NBUFF)))
          SLICE0(NBUFF)=SNEW
          ISLICE1(NBUFF)=ISLICE1(NBUFF)-ISLICEDIR(NBUFF)*Q
        ELSE
          CALL SLICES_CLEAR(NBUFF)
        END IF
        END
