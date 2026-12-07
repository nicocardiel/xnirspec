!------------------------------------------------------------------------------
! SUBROUTINE SLICES_SHIFT(NBUFF,XSHIFT,YSHIFT)
!
! Update the slice information of buffer NBUFF (COMMON block BLKSLICES, see
! SLICES_COPY) after the image has been shifted: the original pixel (X,Y)
! is now at (X+XSHIFT,Y+YSHIFT). Nothing is done if the buffer has no
! slices. A non-zero shift also marks the original cube as not rebuildable
! (NCUBE=0 in the COMMON block BLKRSSCUBE, see RSSCUBE_STATUS), since the
! pixels no longer correspond to those of the cube. A non-zero shift along
! Y also marks the buffer as not containing a MEGARA LCB RSS image
! (LMEGARA=.FALSE.; COMMON block BLKMEGARA, see MEGARA_FIBERS), since its
! rows are no longer its fibres; a shift along X (wavelength) keeps it.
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
! periodic), to avoid an unbounded growth after many shifts. When it is
! moved by Q*NSLICEPIX, the index K of each band changes by Q, so ISLICE1
! (COMMON block BLKSLICENUM, see SLICES_COPY) is corrected to keep the
! original number of each slice.
!------------------------------------------------------------------------------
        SUBROUTINE SLICES_SHIFT(NBUFF,XSHIFT,YSHIFT)
        IMPLICIT NONE
        INTEGER NBUFF
        REAL XSHIFT,YSHIFT
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        INTEGER NSLICES(NMAXBUFF),ISLICE1(NMAXBUFF),ISLICEDIR(NMAXBUFF)
        COMMON/BLKSLICENUM/NSLICES,ISLICE1,ISLICEDIR
!
        INTEGER Q
        REAL SNEW
!------------------------------------------------------------------------------
        IF(YSHIFT.NE.0.0) LMEGARA(NBUFF)=.FALSE.
        IF(NSLICEPIX(NBUFF).LE.0) RETURN
        IF((XSHIFT.NE.0.0).OR.(YSHIFT.NE.0.0)) NCUBE(:,NBUFF)=0
        IF(ISLICEAXIS(NBUFF).EQ.1)THEN
          SLICE0(NBUFF)=SLICE0(NBUFF)+XSHIFT
        ELSE
          SLICE0(NBUFF)=SLICE0(NBUFF)+YSHIFT
        END IF
! boundary C=SLICE0+K*N=SNEW+(K+Q)*N: band K is now band K+Q
        SNEW=0.5+MODULO(SLICE0(NBUFF)-0.5,REAL(NSLICEPIX(NBUFF)))
        Q=NINT((SLICE0(NBUFF)-SNEW)/REAL(NSLICEPIX(NBUFF)))
        SLICE0(NBUFF)=SNEW
        ISLICE1(NBUFF)=ISLICE1(NBUFF)-ISLICEDIR(NBUFF)*Q
        END
