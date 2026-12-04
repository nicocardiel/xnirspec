!------------------------------------------------------------------------------
! SUBROUTINE SLICES_COPY(NFROM,NTO)
!
! Copy the slice information of buffer NFROM (NSLICEPIX, ISLICEAXIS and
! SLICE0, in the COMMON block BLKSLICES) to buffer NTO, together with the
! geometry of the original cube of an RSS image (COMMON block BLKRSSCUBE,
! see RSSCUBE_STATUS). To be used when a new image is stored in buffer NTO
! with the same pixel geometry as the image in buffer NFROM.
!
! Parameters
! ----------
! NFROM, NTO : INTEGER
!     Source and destination buffers (1 to NMAXBUFF).
!
! Notes
! -----
! The slice information describes the boundaries between the slices of a
! 2D RSS image obtained from a 3D cube (see SLEEFITS): the boundaries are
! at the coordinates SLICE0+K*NSLICEPIX (K integer) along the axis
! ISLICEAXIS (1: X, vertical lines; 2: Y, horizontal lines), with pixel I
! spanning the coordinates I-0.5 to I+0.5. NSLICEPIX=0 means that the
! image has no slices.
!------------------------------------------------------------------------------
        SUBROUTINE SLICES_COPY(NFROM,NTO)
        IMPLICIT NONE
        INTEGER NFROM,NTO
!
        INCLUDE 'dimensions.inc'
!
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
!------------------------------------------------------------------------------
        IF(NFROM.EQ.NTO) RETURN
        NSLICEPIX(NTO)=NSLICEPIX(NFROM)
        ISLICEAXIS(NTO)=ISLICEAXIS(NFROM)
        SLICE0(NTO)=SLICE0(NFROM)
        NCUBE(:,NTO)=NCUBE(:,NFROM)
        NOVERCUBE(NTO)=NOVERCUBE(NFROM)
        IOPTCUBE(NTO)=IOPTCUBE(NFROM)
        IROTCUBE(NTO)=IROTCUBE(NFROM)
        END
