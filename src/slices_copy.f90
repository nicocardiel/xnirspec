!------------------------------------------------------------------------------
! SUBROUTINE SLICES_COPY(NFROM,NTO)
!
! Copy the slice information of buffer NFROM (NSLICEPIX, ISLICEAXIS and
! SLICE0, in the COMMON block BLKSLICES) to buffer NTO, together with the
! geometry of the original cube of an RSS image (COMMON block BLKRSSCUBE,
! see RSSCUBE_STATUS) and the numbering of the slices (COMMON block
! BLKSLICENUM), and the fibres of a MEGARA LCB RSS image (COMMON blocks
! BLKMEGARA and BLKMEGARAU, see MEGARA_FIBERS), and the slice IDs of a
! FRIDA RSS image (COMMON block BLKSLCID, see FRIDA_RSS). To be used when
! a new image is stored in
! buffer NTO with the same pixel geometry as the image in buffer NFROM.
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
! image has no slices. The band between the boundaries K and K+1
! (SLICE0+K*NSLICEPIX to SLICE0+(K+1)*NSLICEPIX) is slice number
! ISLICE1+ISLICEDIR*K of the original cube, which has NSLICES slices
! (numbers outside 1 to NSLICES correspond to bands without data, e.g.
! after a shift).
!------------------------------------------------------------------------------
        SUBROUTINE SLICES_COPY(NFROM,NTO)
        IMPLICIT NONE
        INTEGER NFROM,NTO
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
        INCLUDE 'frida.inc'
!
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        INTEGER NSLICES(NMAXBUFF),ISLICE1(NMAXBUFF),ISLICEDIR(NMAXBUFF)
        COMMON/BLKSLICENUM/NSLICES,ISLICE1,ISLICEDIR
!------------------------------------------------------------------------------
        IF(NFROM.EQ.NTO) RETURN
        NSLICEPIX(NTO)=NSLICEPIX(NFROM)
        ISLICEAXIS(NTO)=ISLICEAXIS(NFROM)
        SLICE0(NTO)=SLICE0(NFROM)
        NCUBE(:,NTO)=NCUBE(:,NFROM)
        NOVERCUBE(NTO)=NOVERCUBE(NFROM)
        IOPTCUBE(NTO)=IOPTCUBE(NFROM)
        IROTCUBE(NTO)=IROTCUBE(NFROM)
        NSLICES(NTO)=NSLICES(NFROM)
        ISLICE1(NTO)=ISLICE1(NFROM)
        ISLICEDIR(NTO)=ISLICEDIR(NFROM)
        LMEGARA(NTO)=LMEGARA(NFROM)
        LSLCID(NTO)=LSLCID(NFROM)
        ISLCID(:,NTO)=ISLCID(:,NFROM)
        XFIB(:,NTO)=XFIB(:,NFROM)
        YFIB(:,NTO)=YFIB(:,NFROM)
        IFIBFLAG(:,NTO)=IFIBFLAG(:,NFROM)
        HEXSIZE(NTO)=HEXSIZE(NFROM)
        CFIBUNIT(NTO)=CFIBUNIT(NFROM)
        END
