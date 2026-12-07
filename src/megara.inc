! Fibre information of the MEGARA LCB RSS images of each buffer (set by
! MEGARA_FIBERS; propagated by SLICES_COPY, SLICES_CLEAR, SLICES_SHIFT and
! SLICES_FLIP). Must be included after 'dimensions.inc' (NMAXBUFF).
! LMEGARA(NBUFF): .TRUE. if buffer NBUFF contains a MEGARA LCB RSS image
!   whose row K is fibre K (K=1,...,NFIBMEGARA).
! XFIB(K,NBUFF), YFIB(K,NBUFF): position of fibre K in the focal plane
!   (keywords FIBnnn_X, FIBnnn_Y of the FIBERS extension), in units
!   CFIBUNIT(NBUFF): arcsec when FUNIT is mm and the plate scale PSCALE
!   (arcsec/mm) is available, or when FUNIT is arcsec; otherwise FUNIT.
! IFIBFLAG(K,NBUFF): 0 for sky fibres (not displayed), 1 for valid fibres,
!   2 for inactive or invalid fibres (displayed as outlines).
! HEXSIZE(NBUFF): distance between the flat sides of the hexagons (minimum
!   distance between the centres of the displayed fibres; units
!   CFIBUNIT).
        INTEGER NFIBMEGARA
        PARAMETER (NFIBMEGARA=623)
        LOGICAL LMEGARA(NMAXBUFF)
        REAL XFIB(NFIBMEGARA,NMAXBUFF),YFIB(NFIBMEGARA,NMAXBUFF)
        INTEGER IFIBFLAG(NFIBMEGARA,NMAXBUFF)
        REAL HEXSIZE(NMAXBUFF)
        COMMON/BLKMEGARA/LMEGARA,XFIB,YFIB,IFIBFLAG,HEXSIZE
        CHARACTER*8 CFIBUNIT(NMAXBUFF)
        COMMON/BLKMEGARAU/CFIBUNIT
