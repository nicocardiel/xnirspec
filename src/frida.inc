! Slice IDs of the FRIDA RSS images stored as 2D images (keywords SLCIDnn,
! read by FRIDA_RSS through SLEEFITS; propagated by SLICES_COPY and
! SLICES_CLEAR). Must be included after 'dimensions.inc' (NMAXBUFF).
! LSLCID(NBUFF): .TRUE. if the slices of the RSS image in buffer NBUFF are
!   not in IFU order, but in the order given by ISLCID.
! ISLCID(NN,NBUFF): slice ID (position in the IFU, 1 on the left) of the
!   RSS slice NN (NN=1,...,NSLCIDFRIDA; RSS slice 1 contains the first
!   rows of the image as read, with IROTATE=0). It is a permutation of
!   1,...,NSLCIDFRIDA.
        INTEGER NSLCIDFRIDA
        PARAMETER (NSLCIDFRIDA=30)
        LOGICAL LSLCID(NMAXBUFF)
        INTEGER ISLCID(NSLCIDFRIDA,NMAXBUFF)
        COMMON/BLKSLCID/LSLCID,ISLCID
