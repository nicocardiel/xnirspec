!------------------------------------------------------------------------------
! INTEGER FUNCTION RSSCUBE_STATUS(NBUFF)
!
! Tell whether buffer NBUFF contains a 2D RSS image obtained from a 3D cube
! (see SLEEFITS) or a FRIDA RSS image read as a 2D image (see FRIDA_RSS)
! and, in that case, whether the cube can be built from it (see SESCRCUBE;
! for FRIDA RSS images, with the slices in IFU order).
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer (1 to NMAXBUFF).
!
! Returns
! -------
! RSSCUBE_STATUS : INTEGER
!     0 if the buffer does not contain an RSS image (no slices, NSLICEPIX=0
!     in the COMMON block BLKSLICES); 1 if it contains an RSS image but the
!     cube cannot be built; 2 if the cube can be built.
!
! Notes
! -----
! The geometry of the original cube is stored in the COMMON block
! BLKRSSCUBE: NCUBE(1:3,NBUFF) (NAXIS1, NAXIS2 and NAXIS3 of the cube; 0
! when the RSS image has been shifted or reversed since it was read, see
! SLICES_SHIFT and SLICES_FLIP), NOVERCUBE (oversampling_slice_width),
! IOPTCUBE (RSS option, -2 or -3) and IROTCUBE (IROTATE used when reading).
! The cube can be rebuilt only if, in addition, the buffer has exactly the
! dimensions of the RSS image: NAXIS3 x (NAXIS1*NAXIS2/NOVERCUBE), or the
! transposed ones when IROTCUBE is +-90 or +-270 (so a cropped or resized
! image cannot be saved as a cube).
!------------------------------------------------------------------------------
        INTEGER FUNCTION RSSCUBE_STATUS(NBUFF)
        IMPLICIT NONE
        INTEGER NBUFF
!
        INCLUDE 'dimensions.inc'
!
        INTEGER NXRSS,NYRSS
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
!------------------------------------------------------------------------------
        RSSCUBE_STATUS=0
        IF(NSLICEPIX(NBUFF).LE.0) RETURN
        RSSCUBE_STATUS=1
        IF(ANY(NCUBE(:,NBUFF).LE.0)) RETURN
        IF(NOVERCUBE(NBUFF).LE.0) RETURN
        IF((IOPTCUBE(NBUFF).NE.-2).AND.(IOPTCUBE(NBUFF).NE.-3)) RETURN
! dimensions of the (unrotated) RSS image
        NXRSS=NCUBE(3,NBUFF)
        NYRSS=NCUBE(1,NBUFF)*NCUBE(2,NBUFF)/NOVERCUBE(NBUFF)
        IF((IROTCUBE(NBUFF).EQ.90).OR.(IROTCUBE(NBUFF).EQ.-90).OR. &
         (IROTCUBE(NBUFF).EQ.270).OR.(IROTCUBE(NBUFF).EQ.-270))THEN
          IF((NAXIS(1,NBUFF).NE.NYRSS).OR.(NAXIS(2,NBUFF).NE.NXRSS)) RETURN
        ELSE
          IF((NAXIS(1,NBUFF).NE.NXRSS).OR.(NAXIS(2,NBUFF).NE.NYRSS)) RETURN
        END IF
        RSSCUBE_STATUS=2
        END
