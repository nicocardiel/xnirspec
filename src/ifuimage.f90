!------------------------------------------------------------------------------
! SUBROUTINE IFUIMAGE(NBUFF,J1,J2,NC1,NC2,FIFU)
!
! Compute the IFU reconstruction of the RSS image in buffer NBUFF for the
! columns (wavelengths) J1 to J2: a spatial image with the NAXIS1 x NAXIS2
! dimensions of the original cube.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer with an RSS image (IFU_AVAILABLE(NBUFF) must be .TRUE.).
! J1, J2 : INTEGER
!     First and last columns of the buffer (1-based; any order).
! NC1, NC2 : INTEGER
!     Dimensions of FIFU: they must be NAXIS1 and NAXIS2 of the original
!     cube (NCUBE(1:2,NBUFF) in the COMMON block BLKRSSCUBE).
!
! Returns
! -------
! FIFU : REAL array (NC1,NC2)
!     FIFU(J,I) is the mean of the columns J1 to J2 (as computed by YCUT,
!     i.e. the [y] cut profile) of the row of the buffer that contains the
!     spatial pixel (J,I) of the cube.
!
! Notes
! -----
! The row of each spatial pixel is found by IFUMAP (see there the index
! mapping, which follows SLEEFITS and the slice IDs of FRIDA RSS images).
! The N pixels of each slice (N = oversampling_slice_width) get the same
! mean value (not divided by N), so that the IFU image has the same scale
! as the RSS image and can be displayed with the same cuts.
!------------------------------------------------------------------------------
        SUBROUTINE IFUIMAGE(NBUFF,J1,J2,NC1,NC2,FIFU)
        IMPLICIT NONE
        INTEGER NBUFF,J1,J2,NC1,NC2
        REAL FIFU(NC1,NC2)
!
        INCLUDE 'dimensions.inc'
!
        REAL, SAVE :: SY(NYMAX)
!------------------------------------------------------------------------------
! mean of the columns J1 to J2 for each row of the buffer
        CALL YCUT(NBUFF,J1,J2,SY)
! value of the row that contains each spatial pixel
        CALL IFUMAP(NBUFF,SY,NC1,NC2,FIFU)
        END
