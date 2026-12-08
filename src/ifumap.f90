!------------------------------------------------------------------------------
! SUBROUTINE IFUMAP(NBUFF,SY,NC1,NC2,FIFU)
!
! Arrange one value per row of the RSS image in buffer NBUFF (e.g. the [y]
! cut profile computed by YCUT, or its error computed by YCUTERR) as a
! spatial image with the NAXIS1 x NAXIS2 dimensions of the original cube.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer with an RSS image (IFU_AVAILABLE(NBUFF) must be .TRUE.): its
!     geometry (COMMON block BLKRSSCUBE and slice IDs, see RSS_SLICE) gives
!     the row of each spatial pixel.
! SY : REAL array (NYMAX)
!     Value of each row of the buffer (1-based).
! NC1, NC2 : INTEGER
!     Dimensions of FIFU: they must be NAXIS1 and NAXIS2 of the original
!     cube (NCUBE(1:2,NBUFF) in the COMMON block BLKRSSCUBE).
!
! Returns
! -------
! FIFU : REAL array (NC1,NC2)
!     FIFU(J,I) is SY of the row of the buffer that contains the spatial
!     pixel (J,I) of the cube.
!
! Notes
! -----
! The row is found with the same index mapping used by SLEEFITS to build
! the RSS image (N = oversampling_slice_width, integer divisions):
! IY=((J-1)/N)*NC2+I for option -2 and IY=((I-1)/N)*NC1+J for option -3.
! For option -2, the RSS slice (J-1)/N+1 is replaced by the RSS slice
! that holds that IFU slice (RSS_SLICE), which differs for FRIDA RSS
! images read as 2D images, whose slices are ordered by their slice IDs
! (see FRIDA_RSS): IY=(RSS_SLICE(NBUFF,(J-1)/N+1)-1)*NC2+I.
! With IROTATE=+-180 the rows of the buffer are reversed (row NYRSS-IY+1,
! where NYRSS is the number of rows). The N pixels of each slice get the
! same value (not divided by N).
!------------------------------------------------------------------------------
        SUBROUTINE IFUMAP(NBUFF,SY,NC1,NC2,FIFU)
        IMPLICIT NONE
!
        INCLUDE 'dimensions.inc'
!
        INTEGER NBUFF,NC1,NC2
        REAL SY(NYMAX)
        REAL FIFU(NC1,NC2)
!
        INTEGER RSS_SLICE
!
        INTEGER I,J,IY,NOVER,NYRSS
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
!------------------------------------------------------------------------------
        NOVER=NOVERCUBE(NBUFF)
        NYRSS=NC1*NC2/NOVER
        DO I=1,NC2
          DO J=1,NC1
            IF(IOPTCUBE(NBUFF).EQ.-2)THEN
              IY=(RSS_SLICE(NBUFF,(J-1)/NOVER+1)-1)*NC2+I
            ELSE
              IY=((I-1)/NOVER)*NC1+J
            END IF
            IF((IROTCUBE(NBUFF).EQ.180).OR.(IROTCUBE(NBUFF).EQ.-180))THEN
              IY=NYRSS-IY+1
            END IF
            FIFU(J,I)=SY(IY)
          END DO
        END DO
        END
