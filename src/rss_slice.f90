!------------------------------------------------------------------------------
! INTEGER FUNCTION RSS_SLICE(NBUFF,IS)
!
! Return the slice of the RSS image in buffer NBUFF (band of NSLICEPIX
! rows of the image as built or read by SLEEFITS, 1 for the first rows)
! that contains the IFU slice IS (IS-th slice in the reconstructed cube or
! IFU image, 1 on the left).
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer (1 to NMAXBUFF).
! IS : INTEGER
!     IFU slice (1-based).
!
! Returns
! -------
! RSS_SLICE : INTEGER
!     NN such that ISLCID(NN,NBUFF)=IS when the buffer has slice IDs
!     (LSLCID(NBUFF) in the COMMON block BLKSLCID, FRIDA RSS images read
!     as 2D images, see FRIDA_RSS); otherwise (RSS images built from a
!     cube, whose slices are in IFU order) IS. If IS is not found among
!     the slice IDs, IS is returned.
!------------------------------------------------------------------------------
        INTEGER FUNCTION RSS_SLICE(NBUFF,IS)
        IMPLICIT NONE
        INTEGER NBUFF,IS
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'frida.inc'
!
        INTEGER NN
!------------------------------------------------------------------------------
        RSS_SLICE=IS
        IF((NBUFF.LT.1).OR.(NBUFF.GT.NMAXBUFF)) RETURN
        IF(.NOT.LSLCID(NBUFF)) RETURN
        DO NN=1,NSLCIDFRIDA
          IF(ISLCID(NN,NBUFF).EQ.IS)THEN
            RSS_SLICE=NN
            RETURN
          END IF
        END DO
        END
