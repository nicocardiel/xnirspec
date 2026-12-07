!------------------------------------------------------------------------------
! SUBROUTINE SESCRCUBE(FITSFILE,NBUFF,LERR,LOK)
!
! Rebuild the 3D cube from which the 2D RSS image of buffer NBUFF was
! obtained (see SLEEFITS) and write it in the FITS file FITSFILE
! (BITPIX=-32, NAXIS1, NAXIS2 and NAXIS3 of the original cube).
!
! Parameters
! ----------
! FITSFILE : CHARACTER*(*)
!     Output file name (it must not exist).
! NBUFF : INTEGER
!     Buffer (1 to NMAXBUFF) with the RSS image. RSSCUBE_STATUS(NBUFF) must
!     be 2 (otherwise nothing is written).
! LERR : LOGICAL
!     .TRUE. if the buffer contains errors (see Notes).
!
! Returns
! -------
! LOK : LOGICAL
!     .TRUE. if the file has been written.
!
! Notes
! -----
! The rotation applied when reading (IROTCUBE) is undone first, so that
! RSS(K,IY) (1-based; K along NAXIS3 of the cube, IY the row of the RSS
! image) is the image as built by SLEEFITS. Then, with N the
! oversampling_slice_width (NOVERCUBE) and NC1, NC2 the dimensions of the
! cube along NAXIS1 and NAXIS2 (integer divisions):
!
! - option -2 (slices parallel to NAXIS2): CUBE(J,I,K) = RSS(K,IY) * F,
!   with IY=(NN-1)*NC2+I, where NN=RSS_SLICE(NBUFF,(J-1)/N+1) is the RSS
!   slice that holds the IFU slice (J-1)/N+1: the same slice for RSS
!   images built from a cube (IY=((J-1)/N)*NC2+I), or the one given by the
!   slice IDs of a FRIDA RSS image read as a 2D image (see FRIDA_RSS), so
!   that the cube has its slices in IFU order;
! - option -3 (slices parallel to NAXIS1): CUBE(J,I,K) = RSS(K,IY) * F,
!   with IY=((I-1)/N)*NC1+J;
!
! where F=1/N for data (the N cube pixels of each RSS pixel add up to the
! RSS value, so that reading the cube again as RSS gives back the buffer),
! and F=1/SQRT(N) for errors (LERR; N independent pixels with the same
! error, whose quadratic sum is the RSS error). With N=1 the cube is
! recovered exactly.
!
! The wavelength calibration of the buffer (LWAVECAL, CRPIX1, CRVAL1,
! CDELT1, CTYPE1, CUNIT1), which refers to the X axis of the unrotated RSS
! image, is written as CTYPE3 ('WAVE' if blank), CUNIT3 (if not blank),
! CRPIX3, CRVAL3 and CDELT3; with IROTCUBE=+-180, the reversal of the X
! axis applied by SLEEFITS is undone. No other keywords of the original
! cube are written.
!------------------------------------------------------------------------------
        SUBROUTINE SESCRCUBE(FITSFILE,NBUFF,LERR,LOK)
        USE Dynamic_Array_IMAGEN
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        CHARACTER*(*) FITSFILE
        INTEGER NBUFF
        LOGICAL LERR
        LOGICAL LOK
!
        INCLUDE 'dimensions.inc'
!
        INTEGER IUNIT
        PARAMETER (IUNIT=82)            !as SESCRFITS (never open at once)
        INTEGER NDECIMALS
        PARAMETER (NDECIMALS=8) !E format with 9 significant digits (REAL*4)
!
        INTEGER RSSCUBE_STATUS
        INTEGER RSS_SLICE
!
        INTEGER I,J,K,IY,KX,JB,IB
        INTEGER NC1,NC2,NC3,NOVER,NXRSS,NYRSS,IROT
        INTEGER ISTATUS,FIRSTPIX
        INTEGER NAXES(3)
        REAL FACTOR
        REAL CRPIX3,CDELT3
        REAL, ALLOCATABLE :: ROW(:)
        INTEGER, ALLOCATABLE :: NNJ(:)      !RSS slice of each NAXIS1 pixel
        CHARACTER*20 CTYPE3
! global variables (COMMONs)
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        REAL CRPIX1(NMAXBUFF),CRVAL1(NMAXBUFF),CDELT1(NMAXBUFF)
        LOGICAL LWAVECAL(NMAXBUFF)
        CHARACTER*20 CTYPE1(NMAXBUFF),CUNIT1(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        COMMON/BLKWAVECAL1/CRPIX1,CRVAL1,CDELT1
        COMMON/BLKWAVECAL2/LWAVECAL
        COMMON/BLKWAVECAL3/CTYPE1,CUNIT1
!------------------------------------------------------------------------------
        LOK=.FALSE.
        IF(RSSCUBE_STATUS(NBUFF).NE.2)THEN
          WRITE(*,101) 'ERROR: the 3D cube cannot be rebuilt from this buffer'
          RETURN
        END IF
        NC1=NCUBE(1,NBUFF)
        NC2=NCUBE(2,NBUFF)
        NC3=NCUBE(3,NBUFF)
        NOVER=NOVERCUBE(NBUFF)
        IROT=IROTCUBE(NBUFF)
        NXRSS=NC3
        NYRSS=NC1*NC2/NOVER
        IF(LERR)THEN
          FACTOR=1.0/SQRT(REAL(NOVER))
        ELSE
          FACTOR=1.0/REAL(NOVER)
        END IF
!
        ISTATUS=0
        CALL FTINIT(IUNIT,FITSFILE,1,ISTATUS)
        NAXES(1)=NC1
        NAXES(2)=NC2
        NAXES(3)=NC3
        CALL FTPHPR(IUNIT,.TRUE.,-32,3,NAXES,0,1,.FALSE.,ISTATUS)
! wavelength calibration along NAXIS3 (only for IROTATE=0 or +-180: with
! +-90 or +-270 SLEEFITS discards it, since NAXIS1 is not the X axis)
        IF(LWAVECAL(NBUFF).AND. &
         ((IROT.EQ.0).OR.(IROT.EQ.180).OR.(IROT.EQ.-180)))THEN
          IF((IROT.EQ.180).OR.(IROT.EQ.-180))THEN
            CRPIX3=REAL(NC3)-CRPIX1(NBUFF)+1.0
            CDELT3=-CDELT1(NBUFF)
          ELSE
            CRPIX3=CRPIX1(NBUFF)
            CDELT3=CDELT1(NBUFF)
          END IF
          CTYPE3=CTYPE1(NBUFF)
          IF(LEN_TRIM(CTYPE3).EQ.0) CTYPE3='WAVE'
          CALL FTPKYS(IUNIT,'CTYPE3',CTYPE3,'axis type',ISTATUS)
          IF(LEN_TRIM(CUNIT1(NBUFF)).GT.0)THEN
            CALL FTPKYS(IUNIT,'CUNIT3',CUNIT1(NBUFF),'axis units',ISTATUS)
          END IF
          CALL FTPKYE(IUNIT,'CRPIX3',CRPIX3,NDECIMALS,'reference pixel', &
           ISTATUS)
          CALL FTPKYE(IUNIT,'CRVAL3',CRVAL1(NBUFF),NDECIMALS, &
           'value at reference pixel',ISTATUS)
          CALL FTPKYE(IUNIT,'CDELT3',CDELT3,NDECIMALS,'increment per pixel', &
           ISTATUS)
        END IF
! data, written row by row (NAXIS1 values for each I and K)
        ALLOCATE(ROW(NC1))
! option -2: RSS slice that holds the cube pixels J along NAXIS1
        ALLOCATE(NNJ(NC1))
        DO J=1,NC1
          NNJ(J)=RSS_SLICE(NBUFF,(J-1)/NOVER+1)
        END DO
        DO K=1,NC3
          DO I=1,NC2
            DO J=1,NC1
              IF(IOPTCUBE(NBUFF).EQ.-2)THEN
                IY=(NNJ(J)-1)*NC2+I
              ELSE
                IY=((I-1)/NOVER)*NC1+J
              END IF
! pixel (KX,IY) of the unrotated RSS image is pixel (JB,IB) of the buffer
! (inverse of the rotations applied by SLEEFITS)
              KX=K
              IF((IROT.EQ.90).OR.(IROT.EQ.-270))THEN
                JB=NYRSS-IY+1
                IB=KX
              ELSEIF((IROT.EQ.180).OR.(IROT.EQ.-180))THEN
                JB=NXRSS-KX+1
                IB=NYRSS-IY+1
              ELSEIF((IROT.EQ.270).OR.(IROT.EQ.-90))THEN
                JB=IY
                IB=NXRSS-KX+1
              ELSE
                JB=KX
                IB=IY
              END IF
              ROW(J)=IMAGEN(JB,IB,NBUFF)*FACTOR
            END DO
            FIRSTPIX=(K-1)*NC1*NC2+(I-1)*NC1+1
            CALL FTPPRE(IUNIT,1,FIRSTPIX,NC1,ROW,ISTATUS)
          END DO
        END DO
        DEALLOCATE(ROW,NNJ)
        CALL FTCLOS(IUNIT,ISTATUS)
        IF(ISTATUS.GT.0)THEN
          CALL PRINTERROR(ISTATUS)
        ELSE
          LOK=.TRUE.
        END IF
!------------------------------------------------------------------------------
101     FORMAT(A)
        END
