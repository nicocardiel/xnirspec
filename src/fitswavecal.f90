!------------------------------------------------------------------------------
! SUBROUTINE FITSWAVECAL(IUNIT,IAXIS,LWAVE,CRPIX1,CRVAL1,CDELT1,CTYPE1,
!                        CUNIT1)
!
! Read the linear wavelength calibration along the axis IAXIS (n) from the
! header of the current HDU of a FITS file already opened with CFITSIO. The
! axis is considered to be wavelength calibrated (LWAVE=.TRUE.) only if:
!
! - CRVALn is present;
! - CDELTn is present (or, if not, CDn_n) and is not zero;
! - CTYPEn is a linear wavelength axis (see WAVECTYPE).
!
! CRPIXn defaults to 1.0 if absent. If CRVALn and CDELTn (or CDn_n) are
! present but the calibration is rejected, a warning is displayed. The
! CFITSIO status of the caller is not modified (missing keywords are not
! errors).
!
! Parameters
! ----------
! IUNIT : INTEGER
!     CFITSIO unit number of the open file.
! IAXIS : INTEGER
!     Axis number (1-based, as in the FITS keywords): 1 for images, 3 for
!     the spectral axis of a data cube converted into an RSS image.
!
! Returns
! -------
! LWAVE : LOGICAL
!     .TRUE. if the image is wavelength calibrated.
! CRPIX1, CRVAL1, CDELT1 : REAL
!     Values of CRPIXn, CRVALn and CDELTn (or CDn_n): the wavelength of
!     pixel P (1-based) along the axis is CRVAL1+(P-CRPIX1)*CDELT1. If
!     LWAVE is .FALSE., CRPIX1=1 and CRVAL1=CDELT1=0.
! CTYPE1, CUNIT1 : CHARACTER*(*)
!     Values of CTYPEn and CUNITn (blank if absent).
!------------------------------------------------------------------------------
        SUBROUTINE FITSWAVECAL(IUNIT,IAXIS,LWAVE,CRPIX1,CRVAL1,CDELT1, &
         CTYPE1,CUNIT1)
        IMPLICIT NONE
        INTEGER IUNIT
        INTEGER IAXIS
        LOGICAL LWAVE
        REAL CRPIX1,CRVAL1,CDELT1
        CHARACTER*(*) CTYPE1,CUNIT1
!
        LOGICAL WAVECTYPE
!
        INTEGER ISTATUS
        CHARACTER*72 COMMENT
        CHARACTER*8 CKEYDELT
        CHARACTER*8 CKEYTYPE
        CHARACTER*1 CN
        LOGICAL LCRVAL,LCDELT
!------------------------------------------------------------------------------
        LWAVE=.FALSE.
        WRITE(CN,'(I1)') IAXIS                             !axis number 1..9
        CKEYTYPE='CTYPE'//CN
! each keyword is read with its own status (a missing keyword sets it to
! KEY_NO_EXIST, which must not affect the following calls)
        ISTATUS=0
        CALL FTGKYS(IUNIT,CKEYTYPE,CTYPE1,COMMENT,ISTATUS)
        IF(ISTATUS.NE.0) CTYPE1=' '
        ISTATUS=0
        CALL FTGKYS(IUNIT,'CUNIT'//CN,CUNIT1,COMMENT,ISTATUS)
        IF(ISTATUS.NE.0) CUNIT1=' '
        ISTATUS=0
        CALL FTGKYE(IUNIT,'CRPIX'//CN,CRPIX1,COMMENT,ISTATUS)
        IF(ISTATUS.NE.0) CRPIX1=1.0
        ISTATUS=0
        CALL FTGKYE(IUNIT,'CRVAL'//CN,CRVAL1,COMMENT,ISTATUS)
        LCRVAL=(ISTATUS.EQ.0)
        ISTATUS=0
        CKEYDELT='CDELT'//CN
        CALL FTGKYE(IUNIT,CKEYDELT,CDELT1,COMMENT,ISTATUS)
        IF(ISTATUS.NE.0)THEN
          ISTATUS=0
          CKEYDELT='CD'//CN//'_'//CN
          CALL FTGKYE(IUNIT,CKEYDELT,CDELT1,COMMENT,ISTATUS)
        END IF
        LCDELT=(ISTATUS.EQ.0)
!
        IF(LCRVAL.AND.LCDELT)THEN
          IF(CDELT1.EQ.0.0)THEN
            WRITE(*,'(A)') 'WARNING: wavelength calibration ignored: '// &
             TRIM(CKEYDELT)//' = 0'
          ELSEIF(LEN_TRIM(CTYPE1).EQ.0)THEN
            WRITE(*,'(A)') 'WARNING: wavelength calibration ignored: '// &
             TRIM(CKEYTYPE)//' not found (expected WAVE, AWAV, '// &
             'WAVELENGTH or LAMBDA)'
          ELSEIF(.NOT.WAVECTYPE(CTYPE1))THEN
            WRITE(*,'(A)') 'WARNING: wavelength calibration ignored: '// &
             TRIM(CKEYTYPE)//' = '''//TRIM(CTYPE1)//''' is not a linear '// &
             'wavelength axis (WAVE, AWAV, WAVELENGTH, LAMBDA)'
          ELSE
            LWAVE=.TRUE.
          END IF
        END IF
        IF(.NOT.LWAVE)THEN
          CRPIX1=1.0
          CRVAL1=0.0
          CDELT1=0.0
        END IF
        END
