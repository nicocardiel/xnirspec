!------------------------------------------------------------------------------
! SUBROUTINE SESCRMEGCUBE(FITSFILE,NBDATA,NBGEOM,PIXSIZE,LFLUX,LQUAD,LOK)
!
! Build a 3D cube from the MEGARA LCB RSS image in buffer NBDATA, by
! resampling, at each wavelength (column of the buffer), the hexagons of
! the fibres onto a grid of square pixels, and write it in the FITS file
! FITSFILE (BITPIX=-32).
!
! Parameters
! ----------
! FITSFILE : CHARACTER*(*)
!     Output file name (it must not exist).
! NBDATA : INTEGER
!     Buffer (1 to NMAXBUFF) with the values: NAXIS2=NFIBMEGARA, row K is
!     fibre K, and each column is a wavelength.
! NBGEOM : INTEGER
!     Buffer with the fibre geometry (LMEGARA(NBGEOM) in the COMMON block
!     BLKMEGARA, see MEGARA_FIBERS) and the wavelength calibration: NBDATA
!     itself, or the data buffer when NBDATA is its error buffer.
! PIXSIZE : REAL
!     Pixel size, in the units of the fibre positions (CFIBUNIT(NBGEOM),
!     usually arcsec).
! LFLUX : LOGICAL
!     .TRUE. to conserve the flux, .FALSE. for surface brightness (see
!     MEGARA_RASTER).
! LQUAD : LOGICAL
!     .TRUE. for errors: the contributions of the fibres are added in
!     quadrature.
!
! Returns
! -------
! LOK : LOGICAL
!     .TRUE. if the file has been written.
!
! Notes
! -----
! Plane K of the cube (NAXIS3 = NAXIS1 of NBDATA) is what MEGARA_RASTER
! gives for the column K of the buffer: grid of MEGARA_GRID (pixel size
! PIXSIZE, aligned with fibre 614, covering the hexagons of all the
! displayed fibres) and exact overlaps between pixels and hexagons
! (method nn of convert_rss_cube in megaradrp). The weights
! (MEGARA_WEIGHTS) are computed once for all the planes. NAXIS1 increases
! with X and NAXIS2 with Y, as in the IFU plot (MEGARA_PLOT). Pixels
! outside the hexagons are 0.
!
! WCS: no celestial coordinates. Axes 1 and 2 are linear offsets in the
! focal plane (CTYPE1='XOFFSET', CTYPE2='YOFFSET', CUNIT = CFIBUNIT,
! CDELT = PIXSIZE, CRVAL = 0 at the origin of the fibre positions, close
! to the centre of the LCB). Axis 3 is the wavelength calibration of NBGEOM
! (LWAVECAL, CRPIX1, CRVAL1, CDELT1, CTYPE1, CUNIT1), written as CTYPE3
! ('WAVE' if blank), CUNIT3 (if not blank), CRPIX3, CRVAL3 and CDELT3, as
! in SESCRCUBE. COMMENT cards record the pixel size and the type of
! values.
!
! Nothing is written (LOK=.FALSE., with a message) if NBGEOM is not a
! MEGARA LCB RSS image, if NBDATA does not have NFIBMEGARA rows, if
! PIXSIZE is not positive, or if the grid is larger than NXMAX x NYMAX
! (as in IFU_TOBUFF).
!------------------------------------------------------------------------------
        SUBROUTINE SESCRMEGCUBE(FITSFILE,NBDATA,NBGEOM,PIXSIZE,LFLUX,LQUAD, &
         LOK)
        USE Dynamic_Array_IMAGEN
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        CHARACTER*(*) FITSFILE
        INTEGER NBDATA,NBGEOM
        REAL PIXSIZE
        LOGICAL LFLUX,LQUAD,LOK
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        INTEGER IUNIT
        PARAMETER (IUNIT=82)            !as SESCRFITS (never open at once)
        INTEGER NDECIMALS
        PARAMETER (NDECIMALS=8) !E format with 9 significant digits (REAL*4)
!
        INTEGER K,L,NX,NY,NC3,NW,NWMAX
        INTEGER ISTATUS,FIRSTPIX
        INTEGER NAXES(3)
        INTEGER KDUM(1),JDUM(1),IDUM(1)
        REAL WDUM(1)
        REAL X0,Y0,V
        CHARACTER*20 CTYPE3,CPIX
        INTEGER, ALLOCATABLE :: KW(:),JW(:),IW(:)
        REAL, ALLOCATABLE :: W(:),F(:,:)
! global variables (COMMONs)
        INTEGER NAXIS(2,NMAXBUFF)
        REAL CRPIX1(NMAXBUFF),CRVAL1(NMAXBUFF),CDELT1(NMAXBUFF)
        LOGICAL LWAVECAL(NMAXBUFF)
        CHARACTER*20 CTYPE1(NMAXBUFF),CUNIT1(NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKWAVECAL1/CRPIX1,CRVAL1,CDELT1
        COMMON/BLKWAVECAL2/LWAVECAL
        COMMON/BLKWAVECAL3/CTYPE1,CUNIT1
!------------------------------------------------------------------------------
        LOK=.FALSE.
        IF(.NOT.LMEGARA(NBGEOM))THEN
          WRITE(*,101) 'ERROR: no MEGARA LCB RSS image'
          RETURN
        END IF
        IF((NAXIS(2,NBDATA).NE.NFIBMEGARA).OR.(NAXIS(1,NBDATA).LT.1))THEN
          WRITE(*,'(A,I0,A)') 'ERROR: the buffer does not have ', &
           NFIBMEGARA,' rows (fibres)'
          RETURN
        END IF
        IF(.NOT.(PIXSIZE.GT.0.0))THEN
          WRITE(*,101) 'ERROR: the pixel size must be positive'
          RETURN
        END IF
        CALL MEGARA_GRID(NBGEOM,PIXSIZE,NX,NY,X0,Y0)
        IF((NX.LT.1).OR.(NY.LT.1))THEN
          WRITE(*,101) 'ERROR: no fibres to resample'
          RETURN
        END IF
        IF((NX.GT.NXMAX).OR.(NY.GT.NYMAX))THEN
          WRITE(*,'(A,I0,A,I0,A,I0,A,I0,A)') 'ERROR: the cube (',NX, &
           ' x ',NY,' pixels per plane) is larger than NXMAX x NYMAX (', &
           NXMAX,' x ',NYMAX,'): increase the pixel size'
          RETURN
        END IF
        NC3=NAXIS(1,NBDATA)
! weights (first call: upper limit of the number of entries)
        CALL MEGARA_WEIGHTS(NBGEOM,PIXSIZE,LFLUX,NX,NY,X0,Y0,0,NWMAX, &
         KDUM,JDUM,IDUM,WDUM)
        NWMAX=MAX(1,NWMAX)
        ALLOCATE(KW(NWMAX),JW(NWMAX),IW(NWMAX),W(NWMAX))
        CALL MEGARA_WEIGHTS(NBGEOM,PIXSIZE,LFLUX,NX,NY,X0,Y0,NWMAX,NW, &
         KW,JW,IW,W)
!------------------------------------------------------------------------------
        ISTATUS=0
        CALL FTINIT(IUNIT,FITSFILE,1,ISTATUS)
        NAXES(1)=NX
        NAXES(2)=NY
        NAXES(3)=NC3
        CALL FTPHPR(IUNIT,.TRUE.,-32,3,NAXES,0,1,.FALSE.,ISTATUS)
! spatial axes: offsets in the focal plane; the centre of pixel J is at
! X0+(J-1)*PIXSIZE, so X=0 at the (1-based) pixel 1-X0/PIXSIZE
        CALL FTPKYS(IUNIT,'CTYPE1','XOFFSET','axis type',ISTATUS)
        CALL FTPKYS(IUNIT,'CUNIT1',CFIBUNIT(NBGEOM),'axis units',ISTATUS)
        CALL FTPKYE(IUNIT,'CRPIX1',1.0-X0/PIXSIZE,NDECIMALS, &
         'reference pixel',ISTATUS)
        CALL FTPKYE(IUNIT,'CRVAL1',0.0,NDECIMALS, &
         'value at reference pixel',ISTATUS)
        CALL FTPKYE(IUNIT,'CDELT1',PIXSIZE,NDECIMALS, &
         'increment per pixel',ISTATUS)
        CALL FTPKYS(IUNIT,'CTYPE2','YOFFSET','axis type',ISTATUS)
        CALL FTPKYS(IUNIT,'CUNIT2',CFIBUNIT(NBGEOM),'axis units',ISTATUS)
        CALL FTPKYE(IUNIT,'CRPIX2',1.0-Y0/PIXSIZE,NDECIMALS, &
         'reference pixel',ISTATUS)
        CALL FTPKYE(IUNIT,'CRVAL2',0.0,NDECIMALS, &
         'value at reference pixel',ISTATUS)
        CALL FTPKYE(IUNIT,'CDELT2',PIXSIZE,NDECIMALS, &
         'increment per pixel',ISTATUS)
! wavelength calibration along NAXIS3
        IF(LWAVECAL(NBGEOM))THEN
          CTYPE3=CTYPE1(NBGEOM)
          IF(LEN_TRIM(CTYPE3).EQ.0) CTYPE3='WAVE'
          CALL FTPKYS(IUNIT,'CTYPE3',CTYPE3,'axis type',ISTATUS)
          IF(LEN_TRIM(CUNIT1(NBGEOM)).GT.0)THEN
            CALL FTPKYS(IUNIT,'CUNIT3',CUNIT1(NBGEOM),'axis units',ISTATUS)
          END IF
          CALL FTPKYE(IUNIT,'CRPIX3',CRPIX1(NBGEOM),NDECIMALS, &
           'reference pixel',ISTATUS)
          CALL FTPKYE(IUNIT,'CRVAL3',CRVAL1(NBGEOM),NDECIMALS, &
           'value at reference pixel',ISTATUS)
          CALL FTPKYE(IUNIT,'CDELT3',CDELT1(NBGEOM),NDECIMALS, &
           'increment per pixel',ISTATUS)
        END IF
        WRITE(CPIX,'(G14.6)') PIXSIZE
        CALL FTPCOM(IUNIT,'MEGARA LCB RSS image resampled onto square '// &
         'pixels',ISTATUS)
        CALL FTPCOM(IUNIT,'(exact overlap with the hexagons of the fibres)', &
         ISTATUS)
        CALL FTPCOM(IUNIT,'pixel size: '//TRIM(ADJUSTL(CPIX))//' '// &
         TRIM(CFIBUNIT(NBGEOM)),ISTATUS)
        IF(LFLUX)THEN
          CALL FTPCOM(IUNIT,'values: flux (conserved)',ISTATUS)
        ELSE
          CALL FTPCOM(IUNIT,'values: surface brightness',ISTATUS)
        END IF
        IF(LQUAD)THEN
          CALL FTPCOM(IUNIT,'errors: contributions of the fibres added '// &
           'in quadrature',ISTATUS)
        END IF
! data, plane by plane
        ALLOCATE(F(NX,NY))
        DO K=1,NC3
          F=0.0
          DO L=1,NW
            V=W(L)*IMAGEN(K,KW(L),NBDATA)
            IF(LQUAD)THEN
              F(JW(L),IW(L))=F(JW(L),IW(L))+V*V
            ELSE
              F(JW(L),IW(L))=F(JW(L),IW(L))+V
            END IF
          END DO
          IF(LQUAD) F=SQRT(F)
          FIRSTPIX=(K-1)*NX*NY+1
          CALL FTPPRE(IUNIT,1,FIRSTPIX,NX*NY,F,ISTATUS)
        END DO
        DEALLOCATE(F,KW,JW,IW,W)
        CALL FTCLOS(IUNIT,ISTATUS)
        IF(ISTATUS.GT.0)THEN
          CALL PRINTERROR(ISTATUS)
        ELSE
          LOK=.TRUE.
          WRITE(*,'(A,I0,A,I0,A,I0,A)') 'Cube (',NX,' x ',NY,' x ',NC3, &
           ') written'
        END IF
!------------------------------------------------------------------------------
101     FORMAT(A)
        END
