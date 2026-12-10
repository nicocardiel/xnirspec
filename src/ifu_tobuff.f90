!------------------------------------------------------------------------------
! SUBROUTINE IFU_TOBUFF(NBOUT,PIXSIZE,LFLUX,LOK)
!
! Store the IFU image displayed in the upper-left plot area (PLOTIFU: IFU
! reconstruction of buffer IFUBUFF for the columns IFUJ1 to IFUJ2, COMMON
! block BLKIFU) as a new image in data buffer NBOUT, and its errors in the
! error buffer err #NBOUT.
!
! Parameters
! ----------
! NBOUT : INTEGER
!     Data buffer (1 to NMAXBUFF/2) where the image is stored. It can be
!     the buffer the IFU image comes from (everything is computed before
!     any buffer is modified).
! PIXSIZE : REAL
!     Only for MEGARA LCB RSS images: pixel size of the new image, in the
!     units of the fibre positions (CFIBUNIT(IFUBUFF), usually arcsec).
! LFLUX : LOGICAL
!     Only for MEGARA LCB RSS images: .TRUE. to conserve the flux (the sum
!     of the pixels is the sum of the fibre values), .FALSE. for surface
!     brightness (see MEGARA_RASTER).
!
! Returns
! -------
! LOK : LOGICAL
!     .TRUE. if the image has been stored.
!
! Notes
! -----
! Nothing is done (LOK=.FALSE., with a message) if no IFU image is
! displayed (LIFUSHOWN), if it is not available for IFUBUFF any more
! (IFU_AVAILABLE), if NBOUT is out of range, or, for MEGARA, if PIXSIZE is
! not positive or the new image does not fit in NXMAX x NYMAX.
!
! RSS images from cubes (and FRIDA RSS images): the new image has the
! NAXIS1 x NAXIS2 dimensions of the original cube (NCUBE(1:2,IFUBUFF)),
! with the values displayed (IFUIMAGE: mean of the columns of the row of
! the RSS image that contains each spatial pixel).
!
! MEGARA LCB RSS images (LMEGARA(IFUBUFF)): the hexagons of the displayed
! fibres (no sky fibres; inactive or invalid fibres included, with their
! values) are resampled onto a grid of square pixels of size PIXSIZE
! (MEGARA_GRID, aligned with fibre 614 and covering all the hexagons, as
! convert_rss_cube in megaradrp), using the exact overlap between pixels
! and hexagons (MEGARA_RASTER; method nn of convert_rss_cube). X increases
! with the column number and Y with the row number, as in the IFU plot.
! Pixels outside the hexagons are 0.
!
! In both cases the null mask (LNULL) flags the NaN pixels. The buffer has
! no wavelength calibration (WAVECAL_CLEAR), no slice information
! (SLICES_CLEAR), a single frame (NFRAMES=1, no box-9 frames), and its
! file name (INFILE, COMMON block BLKINFILE) is 'IFU X=[IFUJ1,IFUJ2] of
! #N: ' (MEGARA: 'IFU X=[IFUJ1,IFUJ2] of #N (P UNIT/pixel, flux): ' or
! '... surface brightness): ') followed by the file name of buffer IFUBUFF
! (#N or err #N).
!
! Errors: when IFUBUFF is a data buffer whose error buffer
! (IFUBUFF+NMAXBUFF/2) is defined with the same dimensions, err #NBOUT
! receives the IFU image of the errors: the error of the mean of the same
! columns (YCUTERR), arranged in the same way (IFUMAP with the geometry of
! IFUBUFF; MEGARA: MEGARA_RASTER with the contributions of the fibres
! added in quadrature), with the same file name followed by ' (errors)'.
! Otherwise err #NBOUT is left undefined (NAXIS=0, INFILE='[undefined]').
!------------------------------------------------------------------------------
        SUBROUTINE IFU_TOBUFF(NBOUT,PIXSIZE,LFLUX,LOK)
        USE Dynamic_Array_IMAGEN
        USE Dynamic_Array_LNULL
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        INCLUDE 'interface_lnull.inc'
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        INTEGER NBOUT
        REAL PIXSIZE
        LOGICAL LFLUX,LOK
!
        LOGICAL IFU_AVAILABLE
!
        INTEGER NC1,NC2,NBERRIN,NBERROUT,K,L
        LOGICAL LERR
        REAL X0,Y0
        CHARACTER*20 CPIX
        REAL, SAVE :: SY(NYMAX)
        REAL, ALLOCATABLE :: FIFU(:,:),FIFUE(:,:)
        CHARACTER*120 CLABEL
        CHARACTER*255 CNAME
! global variables (COMMONs)
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        CHARACTER*255 INFILE(NMAXBUFF)
        INTEGER NFRAMES(NMAXBUFF)
        INTEGER NSIZEFB9(NMAXBUFF)
        INTEGER NAXISFRAME(2,9,NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        COMMON/BLKINFILE/INFILE
        COMMON/BLKNFRAMES/NFRAMES
        COMMON/BLKNSIZEFB9/NSIZEFB9
        COMMON/BLKNAXISFRAME/NAXISFRAME
!------------------------------------------------------------------------------
        LOK=.FALSE.
        IF((NBOUT.LT.1).OR.(NBOUT.GT.NMAXBUFF/2))THEN
          WRITE(*,101) 'ERROR: invalid buffer number'
          RETURN
        END IF
        IF(.NOT.LIFUSHOWN)THEN
          WRITE(*,101) 'ERROR: no IFU image is displayed'
          RETURN
        END IF
        IF(.NOT.IFU_AVAILABLE(IFUBUFF))THEN
          WRITE(*,101) 'ERROR: the IFU image is not available any more'
          RETURN
        END IF
!------------------------------------------------------------------------------
! everything is computed before modifying any buffer (NBOUT can be IFUBUFF)
        IF(LMEGARA(IFUBUFF))THEN
          IF(.NOT.(PIXSIZE.GT.0.0))THEN
            WRITE(*,101) 'ERROR: the pixel size must be positive'
            RETURN
          END IF
          CALL MEGARA_GRID(IFUBUFF,PIXSIZE,NC1,NC2,X0,Y0)
          IF((NC1.LT.1).OR.(NC2.LT.1))THEN
            WRITE(*,101) 'ERROR: no fibres to resample'
            RETURN
          END IF
          IF((NC1.GT.NXMAX).OR.(NC2.GT.NYMAX))THEN
            WRITE(*,'(A,I0,A,I0,A,I0,A,I0,A)') 'ERROR: the image (',NC1, &
             ' x ',NC2,') does not fit in NXMAX x NYMAX (',NXMAX,' x ', &
             NYMAX,'): increase the pixel size'
            RETURN
          END IF
          ALLOCATE(FIFU(NC1,NC2))
          CALL YCUT(IFUBUFF,IFUJ1,IFUJ2,SY)
          CALL MEGARA_RASTER(IFUBUFF,SY,PIXSIZE,LFLUX,.FALSE.,NC1,NC2, &
           X0,Y0,FIFU)
        ELSE
          NC1=NCUBE(1,IFUBUFF)
          NC2=NCUBE(2,IFUBUFF)
          ALLOCATE(FIFU(NC1,NC2))
          CALL IFUIMAGE(IFUBUFF,IFUJ1,IFUJ2,NC1,NC2,FIFU)
        END IF
! errors of the data buffer IFUBUFF
        LERR=.FALSE.
        IF(IFUBUFF.LE.NMAXBUFF/2)THEN
          NBERRIN=IFUBUFF+NMAXBUFF/2
          LERR=((NAXIS(1,NBERRIN).EQ.NAXIS(1,IFUBUFF)).AND. &
           (NAXIS(2,NBERRIN).EQ.NAXIS(2,IFUBUFF)))
        END IF
        IF(LERR)THEN
          ALLOCATE(FIFUE(NC1,NC2))
          CALL YCUTERR(NBERRIN,IFUJ1,IFUJ2,SY)
          IF(LMEGARA(IFUBUFF))THEN
            CALL MEGARA_RASTER(IFUBUFF,SY,PIXSIZE,LFLUX,.TRUE.,NC1,NC2, &
             X0,Y0,FIFUE)
          ELSE
            CALL IFUMAP(IFUBUFF,SY,NC1,NC2,FIFUE)
          END IF
        END IF
! file name: columns and source buffer
        IF(IFUBUFF.LE.NMAXBUFF/2)THEN
          WRITE(CLABEL,'(A,I0,A,I0,A,I0,A)') 'IFU X=[',MIN(IFUJ1,IFUJ2),',', &
           MAX(IFUJ1,IFUJ2),'] of #',IFUBUFF,': '
        ELSE
          WRITE(CLABEL,'(A,I0,A,I0,A,I0,A)') 'IFU X=[',MIN(IFUJ1,IFUJ2),',', &
           MAX(IFUJ1,IFUJ2),'] of err #',IFUBUFF-NMAXBUFF/2,': '
        END IF
! MEGARA: pixel size (without trailing zeros) and type of values
        IF(LMEGARA(IFUBUFF))THEN
          WRITE(CPIX,'(F20.6)') PIXSIZE
          CPIX=ADJUSTL(CPIX)
          K=LEN_TRIM(CPIX)
          DO WHILE(CPIX(K:K).EQ.'0')
            K=K-1
          END DO
          IF(CPIX(K:K).EQ.'.') K=K-1
! CLABEL ends with ': '; insert the information before it
          L=LEN_TRIM(CLABEL)
          IF(LFLUX)THEN
            CLABEL=CLABEL(1:L-1)//' ('//CPIX(1:K)//' '// &
             TRIM(CFIBUNIT(IFUBUFF))//'/pixel, flux):'
          ELSE
            CLABEL=CLABEL(1:L-1)//' ('//CPIX(1:K)//' '// &
             TRIM(CFIBUNIT(IFUBUFF))//'/pixel, surface brightness):'
          END IF
        END IF
        CNAME=TRIM(CLABEL)//' '//TRIM(INFILE(IFUBUFF))
!------------------------------------------------------------------------------
! data buffer
        CALL STOREIMAGE(NBOUT,FIFU)
        INFILE(NBOUT)=CNAME
! error buffer
        NBERROUT=NBOUT+NMAXBUFF/2
        IF(LERR)THEN
          CALL STOREIMAGE(NBERROUT,FIFUE)
          K=LEN_TRIM(CNAME)
          IF(K.GT.LEN(CNAME)-9) K=LEN(CNAME)-9
          INFILE(NBERROUT)=CNAME(1:K)//' (errors)'
          DEALLOCATE(FIFUE)
        ELSE
          CALL WAVECAL_CLEAR(NBERROUT)
          CALL SLICES_CLEAR(NBERROUT)
          NAXIS(1,NBERROUT)=0
          NAXIS(2,NBERROUT)=0
          INFILE(NBERROUT)='[undefined]'
        END IF
        DEALLOCATE(FIFU)
        LOK=.TRUE.
        IF(LERR)THEN
          WRITE(*,'(A,I0,A,I0,A,I0,A,I0)') 'IFU image (',NC1,' x ',NC2, &
           ') stored in buffer #',NBOUT,', and its errors in err #',NBOUT
        ELSE
          WRITE(*,'(A,I0,A,I0,A,I0,A,I0,A)') 'IFU image (',NC1,' x ',NC2, &
           ') stored in buffer #',NBOUT,' (no errors available: err #', &
           NBOUT,' is undefined)'
        END IF
!------------------------------------------------------------------------------
101     FORMAT(A)
!
        CONTAINS
!------------------------------------------------------------------------------
! Store the NC1 x NC2 image F in buffer NB as a plain image: values, null
! mask (NaN pixels), dimensions, no wavelength calibration, no slices and a
! single frame.
!------------------------------------------------------------------------------
        SUBROUTINE STOREIMAGE(NB,F)
        INTEGER NB
        REAL F(NC1,NC2)
!
        INTEGER I,J
!
        CALL WAVECAL_CLEAR(NB)
        CALL SLICES_CLEAR(NB)
        DO I=1,NC2
          DO J=1,NC1
            IMAGEN(J,I,NB)=F(J,I)
            LNULL(J,I,NB)=(F(J,I).NE.F(J,I))
          END DO
        END DO
        NAXIS(1,NB)=NC1
        NAXIS(2,NB)=NC2
        NFRAMES(NB)=1
        NSIZEFB9(NB)=0
        NAXISFRAME(1,1,NB)=0
        NAXISFRAME(2,1,NB)=0
        END SUBROUTINE STOREIMAGE
!
        END
