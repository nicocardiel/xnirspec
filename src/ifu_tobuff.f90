!------------------------------------------------------------------------------
! SUBROUTINE IFU_TOBUFF(NBOUT,LOK)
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
! (IFU_AVAILABLE), if it is the IFU view of a MEGARA LCB RSS image (drawn
! as hexagons, without a pixel grid), or if NBOUT is out of range.
!
! The new image has the NAXIS1 x NAXIS2 dimensions of the original cube
! (NCUBE(1:2,IFUBUFF)), with the values displayed (IFUIMAGE: mean of the
! columns of the row of the RSS image that contains each spatial pixel).
! Its null mask (LNULL) flags the NaN pixels. The buffer has no wavelength
! calibration (WAVECAL_CLEAR), no slice information (SLICES_CLEAR), a
! single frame (NFRAMES=1, no box-9 frames), and its file name (INFILE,
! COMMON block BLKINFILE) is 'IFU X=[IFUJ1,IFUJ2] of #N: ' followed by
! the file name of buffer IFUBUFF (#N or err #N).
!
! Errors: when IFUBUFF is a data buffer whose error buffer
! (IFUBUFF+NMAXBUFF/2) is defined with the same dimensions, err #NBOUT
! receives the IFU image of the errors: the error of the mean of the same
! columns (YCUTERR), arranged in the same way (IFUMAP with the geometry of
! IFUBUFF), with the same file name followed by ' (errors)'. Otherwise
! err #NBOUT is left undefined (NAXIS=0, INFILE='[undefined]').
!------------------------------------------------------------------------------
        SUBROUTINE IFU_TOBUFF(NBOUT,LOK)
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
        LOGICAL LOK
!
        LOGICAL IFU_AVAILABLE
!
        INTEGER NC1,NC2,NBERRIN,NBERROUT,K
        LOGICAL LERR
        REAL SY(NYMAX)
        REAL, ALLOCATABLE :: FIFU(:,:),FIFUE(:,:)
        CHARACTER*80 CLABEL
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
        IF(LMEGARA(IFUBUFF))THEN
          WRITE(*,101) 'ERROR: the IFU image of a MEGARA RSS image '// &
           '(hexagons) cannot be stored in a buffer'
          RETURN
        END IF
!------------------------------------------------------------------------------
! everything is computed before modifying any buffer (NBOUT can be IFUBUFF)
        NC1=NCUBE(1,IFUBUFF)
        NC2=NCUBE(2,IFUBUFF)
        ALLOCATE(FIFU(NC1,NC2))
        CALL IFUIMAGE(IFUBUFF,IFUJ1,IFUJ2,NC1,NC2,FIFU)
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
          CALL IFUMAP(IFUBUFF,SY,NC1,NC2,FIFUE)
        END IF
! file name: columns and source buffer
        IF(IFUBUFF.LE.NMAXBUFF/2)THEN
          WRITE(CLABEL,'(A,I0,A,I0,A,I0,A)') 'IFU X=[',MIN(IFUJ1,IFUJ2),',', &
           MAX(IFUJ1,IFUJ2),'] of #',IFUBUFF,': '
        ELSE
          WRITE(CLABEL,'(A,I0,A,I0,A,I0,A)') 'IFU X=[',MIN(IFUJ1,IFUJ2),',', &
           MAX(IFUJ1,IFUJ2),'] of err #',IFUBUFF-NMAXBUFF/2,': '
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
