!------------------------------------------------------------------------------
! Driver for test_fitsext.sh: tests SLEEFITS with the extension given in the
! file name ("file.fits[EXT]"), as in the command line of xnirspec.
!
! Usage: fitsext_driver FILESPEC OFFSET
!
! The driver writes two files:
!   tmp_fitsext_mef.fits    HDU 0: empty primary
!                           HDU 1: image, EXTNAME='SCI',    F(J,I)
!                           HDU 2: image, EXTNAME='MEDIAN', F(J,I) + 1000
!                           HDU 3: binary table, EXTNAME='TAB'
!   tmp_fitsext_single.fits HDU 0: image (no EXTNAME),      F(J,I) + 2000
! with F(J,I) = 100*I + J + 0.25, and then reads FILESPEC with SLEEFITS
! (no question must be asked: stdin is not read) and checks that the image
! read is F + OFFSET. When the extension does not exist or is not an image,
! SLEEFITS ends the program through STOP, and the summary line is not
! printed (checked by the script); in that case the message "Trouble
! deallocating the array COEFFBL" printed by deallocate_arrays.inc is
! expected, since the driver does not allocate that array. The files are
! deleted by the script.
!------------------------------------------------------------------------------
        PROGRAM FITSEXT_DRIVER
        USE TEST_UTILS
        USE Dynamic_Array_IMAGEN
        USE Dynamic_Array_IMAGEN_
        USE Dynamic_Array_LNULL
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        INCLUDE 'interface_imagen_.inc'
        INCLUDE 'interface_lnull.inc'
        INCLUDE 'dimensions.inc'
!
        INTEGER NX1,NX2
        PARAMETER (NX1=4,NX2=3)
        INTEGER IUNIT
        PARAMETER (IUNIT=90)                       !SLEEFITS uses IUNIT=80
        INTEGER NROWS
        PARAMETER (NROWS=5)
        CHARACTER*(*) FILE_MEF,FILE_SINGLE
        PARAMETER (FILE_MEF='tmp_fitsext_mef.fits')
        PARAMETER (FILE_SINGLE='tmp_fitsext_single.fits')
!
        INTEGER I,J,ISTATUS
        INTEGER NAXES(2)
        CHARACTER*8 TTYPE(2),TFORM(2),TUNIT(2)
        CHARACTER*255 FILESPEC,COFFSET
        REAL F(NX1,NX2)
        REAL OFFSET
! global variables (COMMONs) shared with SLEEFITS
        INTEGER NAXIS(2,NMAXBUFF)
        LOGICAL LWAVECAL(NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKWAVECAL2/LWAVECAL
!------------------------------------------------------------------------------
        IF(COMMAND_ARGUMENT_COUNT().NE.2)THEN
          WRITE(*,'(A)') 'Usage: fitsext_driver FILESPEC OFFSET'
          ERROR STOP 1
        END IF
        CALL GET_COMMAND_ARGUMENT(1,FILESPEC)
        CALL GET_COMMAND_ARGUMENT(2,COFFSET)
        READ(COFFSET,*) OFFSET
!
        CALL Initialize_Dynamic_Array_IMAGEN
        CALL Initialize_Dynamic_Array_IMAGEN_
        CALL Initialize_Dynamic_Array_LNULL
        LWAVECAL=.FALSE.
!
        DO I=1,NX2
          DO J=1,NX1
            F(J,I)=100.0*REAL(I)+REAL(J)+0.25
          END DO
        END DO
!------------------------------------------------------------------------------
! file with extensions
        ISTATUS=0
        CALL FTINIT(IUNIT,'!'//FILE_MEF,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,0,NAXES,0,1,.TRUE.,ISTATUS)
        NAXES=(/NX1,NX2/)
        CALL FTCRHD(IUNIT,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPKYS(IUNIT,'EXTNAME','SCI','extension name',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2,F,ISTATUS)
        CALL FTCRHD(IUNIT,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPKYS(IUNIT,'EXTNAME','MEDIAN','extension name',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2,F+1000.0,ISTATUS)
        CALL FTCRHD(IUNIT,ISTATUS)
        TTYPE=(/'A','B'/)
        TFORM=(/'E','J'/)
        TUNIT=(/' ',' '/)
        CALL FTPHBN(IUNIT,NROWS,2,TTYPE,TFORM,TUNIT,'TAB',0,ISTATUS)
        CALL FTPCLE(IUNIT,1,1,1,NROWS,(/1.0,2.0,3.0,4.0,5.0/),ISTATUS)
        CALL FTPCLJ(IUNIT,2,1,1,NROWS,(/1,2,3,4,5/),ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing file with extensions', &
         ISTATUS,0)
! single HDU
        ISTATUS=0
        CALL FTINIT(IUNIT,'!'//FILE_SINGLE,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.TRUE.,ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2,F+2000.0,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing single HDU',ISTATUS,0)
!------------------------------------------------------------------------------
        CALL SLEEFITS(TRIM(FILESPEC),.FALSE.,0,1,.FALSE.,0)
        CALL CHECK_INT(TRIM(FILESPEC)//': NAXIS1',NAXIS(1,1),NX1)
        CALL CHECK_INT(TRIM(FILESPEC)//': NAXIS2',NAXIS(2,1),NX2)
        CALL CHECK_TRUE(TRIM(FILESPEC)//': pixel values', &
         ALL(IMAGEN(1:NX1,1:NX2,1).EQ.F+OFFSET))
!
        CALL Deallocate_Array_IMAGEN
        CALL Deallocate_Array_IMAGEN_
        CALL Deallocate_Array_LNULL
        CALL TEST_SUMMARY()
        END PROGRAM FITSEXT_DRIVER
