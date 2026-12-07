!------------------------------------------------------------------------------
! Driver for test_fitsio_interactive.sh: tests the paths of SLEEFITS and
! SESCRFITS that ask questions through stdin. The answers are provided by
! the script, in this order:
!   0        -> SLEEFITS, 3D cube: collapse the whole cube
!   2        -> SLEEFITS, 3D cube: read slice 2
!   -1, 2, 3 -> SLEEFITS, 3D cube: collapse slices 2 to 3
!   -2, <empty> -> SLEEFITS, 3D cube: RSS image (no wavelength calibration,
!               oversampling_slice_width=1 by default)
!   -3, 2, 3 -> SLEEFITS, 3D cube: RSS image with slices along NAXIS1,
!               oversampling_slice_width=2 rejected (NAXIS2=3), then 3
!   -2, 2    -> SLEEFITS, 3D cube: RSS image, oversampling_slice_width=2
!   -2, 2    -> idem, reading the cube rebuilt from the previous RSS image
!               with SESCRCUBE (round trip)
!   -2, <empty> -> SLEEFITS, 3D cube with wavelength calibration along
!               NAXIS3 (CD3_3): RSS image
!   -2, <empty> -> idem, with IROTATE=180
!   -2, <empty> -> SLEEFITS, 3D cube: RSS image with IROTATE=90 (slices
!               stacked along X)
!   <empty>, <empty> -> SLEEFITS, 3D cube with INSTRUME='FRIDA': RSS image
!               with the defaults option -2 and oversampling_slice_width=2
!   -3, <empty> -> idem, slices along NAXIS1: the default
!               oversampling_slice_width is 1 (2 does not divide NAXIS2=3)
!   <empty>  -> SLEEFITS, FRIDA RSS 2D image with slice IDs (SLCIDnn) and
!               without NSLWIDTH: NSLWIDTH=2 (default)
!   -2, 2    -> SLEEFITS, the cube saved from that image with SESCRCUBE
!               (slices in IFU order) read as an RSS image
!   (none)   -> SLEEFITS, single HDU with EXTEND=T: no question is asked
!   -1, 2, 0, 1 -> SLEEFITS, file with extensions (numbered from 0): list
!               the HDUs, table HDU 2 rejected, empty primary HDU 0
!               rejected, read extension 1
!   <empty>  -> idem: the default is extension 1 (first image HDU)
!   -1, <empty> -> SLEEFITS, tile-compressed image: list the HDUs (name
!               COMPRESSED_IMAGE, since EXTNAME is missing), read
!               extension 1 (default)
!   <empty>  -> SESCRFITS with header template: skip 5 keywords (default)
!   <empty>  -> idem, template with wavelength calibration (removed, since
!               the buffer is not calibrated)
!   <empty>  -> idem, template with celestial WCS (kept)
!
! Test image: F(J,I) = 100*I + J + 0.25; slice K of the cube is
! F(J,I) + 1000*K (the collapsed cube is the sum of the slices).
!
! The RSS images are also saved as 3D cubes with SESCRCUBE (FILE_RSSCUBE),
! which are compared with the original cube (RSSCUBE_STATUS must be 2).
!------------------------------------------------------------------------------
        PROGRAM FITSIO_INTERACTIVE_DRIVER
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
        INTEGER NX1,NX2,NX3
        PARAMETER (NX1=4,NX2=3,NX3=3)
        INTEGER IUNIT
        PARAMETER (IUNIT=90)          !SLEEFITS and SESCRFITS use 80, 82, 83
        CHARACTER*(*) FILE_CUBE,FILE_MEF,FILE_HDR,FILE_OUT,FILE_EXT1
        CHARACTER*(*) FILE_CMP,FILE_CUBEW
        CHARACTER*(*) FILE_HDRW,FILE_OUTW
        PARAMETER (FILE_CUBE='tmp_fitsio_cube.fits')
        PARAMETER (FILE_MEF='tmp_fitsio_mef.fits')
        PARAMETER (FILE_EXT1='tmp_fitsio_extend1.fits')
        PARAMETER (FILE_CMP='tmp_fitsio_compressed.fits')
        PARAMETER (FILE_CUBEW='tmp_fitsio_cube_wcs.fits')
        PARAMETER (FILE_HDR='tmp_fitsio_hdrtemplate.fits')
        PARAMETER (FILE_OUT='tmp_fitsio_withhdr.fits')
        PARAMETER (FILE_HDRW='tmp_fitsio_hdrtemplate_wcs.fits')
        PARAMETER (FILE_OUTW='tmp_fitsio_withhdr_wcs.fits')
        CHARACTER*(*) FILE_RSSCUBE,FILE_CUBEF
        PARAMETER (FILE_CUBEF='tmp_fitsio_cube_frida.fits')
        CHARACTER*(*) FILE_FRI2D,FILE_FRICUBE
        PARAMETER (FILE_FRI2D='tmp_fitsio_frida_rss.fits')
        PARAMETER (FILE_FRICUBE='tmp_fitsio_frida_rsscube.fits')
        INTEGER NSF                               !slices of a FRIDA RSS image
        PARAMETER (NSF=30)
        INTEGER IDF(NSF)                                 !slice IDs (SLCIDnn)
        INTEGER NN,NDIMF,NAXESF(3)
        REAL RSSF(NX3,NSF*NX2),CUBEF(2*NSF,NX2,NX3),CREADF(2*NSF,NX2,NX3)
        LOGICAL ANYNULF
        CHARACTER*7 CKEY
        PARAMETER (FILE_RSSCUBE='tmp_fitsio_rsscube.fits')
        INTEGER RSSCUBE_STATUS
        REAL CUBEEXP(NX1,NX2,NX3)
!
        INTEGER I,J,K
        INTEGER ISTATUS,NKEYS,NSPACE,IREADWRITE,IBLOCK
        INTEGER NKEYS_TEMPLATE,NKEYS_OWN,NNAXIS1,NCOMMENT
        INTEGER NAXES(3)
        INTEGER NROWS
        PARAMETER (NROWS=5)
        CHARACTER*8 TTYPE(2),TFORM(2),TUNIT(2)
        REAL F(NX1,NX2),CUBE(NX1,NX2,NX3)
        CHARACTER*20 COBJECT
        CHARACTER*50 COMMENT
        CHARACTER*80 RECORD
        CHARACTER*20 CVAL
        REAL RVAL
        LOGICAL LOK,LOKROT
! wavelength calibration along NAXIS3 of the cube FILE_CUBEW
        REAL CRPIX3,CRVAL3,CD3_3
        PARAMETER (CRPIX3=1.0,CRVAL3=1.9344E-6,CD3_3=2.85E-10)
! global variables (COMMONs) shared with SLEEFITS and SESCRFITS
        INTEGER NAXIS(2,NMAXBUFF)
        LOGICAL LWAVECAL(NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
        REAL CRPIX1(NMAXBUFF),CRVAL1(NMAXBUFF),CDELT1(NMAXBUFF)
        CHARACTER*20 CTYPE1(NMAXBUFF),CUNIT1(NMAXBUFF)
        COMMON/BLKWAVECAL1/CRPIX1,CRVAL1,CDELT1
        COMMON/BLKWAVECAL2/LWAVECAL
        COMMON/BLKWAVECAL3/CTYPE1,CUNIT1
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        INTEGER NSLICES(NMAXBUFF),ISLICE1(NMAXBUFF),ISLICEDIR(NMAXBUFF)
        COMMON/BLKSLICENUM/NSLICES,ISLICE1,ISLICEDIR
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
!------------------------------------------------------------------------------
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
        DO K=1,NX3
          CUBE(:,:,K)=F+1000.0*REAL(K)
        END DO
!------------------------------------------------------------------------------
! 3D data cube
        ISTATUS=0
        NAXES=(/NX1,NX2,NX3/)
        CALL FTINIT(IUNIT,'!'//FILE_CUBE,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,3,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2*NX3,CUBE,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing 3D cube',ISTATUS,0)
!
        CALL SLEEFITS(FILE_CUBE,.FALSE.,0,1,.FALSE.,0)            !answer: 0
        CALL CHECK_INT('cube NAXIS1',NAXIS(1,1),NX1)
        CALL CHECK_INT('cube NAXIS2',NAXIS(2,1),NX2)
        CALL CHECK_TRUE('cube collapsed (sum of all slices)', &
         ALL(IMAGEN(1:NX1,1:NX2,1).EQ.3.0*F+6000.0))
        CALL CHECK_INT('cube collapsed: no RSS slices',NSLICEPIX(1),0)
        CALL SLEEFITS(FILE_CUBE,.FALSE.,0,1,.FALSE.,0)            !answer: 2
        CALL CHECK_TRUE('cube single slice 2', &
         ALL(IMAGEN(1:NX1,1:NX2,1).EQ.F+2000.0))
        CALL SLEEFITS(FILE_CUBE,.FALSE.,0,1,.FALSE.,0)    !answers: -1, 2, 3
        CALL CHECK_TRUE('cube slices 2 to 3 collapsed (sum)', &
         ALL(IMAGEN(1:NX1,1:NX2,1).EQ.2.0*F+5000.0))
! RSS image: RSS(K,(J-1)*NX2+I) = CUBE(J,I,K)
        CALL SLEEFITS(FILE_CUBE,.FALSE.,0,9,.FALSE.,0)  !answers: -2, <empty>
        CALL CHECK_INT('RSS NAXIS1',NAXIS(1,9),NX3)
        CALL CHECK_INT('RSS NAXIS2',NAXIS(2,9),NX1*NX2)
        LOK=.TRUE.
        DO K=1,NX3
          DO I=1,NX2
            DO J=1,NX1
              LOK=LOK.AND.(IMAGEN(K,(J-1)*NX2+I,9).EQ.CUBE(J,I,K))
            END DO
          END DO
        END DO
        CALL CHECK_TRUE('RSS pixel values',LOK)
        CALL CHECK_TRUE('RSS without wavelength calibration', &
         .NOT.LWAVECAL(9))
! slice boundaries every NX2 rows (NAXIS2 of the cube)
        CALL CHECK_INT('RSS: pixels per slice',NSLICEPIX(9),NX2)
        CALL CHECK_INT('RSS: slice axis',ISLICEAXIS(9),2)
        CALL CHECK_REAL('RSS: first boundary',SLICE0(9),0.5,0.0,0.0)
! NX1 slices, slice 1 at the bottom
        CALL CHECK_INT('RSS: number of slices',NSLICES(9),NX1)
        CALL CHECK_INT('RSS: number of the first band',ISLICE1(9),1)
        CALL CHECK_INT('RSS: numbering direction',ISLICEDIR(9),1)
! the cube rebuilt from the RSS image is the original one
        CALL CHECK_INT('RSS: cube can be rebuilt',RSSCUBE_STATUS(9),2)
        CALL CHECK_SAVED_CUBE('RSS',9,.FALSE.,CUBE)
! RSS image with slices along NAXIS1 and oversampling_slice_width=3 (=NX2):
! a single slice, RSS(K,J) = sum over I of CUBE(J,I,K)
        CALL SLEEFITS(FILE_CUBE,.FALSE.,0,12,.FALSE.,0)    !answers: -3, 2, 3
        CALL CHECK_INT('RSS (slices along NAXIS1) NAXIS1',NAXIS(1,12),NX3)
        CALL CHECK_INT('RSS (slices along NAXIS1) NAXIS2',NAXIS(2,12),NX1)
        LOK=.TRUE.
        DO K=1,NX3
          DO J=1,NX1
            LOK=LOK.AND.(IMAGEN(K,J,12).EQ.SUM(CUBE(J,1:NX2,K)))
          END DO
        END DO
        CALL CHECK_TRUE('RSS (slices along NAXIS1) pixel values',LOK)
        CALL CHECK_INT('RSS (slices along NAXIS1): pixels per slice', &
         NSLICEPIX(12),NX1)
        CALL CHECK_INT('RSS (slices along NAXIS1): slice axis', &
         ISLICEAXIS(12),2)
! rebuilt cube: each of the 3 pixels of a slice gets RSS(K,J)/3
        DO J=1,NX1
          DO K=1,NX3
            CUBEEXP(J,:,K)=SUM(CUBE(J,1:NX2,K))/3.0
          END DO
        END DO
        CALL CHECK_SAVED_CUBE('RSS (slices along NAXIS1)',12,.FALSE.,CUBEEXP)
! RSS image with slices along NAXIS2 and oversampling_slice_width=2: slice
! JS contains columns 2*JS-1 and 2*JS, RSS(K,(JS-1)*NX2+I) is their sum
        CALL SLEEFITS(FILE_CUBE,.FALSE.,0,9,.FALSE.,0)        !answers: -2, 2
        CALL CHECK_INT('RSS (oversampling 2) NAXIS1',NAXIS(1,9),NX3)
        CALL CHECK_INT('RSS (oversampling 2) NAXIS2',NAXIS(2,9),NX1*NX2/2)
        LOK=.TRUE.
        DO K=1,NX3
          DO I=1,NX2
            DO J=1,NX1/2
              LOK=LOK.AND.(IMAGEN(K,(J-1)*NX2+I,9).EQ. &
               CUBE(2*J-1,I,K)+CUBE(2*J,I,K))
            END DO
          END DO
        END DO
        CALL CHECK_TRUE('RSS (oversampling 2) pixel values',LOK)
        CALL CHECK_INT('RSS (oversampling 2): pixels per slice', &
         NSLICEPIX(9),NX2)
        CALL CHECK_INT('RSS (oversampling 2): number of slices', &
         NSLICES(9),NX1/2)
! rebuilt cube: the 2 pixels of a slice get the half of the RSS value
! (data) or the RSS value divided by SQRT(2) (errors)
        DO J=1,NX1,2
          CUBEEXP(J,:,:)=0.5*(CUBE(J,:,:)+CUBE(J+1,:,:))
          CUBEEXP(J+1,:,:)=CUBEEXP(J,:,:)
        END DO
        CALL CHECK_SAVED_CUBE('RSS (oversampling 2), errors',9,.TRUE., &
         CUBEEXP*SQRT(2.0))
        CALL CHECK_SAVED_CUBE('RSS (oversampling 2)',9,.FALSE.,CUBEEXP)
! round trip: the saved cube read again as RSS with oversampling 2 gives
! back the RSS image
        CALL SLEEFITS(FILE_RSSCUBE,.FALSE.,0,3,.FALSE.,0)     !answers: -2, 2
        CALL CHECK_TRUE('RSS (oversampling 2): round trip', &
         ALL(ABS(IMAGEN(1:NX3,1:NX1*NX2/2,3)-IMAGEN(1:NX3,1:NX1*NX2/2,9)) &
         .LE.1.E-6*ABS(IMAGEN(1:NX3,1:NX1*NX2/2,9))))
! a cropped image cannot be saved as a cube
        NAXIS(2,3)=NAXIS(2,3)-1
        CALL CHECK_INT('cropped RSS: cube cannot be rebuilt', &
         RSSCUBE_STATUS(3),1)
! cube with celestial WCS along NAXIS1 and NAXIS2 and a linear wavelength
! calibration along NAXIS3 given by CD3_3 (no CDELT3), as in FRIDA cubes
        ISTATUS=0
        NAXES=(/NX1,NX2,NX3/)
        CALL FTINIT(IUNIT,'!'//FILE_CUBEW,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,3,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPKYS(IUNIT,'CTYPE1','RA---TAN','axis type',ISTATUS)
        CALL FTPKYS(IUNIT,'CTYPE2','DEC--TAN','axis type',ISTATUS)
        CALL FTPKYS(IUNIT,'CTYPE3','WAVE','axis type',ISTATUS)
        CALL FTPKYS(IUNIT,'CUNIT3','m','units',ISTATUS)
        CALL FTPKYE(IUNIT,'CRPIX3',CRPIX3,7,'reference pixel',ISTATUS)
        CALL FTPKYE(IUNIT,'CRVAL3',CRVAL3,7,'value at CRPIX3',ISTATUS)
        CALL FTPKYE(IUNIT,'CD3_3',CD3_3,7,'increment',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2*NX3,CUBE,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing cube with WCS',ISTATUS,0)
!
        CALL SLEEFITS(FILE_CUBEW,.FALSE.,0,10,.FALSE.,0) !answers: -2, <empty>
        CALL CHECK_TRUE('RSS wavelength calibrated',LWAVECAL(10))
        CALL CHECK_REAL('RSS CRPIX1',CRPIX1(10),CRPIX3,1.E-6,0.0)
        CALL CHECK_REAL('RSS CRVAL1',CRVAL1(10),CRVAL3,1.E-6,0.0)
        CALL CHECK_REAL('RSS CDELT1',CDELT1(10),CD3_3,1.E-6,0.0)
        CALL CHECK_STR('RSS CTYPE1',CTYPE1(10),'WAVE')
        CALL CHECK_STR('RSS CUNIT1',CUNIT1(10),'m')
        CALL CHECK_SAVED_CUBE('RSS with WCS',10,.FALSE.,CUBE)
        CALL CHECK_CUBE_WAVECAL('RSS with WCS',.TRUE.)
! the same cube with IROTATE=180: X and Y reversed, CRPIX1 -> NX3-CRPIX3+1
! and CDELT1 -> -CD3_3
! answers: -2, <empty>
        CALL SLEEFITS(FILE_CUBEW,.FALSE.,180,11,.FALSE.,0)
        LOK=.TRUE.
        LOKROT=.TRUE.
        DO K=1,NX3
          DO I=1,NX2
            DO J=1,NX1
              LOK=LOK.AND.(IMAGEN(K,(J-1)*NX2+I,10).EQ.CUBE(J,I,K))
              LOKROT=LOKROT.AND.(IMAGEN(NX3-K+1,NX1*NX2-((J-1)*NX2+I)+1,11) &
               .EQ.CUBE(J,I,K))
            END DO
          END DO
        END DO
        CALL CHECK_TRUE('RSS with WCS: pixel values',LOK)
        CALL CHECK_TRUE('RSS with IROTATE=180: pixel values',LOKROT)
        CALL CHECK_TRUE('RSS with IROTATE=180: wavelength calibrated', &
         LWAVECAL(11))
        CALL CHECK_REAL('RSS with IROTATE=180: CRPIX1',CRPIX1(11), &
         REAL(NX3)-CRPIX3+1.0,1.E-6,0.0)
        CALL CHECK_REAL('RSS with IROTATE=180: CDELT1',CDELT1(11), &
         -CD3_3,1.E-6,0.0)
        CALL CHECK_INT('RSS with IROTATE=180: pixels per slice', &
         NSLICEPIX(11),NX2)
        CALL CHECK_INT('RSS with IROTATE=180: slice axis',ISLICEAXIS(11),2)
        CALL CHECK_REAL('RSS with IROTATE=180: first boundary',SLICE0(11), &
         0.5,0.0,0.0)
! rows reversed: slice 1 at the top (the bottom band is slice NX1)
        CALL CHECK_INT('RSS with IROTATE=180: number of the first band', &
         ISLICE1(11),NX1)
        CALL CHECK_INT('RSS with IROTATE=180: numbering direction', &
         ISLICEDIR(11),-1)
        CALL CHECK_SAVED_CUBE('RSS with IROTATE=180',11,.FALSE.,CUBE)
        CALL CHECK_CUBE_WAVECAL('RSS with IROTATE=180',.TRUE.)
! the same cube with IROTATE=90: the RSS rows become columns, and the
! slices are stacked along X (buffer 6 is then used for a normal image,
! which must remove the slice information)
        CALL SLEEFITS(FILE_CUBEW,.FALSE.,90,6,.FALSE.,0) !answers: -2, <empty>
        CALL CHECK_INT('RSS with IROTATE=90: NAXIS1',NAXIS(1,6),NX1*NX2)
        CALL CHECK_INT('RSS with IROTATE=90: pixels per slice', &
         NSLICEPIX(6),NX2)
        CALL CHECK_INT('RSS with IROTATE=90: slice axis',ISLICEAXIS(6),1)
        CALL CHECK_REAL('RSS with IROTATE=90: first boundary',SLICE0(6), &
         0.5,0.0,0.0)
! RSS row IY becomes column NX1*NX2-IY+1: slice 1 on the right
        CALL CHECK_INT('RSS with IROTATE=90: number of the first band', &
         ISLICE1(6),NX1)
        CALL CHECK_INT('RSS with IROTATE=90: numbering direction', &
         ISLICEDIR(6),-1)
! the wavelength calibration is discarded by SLEEFITS with IROTATE=90
        CALL CHECK_SAVED_CUBE('RSS with IROTATE=90',6,.FALSE.,CUBE)
        CALL CHECK_CUBE_WAVECAL('RSS with IROTATE=90',.FALSE.)
! FRIDA cube (INSTRUME='FRIDA'): empty answers give the RSS image with
! option -2 and oversampling_slice_width=2 (as above)
        ISTATUS=0
        NAXES=(/NX1,NX2,NX3/)
        CALL FTINIT(IUNIT,'!'//FILE_CUBEF,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,3,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPKYS(IUNIT,'INSTRUME','FRIDA','instrument',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2*NX3,CUBE,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing FRIDA cube',ISTATUS,0)
!
        CALL SLEEFITS(FILE_CUBEF,.FALSE.,0,1,.FALSE.,0) !answers: <empty> x 2
        CALL CHECK_INT('FRIDA RSS (defaults) NAXIS1',NAXIS(1,1),NX3)
        CALL CHECK_INT('FRIDA RSS (defaults) NAXIS2',NAXIS(2,1),NX1*NX2/2)
        CALL CHECK_TRUE('FRIDA RSS (defaults) pixel values', &
         ALL(IMAGEN(1:NX3,1:NX1*NX2/2,1).EQ.IMAGEN(1:NX3,1:NX1*NX2/2,9)))
        CALL CHECK_INT('FRIDA RSS (defaults): pixels per slice', &
         NSLICEPIX(1),NX2)
! slices along NAXIS1: 2 does not divide NAXIS2=3, so the default is 1
        CALL SLEEFITS(FILE_CUBEF,.FALSE.,0,1,.FALSE.,0) !answers: -3, <empty>
        CALL CHECK_INT('FRIDA RSS (option -3) NAXIS2',NAXIS(2,1),NX1*NX2)
        CALL CHECK_INT('FRIDA RSS (option -3): pixels per slice', &
         NSLICEPIX(1),NX1)
! FRIDA RSS image stored as a 2D image (NX3 x NSF*NX2) with the slice IDs
! of FRIDA (1,30,2,29,...,15,16) and without NSLWIDTH: the nn-th slice
! (rows (NN-1)*NX2+I) is the IFU slice IDF(NN), with value
! 1000*K+100*I+IDF(NN) in column K
        DO NN=1,NSF
          IF(MOD(NN,2).EQ.1)THEN
            IDF(NN)=(NN+1)/2
          ELSE
            IDF(NN)=NSF+1-NN/2
          END IF
          DO I=1,NX2
            DO K=1,NX3
              RSSF(K,(NN-1)*NX2+I)=1000.0*REAL(K)+100.0*REAL(I)+REAL(IDF(NN))
            END DO
          END DO
        END DO
        ISTATUS=0
        NAXES(1:2)=(/NX3,NSF*NX2/)
        CALL FTINIT(IUNIT,'!'//FILE_FRI2D,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPKYS(IUNIT,'INSTRUME','FRIDA','instrument',ISTATUS)
        DO NN=1,NSF
          WRITE(CKEY,'(A5,I2.2)') 'SLCID',NN
          CALL FTPKYJ(IUNIT,CKEY,IDF(NN),'slice ID',ISTATUS)
        END DO
        CALL FTPPRE(IUNIT,1,1,NX3*NSF*NX2,RSSF,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing FRIDA RSS image',ISTATUS,0)
        CALL SLEEFITS(FILE_FRI2D,.FALSE.,0,1,.FALSE.,0)    !answer: <empty>
        CALL CHECK_INT('FRIDA RSS 2D: NSLWIDTH asked (default 2)', &
         NOVERCUBE(1),2)
        CALL CHECK_INT('FRIDA RSS 2D: pixels per slice',NSLICEPIX(1),NX2)
        CALL CHECK_INT('FRIDA RSS 2D: cube can be rebuilt', &
         RSSCUBE_STATUS(1),2)
! cube with the slices in IFU order: the 2 pixels across IFU slice S get
! half of the RSS value
        DO K=1,NX3
          DO I=1,NX2
            DO J=1,2*NSF
              CUBEF(J,I,K)=0.5*(1000.0*REAL(K)+100.0*REAL(I)+REAL((J-1)/2+1))
            END DO
          END DO
        END DO
        CALL DELETE_FILE(FILE_FRICUBE)
        CALL SESCRCUBE(FILE_FRICUBE,1,.FALSE.,LOK)
        CALL CHECK_TRUE('FRIDA RSS 2D: cube saved',LOK)
        ISTATUS=0
        CALL FTOPEN(IUNIT,FILE_FRICUBE,0,IBLOCK,ISTATUS)
        CALL FTGIDM(IUNIT,NDIMF,ISTATUS)
        CALL FTGISZ(IUNIT,3,NAXESF,ISTATUS)
        CALL FTGPVE(IUNIT,1,1,2*NSF*NX2*NX3,0.0,CREADF,ANYNULF,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('FRIDA RSS 2D: CFITSIO status reading cube',ISTATUS,0)
        CALL CHECK_TRUE('FRIDA RSS 2D: cube dimensions', &
         (NDIMF.EQ.3).AND.ALL(NAXESF.EQ.(/2*NSF,NX2,NX3/)))
        CALL CHECK_TRUE('FRIDA RSS 2D: cube in IFU order', &
         ALL(CREADF.EQ.CUBEF))
! the saved cube read as RSS (option -2, oversampling 2): slices in IFU
! order, rows (S-1)*NX2+I with value 1000*K+100*I+S
        CALL SLEEFITS(FILE_FRICUBE,.FALSE.,0,2,.FALSE.,0)   !answers: -2, 2
        LOK=.TRUE.
        DO NN=1,NSF
          DO I=1,NX2
            DO K=1,NX3
              LOK=LOK.AND.(IMAGEN(K,(NN-1)*NX2+I,2).EQ. &
               1000.0*REAL(K)+100.0*REAL(I)+REAL(NN))
            END DO
          END DO
        END DO
        CALL CHECK_TRUE('FRIDA RSS 2D: saved cube read as RSS',LOK)
!------------------------------------------------------------------------------
! single HDU with EXTEND=T: the extension number is not asked
        ISTATUS=0
        NAXES(1:2)=(/NX1,NX2/)
        CALL FTINIT(IUNIT,'!'//FILE_EXT1,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.TRUE.,ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2,F,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing single HDU with EXTEND', &
         ISTATUS,0)
        CALL SLEEFITS(FILE_EXT1,.FALSE.,0,6,.FALSE.,0)           !no answer
        CALL CHECK_TRUE('single HDU with EXTEND=T: pixel values', &
         ALL(IMAGEN(1:NX1,1:NX2,6).EQ.F))
        CALL CHECK_INT('normal image after RSS: no slices',NSLICEPIX(6),0)
!------------------------------------------------------------------------------
! file with an empty primary HDU (0), one image extension (1) and one
! binary table (2)
        ISTATUS=0
        CALL FTINIT(IUNIT,'!'//FILE_MEF,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,0,NAXES,0,1,.TRUE.,ISTATUS)
        CALL FTCRHD(IUNIT,ISTATUS)
        NAXES(1:2)=(/NX1,NX2/)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPKYS(IUNIT,'EXTNAME','SCI','extension name',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2,F,ISTATUS)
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
!
        CALL SLEEFITS(FILE_MEF,.FALSE.,0,2,.FALSE.,0)  !answers: -1, 2, 0, 1
        CALL CHECK_INT('extension NAXIS1',NAXIS(1,2),NX1)
        CALL CHECK_INT('extension NAXIS2',NAXIS(2,2),NX2)
        CALL CHECK_TRUE('extension pixel values', &
         ALL(IMAGEN(1:NX1,1:NX2,2).EQ.F))
        CALL SLEEFITS(FILE_MEF,.FALSE.,0,7,.FALSE.,0)      !answer: <empty>
        CALL CHECK_INT('default extension NAXIS1',NAXIS(1,7),NX1)
        CALL CHECK_TRUE('default extension pixel values', &
         ALL(IMAGEN(1:NX1,1:NX2,7).EQ.F))
!------------------------------------------------------------------------------
! tile-compressed float image (lossless: GZIP without quantization), written
! by CFITSIO as extension 1 after an empty primary HDU. The keywords BITPIX,
! NAXIS1, ... of this HDU describe the binary table (BITPIX=8, NAXIS1=8),
! not the image (BITPIX=-32, 4x3)
        ISTATUS=0
        NAXES(1:2)=(/NX1,NX2/)
        CALL FTINIT(IUNIT,'!'//FILE_CMP//'[compress GZIP; q 0]',1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.TRUE.,ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2,F,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing compressed image', &
         ISTATUS,0)
        CALL SLEEFITS(FILE_CMP,.FALSE.,0,8,.FALSE.,0) !answers: -1, <empty>
        CALL CHECK_INT('compressed image NAXIS1',NAXIS(1,8),NX1)
        CALL CHECK_INT('compressed image NAXIS2',NAXIS(2,8),NX2)
        CALL CHECK_TRUE('compressed image pixel values', &
         ALL(IMAGEN(1:NX1,1:NX2,8).EQ.F))
!------------------------------------------------------------------------------
! SESCRFITS copying the header of a template file. The template starts
! with SIMPLE, BITPIX, NAXIS, NAXIS1 and NAXIS2, followed by the two COMMENT
! lines that CFITSIO adds after NAXIS2, and OBJECT. With the default NSKIP=5
! the remaining records are copied after the NKEYS_OWN records written by
! SESCRFITS itself (the same five keywords and two COMMENT lines), except
! those identical to records already present: only OBJECT must be copied
        ISTATUS=0
        NAXES(1:2)=(/2,2/)
        CALL FTINIT(IUNIT,'!'//FILE_HDR,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPKYS(IUNIT,'OBJECT','TESTOBJ','object name',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,4,(/1.0,2.0,3.0,4.0/),ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL FTOPEN(IUNIT,FILE_HDR,0,IBLOCK,ISTATUS)
        CALL FTGHSP(IUNIT,NKEYS_TEMPLATE,NSPACE,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing header template',ISTATUS,0)
        NKEYS_OWN=NKEYS_TEMPLATE-1                    !all except OBJECT
!
        CALL DELETE_FILE(FILE_OUT)
        IMAGEN(1:NX1,1:NX2,3)=F
        NAXIS(1,3)=NX1
        NAXIS(2,3)=NX2
        CALL SESCRFITS(FILE_OUT,3,FILE_HDR)              !answer: <empty>
!
        ISTATUS=0
        IREADWRITE=0
        CALL FTOPEN(IUNIT,FILE_OUT,IREADWRITE,IBLOCK,ISTATUS)
        CALL FTGHSP(IUNIT,NKEYS,NSPACE,ISTATUS)
        NNAXIS1=0
        NCOMMENT=0
        DO I=1,NKEYS
          CALL FTGREC(IUNIT,I,RECORD,ISTATUS)
          IF(RECORD(1:8).EQ.'NAXIS1  ') NNAXIS1=NNAXIS1+1
          IF(RECORD(1:8).EQ.'COMMENT ') NCOMMENT=NCOMMENT+1
        END DO
        CALL FTGKYS(IUNIT,'OBJECT',COBJECT,COMMENT,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status reading output header',ISTATUS,0)
        CALL CHECK_STR('header template: OBJECT copied',COBJECT,'TESTOBJ')
        CALL CHECK_INT('header template: number of keywords',NKEYS, &
         NKEYS_OWN+1)
        CALL CHECK_INT('header template: NAXIS1 not duplicated',NNAXIS1,1)
        CALL CHECK_INT('header template: COMMENT lines not duplicated', &
         NCOMMENT,2)
        CALL SLEEFITS(FILE_OUT,.FALSE.,0,4,.FALSE.,0)
        CALL CHECK_TRUE('header template: pixel values', &
         ALL(IMAGEN(1:NX1,1:NX2,4).EQ.F))
!------------------------------------------------------------------------------
! header template with wavelength calibration and an uncalibrated buffer
! (#3): the calibration keywords copied from the template are removed, and
! the file is not read back as calibrated
        CALL WRITE_TEMPLATE('WAVE',21000.0,2.5)
        CALL DELETE_FILE(FILE_OUTW)
        CALL SESCRFITS(FILE_OUTW,3,FILE_HDRW)             !answer: <empty>
        ISTATUS=0
        CALL FTOPEN(IUNIT,FILE_OUTW,0,IBLOCK,ISTATUS)
        CALL FTGKYS(IUNIT,'OBJECT',COBJECT,COMMENT,ISTATUS)
        CALL CHECK_INT('wavelength template: CFITSIO status',ISTATUS,0)
        CALL CHECK_STR('wavelength template: OBJECT copied',COBJECT,'WAVEOBJ')
        CALL FTGKYS(IUNIT,'CTYPE1',CVAL,COMMENT,ISTATUS)
        CALL CHECK_TRUE('wavelength template: CTYPE1 removed',ISTATUS.NE.0)
        ISTATUS=0
        CALL FTGKYE(IUNIT,'CRVAL1',RVAL,COMMENT,ISTATUS)
        CALL CHECK_TRUE('wavelength template: CRVAL1 removed',ISTATUS.NE.0)
        ISTATUS=0
        CALL FTGKYE(IUNIT,'CD1_1',RVAL,COMMENT,ISTATUS)
        CALL CHECK_TRUE('wavelength template: CD1_1 removed',ISTATUS.NE.0)
        ISTATUS=0
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL SLEEFITS(FILE_OUTW,.FALSE.,0,5,.FALSE.,0)
        CALL CHECK_TRUE('wavelength template: read back not calibrated', &
         .NOT.LWAVECAL(5))
! header template with celestial WCS: kept
        CALL WRITE_TEMPLATE('RA---TAN',150.0,-1.E-4)
        CALL DELETE_FILE(FILE_OUTW)
        CALL SESCRFITS(FILE_OUTW,3,FILE_HDRW)             !answer: <empty>
        ISTATUS=0
        CALL FTOPEN(IUNIT,FILE_OUTW,0,IBLOCK,ISTATUS)
        CALL FTGKYS(IUNIT,'CTYPE1',CVAL,COMMENT,ISTATUS)
        CALL FTGKYE(IUNIT,'CRVAL1',RVAL,COMMENT,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('celestial template: CFITSIO status',ISTATUS,0)
        CALL CHECK_STR('celestial template: CTYPE1 kept',CVAL,'RA---TAN')
        CALL CHECK_REAL('celestial template: CRVAL1 kept',RVAL,150.0, &
         0.0,0.0)
!------------------------------------------------------------------------------
        CALL DELETE_FILE(FILE_CUBE)
        CALL DELETE_FILE(FILE_MEF)
        CALL DELETE_FILE(FILE_EXT1)
        CALL DELETE_FILE(FILE_CMP)
        CALL DELETE_FILE(FILE_CUBEW)
        CALL DELETE_FILE(FILE_CUBEF)
        CALL DELETE_FILE(FILE_FRI2D)
        CALL DELETE_FILE(FILE_FRICUBE)
        CALL DELETE_FILE(FILE_HDR)
        CALL DELETE_FILE(FILE_OUT)
        CALL DELETE_FILE(FILE_HDRW)
        CALL DELETE_FILE(FILE_OUTW)
        CALL DELETE_FILE(FILE_RSSCUBE)
        CALL Deallocate_Array_IMAGEN
        CALL Deallocate_Array_IMAGEN_
        CALL Deallocate_Array_LNULL
        CALL TEST_SUMMARY()
!
        CONTAINS
!------------------------------------------------------------------------------
! SUBROUTINE WRITE_TEMPLATE(CTYPE,VAL,DELT)
!
! Write the header template FILE_HDRW (2x2 image) with OBJECT='WAVEOBJ' and
! the axis-1 keywords CTYPE1=CTYPE, CUNIT1, CRPIX1=1, CRVAL1=VAL,
! CDELT1=DELT and CD1_1=DELT.
!------------------------------------------------------------------------------
        SUBROUTINE WRITE_TEMPLATE(CTYPE,VAL,DELT)
        CHARACTER*(*) CTYPE
        REAL VAL,DELT
!
        ISTATUS=0
        NAXES(1:2)=(/2,2/)
        CALL FTINIT(IUNIT,'!'//FILE_HDRW,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPKYS(IUNIT,'OBJECT','WAVEOBJ','object name',ISTATUS)
        CALL FTPKYS(IUNIT,'CTYPE1',CTYPE,'axis type',ISTATUS)
        CALL FTPKYS(IUNIT,'CUNIT1','Angstrom','units',ISTATUS)
        CALL FTPKYE(IUNIT,'CRPIX1',1.0,7,'reference pixel',ISTATUS)
        CALL FTPKYE(IUNIT,'CRVAL1',VAL,7,'value at CRPIX1',ISTATUS)
        CALL FTPKYE(IUNIT,'CDELT1',DELT,7,'increment',ISTATUS)
        CALL FTPKYE(IUNIT,'CD1_1',DELT,7,'increment',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,4,(/1.0,2.0,3.0,4.0/),ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing template '//TRIM(CTYPE), &
         ISTATUS,0)
        END SUBROUTINE WRITE_TEMPLATE
!------------------------------------------------------------------------------
! SUBROUTINE CHECK_SAVED_CUBE(LABEL,NBUFF,LERR,CEXP)
!
! Save buffer NBUFF as a 3D cube in FILE_RSSCUBE with SESCRCUBE (LERR: the
! buffer contains errors), read the file and check that its dimensions are
! NX1 x NX2 x NX3 and its values those of CEXP (relative tolerance 1E-6).
!------------------------------------------------------------------------------
        SUBROUTINE CHECK_SAVED_CUBE(LABEL,NBUFF,LERR,CEXP)
        CHARACTER*(*) LABEL
        INTEGER NBUFF
        LOGICAL LERR
        REAL CEXP(NX1,NX2,NX3)
!
        INTEGER NDIM,NAXESREAD(3)
        REAL CREAD(NX1,NX2,NX3)
        LOGICAL LOKSAVE,ANYNUL
!
        CALL DELETE_FILE(FILE_RSSCUBE)
        CALL SESCRCUBE(FILE_RSSCUBE,NBUFF,LERR,LOKSAVE)
        CALL CHECK_TRUE(LABEL//': cube saved',LOKSAVE)
        ISTATUS=0
        CALL FTOPEN(IUNIT,FILE_RSSCUBE,0,IBLOCK,ISTATUS)
        CALL FTGIDM(IUNIT,NDIM,ISTATUS)
        CALL FTGISZ(IUNIT,3,NAXESREAD,ISTATUS)
        CALL FTGPVE(IUNIT,1,1,NX1*NX2*NX3,0.0,CREAD,ANYNUL,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT(LABEL//': CFITSIO status reading cube',ISTATUS,0)
        CALL CHECK_INT(LABEL//': cube NAXIS',NDIM,3)
        CALL CHECK_TRUE(LABEL//': cube dimensions', &
         ALL(NAXESREAD.EQ.(/NX1,NX2,NX3/)))
        CALL CHECK_TRUE(LABEL//': cube values', &
         ALL(ABS(CREAD-CEXP).LE.1.E-6*ABS(CEXP)))
        END SUBROUTINE CHECK_SAVED_CUBE
!------------------------------------------------------------------------------
! SUBROUTINE CHECK_CUBE_WAVECAL(LABEL,LEXP)
!
! Check the wavelength calibration along NAXIS3 of FILE_RSSCUBE: if LEXP,
! CTYPE3='WAVE', CUNIT3='m', CRPIX3, CRVAL3 and CDELT3=CD3_3 as in
! FILE_CUBEW; otherwise, CRVAL3 must be absent.
!------------------------------------------------------------------------------
        SUBROUTINE CHECK_CUBE_WAVECAL(LABEL,LEXP)
        CHARACTER*(*) LABEL
        LOGICAL LEXP
!
        REAL VAL
!
        ISTATUS=0
        CALL FTOPEN(IUNIT,FILE_RSSCUBE,0,IBLOCK,ISTATUS)
        IF(LEXP)THEN
          CALL FTGKYS(IUNIT,'CTYPE3',CVAL,COMMENT,ISTATUS)
          CALL CHECK_STR(LABEL//': CTYPE3',CVAL,'WAVE')
          CALL FTGKYS(IUNIT,'CUNIT3',CVAL,COMMENT,ISTATUS)
          CALL CHECK_STR(LABEL//': CUNIT3',CVAL,'m')
          CALL FTGKYE(IUNIT,'CRPIX3',VAL,COMMENT,ISTATUS)
          CALL CHECK_REAL(LABEL//': CRPIX3',VAL,CRPIX3,1.E-6,0.0)
          CALL FTGKYE(IUNIT,'CRVAL3',VAL,COMMENT,ISTATUS)
          CALL CHECK_REAL(LABEL//': CRVAL3',VAL,CRVAL3,1.E-6,0.0)
          CALL FTGKYE(IUNIT,'CDELT3',VAL,COMMENT,ISTATUS)
          CALL CHECK_REAL(LABEL//': CDELT3',VAL,CD3_3,1.E-6,0.0)
          CALL CHECK_INT(LABEL//': CFITSIO status (keywords)',ISTATUS,0)
        ELSE
          CALL FTGKYE(IUNIT,'CRVAL3',VAL,COMMENT,ISTATUS)
          CALL CHECK_INT(LABEL//': no CRVAL3',ISTATUS,202)
        END IF
        ISTATUS=0
        CALL FTCLOS(IUNIT,ISTATUS)
        END SUBROUTINE CHECK_CUBE_WAVECAL
        END PROGRAM FITSIO_INTERACTIVE_DRIVER
