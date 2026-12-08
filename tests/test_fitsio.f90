!------------------------------------------------------------------------------
! Unit tests for SLEEFITS and SESCRFITS (paths that do not read from stdin).
!
! Test image: F(J,I) = 100*I + J + 0.25 (exactly representable as REAL*4),
! with J = 1..NX1 along NAXIS1 and I = 1..NX2 along NAXIS2 (non-square, to
! detect swapped axes). In the file with null values, pixel (JNULL,INULL)
! is NaN.
!
! The expected orientation for each IROTATE value is the convention
! implemented in SLEEFITS (regression test):
!     IROTATE=0          : IMAGEN(J,I)           = F(J,I)
!     IROTATE=90,-270    : IMAGEN(NX2-I+1,J)     = F(J,I)
!     IROTATE=180,-180   : IMAGEN(NX1-J+1,NX2-I+1) = F(J,I)
!     IROTATE=270,-90    : IMAGEN(I,NX1-J+1)     = F(J,I)
! and the null mask LNULL must follow the same transformation.
!
! MEGARA LCB RSS images (MEGARA_FIBERS, called by SLEEFITS): synthetic
! files written by WRITE_MEGARA (primary image NXMEG x NY with INSTRUME,
! and a FIBERS extension with the fibre keywords) are read with the
! extension given in the name ("[0]"), so that no question is asked.
! The MEGARA image is also saved as a cube with the hexagons resampled
! onto square pixels (SESCRMEGCUBE), which is read back with CFITSIO.
!
! FRIDA RSS images stored as 2D images (FRIDA_RSS, called by SLEEFITS):
! synthetic files written by WRITE_FRIDA (image NXFRI x NY with INSTRUME,
! NSLWIDTH=2, NIFU and the slice IDs SLCID01 to SLCID30, as in FRIDA:
! 1,30,2,29,...,15,16).
!------------------------------------------------------------------------------
        PROGRAM TEST_FITSIO
        USE TEST_UTILS
        USE Dynamic_Array_IMAGEN
        USE Dynamic_Array_IMAGEN_
        USE Dynamic_Array_LNULL
        USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_VALUE,IEEE_QUIET_NAN
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        INCLUDE 'interface_imagen_.inc'
        INCLUDE 'interface_lnull.inc'
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
        INCLUDE 'frida.inc'
!
        INTEGER NX1,NX2
        PARAMETER (NX1=7,NX2=5)
        INTEGER JNULL,INULL
        PARAMETER (JNULL=2,INULL=1)
        INTEGER IUNIT
        PARAMETER (IUNIT=90)          !SLEEFITS and SESCRFITS use 80, 82, 83
        CHARACTER*(*) FILE_RT,FILE_NULL,FILE_I16,FILE_1D,FILE_WCS,FILE_RTW
        PARAMETER (FILE_RT='tmp_fitsio_roundtrip.fits')
        PARAMETER (FILE_NULL='tmp_fitsio_null.fits')
        PARAMETER (FILE_I16='tmp_fitsio_int16.fits')
        PARAMETER (FILE_1D='tmp_fitsio_1d.fits')
        PARAMETER (FILE_WCS='tmp_fitsio_wcs.fits')
        PARAMETER (FILE_RTW='tmp_fitsio_roundtrip_wave.fits')
        CHARACTER*(*) FILE_MEG
        PARAMETER (FILE_MEG='tmp_fitsio_megara.fits')
        INTEGER NXMEG
        PARAMETER (NXMEG=3)
        REAL DMEG                         !distance between adjacent fibres
        PARAMETER (DMEG=0.443)
        REAL PSMEG                     !plate scale (arcsec/mm, PSCALE)
        PARAMETER (PSMEG=2.0)
        REAL XEXP,YEXP
        CHARACTER*(*) FILE_MCUBE
        PARAMETER (FILE_MCUBE='tmp_fitsio_megcube.fits')
        REAL PIXMC                       !pixel size of the MEGARA cube
        PARAMETER (PIXMC=0.6)
        LOGICAL LOKMC,ANYF
        INTEGER NXG,NYG,NFOUND,NOK,BLOCKSIZE
        INTEGER NAX3(3)
        REAL X0G,Y0G,RKEY
        REAL SYM(NYMAX)
        CHARACTER*72 CCOM
        CHARACTER*20 CKEY
        REAL, ALLOCATABLE :: FCUBE(:,:,:),FM(:,:)
        CHARACTER*(*) FILE_FRI
        PARAMETER (FILE_FRI='tmp_fitsio_frida.fits')
        INTEGER NXFRI
        PARAMETER (NXFRI=4)
        INTEGER IDFRI(NSLCIDFRIDA)     !slice IDs written by WRITE_FRIDA
        INTEGER RSSCUBE_STATUS
        LOGICAL IFU_AVAILABLE
!
        INTEGER I,J,K,NBAD
        INTEGER IROT(7)
        INTEGER ISTATUS
        INTEGER NAXES(2)
        INTEGER JDATA(4*3)
        REAL F(NX1,NX2),FNULL(NX1,NX2)
        REAL FDATA(6)
        CHARACTER*60 CNAME
        LOGICAL WAVECTYPE
! global variables (COMMONs) shared with SLEEFITS and SESCRFITS
        INTEGER NAXIS(2,NMAXBUFF)
        LOGICAL ANYNULL
        REAL CRPIX1(NMAXBUFF),CRVAL1(NMAXBUFF),CDELT1(NMAXBUFF)
        LOGICAL LWAVECAL(NMAXBUFF)
        CHARACTER*20 CTYPE1(NMAXBUFF),CUNIT1(NMAXBUFF)
        REAL PHOTFLAM(NMAXBUFF),PHOTZPT(NMAXBUFF),EXPTIME(NMAXBUFF)
        LOGICAL L_PHOTFLAM(NMAXBUFF),L_PHOTZPT(NMAXBUFF)
        LOGICAL L_EXPTIME(NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKANYNULL/ANYNULL
        COMMON/BLKWAVECAL1/CRPIX1,CRVAL1,CDELT1
        COMMON/BLKWAVECAL2/LWAVECAL
        COMMON/BLKWAVECAL3/CTYPE1,CUNIT1
        COMMON/BLK_HSTFLUX1/L_PHOTFLAM,L_PHOTZPT,L_EXPTIME
        COMMON/BLK_HSTFLUX2/PHOTFLAM,PHOTZPT,EXPTIME
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        INTEGER NSLICES(NMAXBUFF),ISLICE1(NMAXBUFF),ISLICEDIR(NMAXBUFF)
        COMMON/BLKSLICENUM/NSLICES,ISLICE1,ISLICEDIR
!------------------------------------------------------------------------------
        CALL Initialize_Dynamic_Array_IMAGEN
        CALL Initialize_Dynamic_Array_IMAGEN_
        CALL Initialize_Dynamic_Array_LNULL
!
        DO I=1,NX2
          DO J=1,NX1
            F(J,I)=100.0*REAL(I)+REAL(J)+0.25
          END DO
        END DO
        FNULL=F
        FNULL(JNULL,INULL)=IEEE_VALUE(1.0,IEEE_QUIET_NAN)
!------------------------------------------------------------------------------
! round trip: SESCRFITS (buffer 1) -> SLEEFITS (buffer 2)
        CALL DELETE_FILE(FILE_RT)
        LWAVECAL=.FALSE.
        IMAGEN(1:NX1,1:NX2,1)=F
        NAXIS(1,1)=NX1
        NAXIS(2,1)=NX2
        CALL SESCRFITS(FILE_RT,1,'none')
        CALL SLEEFITS(FILE_RT,.FALSE.,0,2,.FALSE.,0)
        CALL CHECK_INT('round trip NAXIS1',NAXIS(1,2),NX1)
        CALL CHECK_INT('round trip NAXIS2',NAXIS(2,2),NX2)
        CALL CHECK_TRUE('round trip pixel values', &
         ALL(IMAGEN(1:NX1,1:NX2,2).EQ.F))
        CALL CHECK_TRUE('round trip ANYNULL=.FALSE.',.NOT.ANYNULL)
        CALL CHECK_TRUE('round trip LNULL all .FALSE.', &
         .NOT.ANY(LNULL(1:NX1,1:NX2,2)))
        CALL CHECK_TRUE('round trip LWAVECAL=.FALSE. (no CRVAL1/CDELT1)', &
         .NOT.LWAVECAL(2))
!------------------------------------------------------------------------------
! null value (NaN) and image orientation
        CALL DELETE_FILE(FILE_NULL)
        IMAGEN(1:NX1,1:NX2,1)=FNULL
        CALL SESCRFITS(FILE_NULL,1,'none')
        IROT=(/0,90,180,270,-90,-180,-270/)
        DO K=1,7
          CALL SLEEFITS(FILE_NULL,.FALSE.,IROT(K),3,.FALSE.,0)
          WRITE(CNAME,'(A,I0)') 'IROTATE=',IROT(K)
          CALL CHECK_TRUE(TRIM(CNAME)//' ANYNULL=.TRUE.',ANYNULL)
          CALL CHECK_ORIENTATION(TRIM(CNAME),IROT(K),3)
        END DO
!------------------------------------------------------------------------------
! LBOX9=.TRUE.: the image is returned in IMAGEN_ and NAXIS is not modified
        NAXIS(1,4)=-1
        NAXIS(2,4)=-1
        IMAGEN_(1:NX1,1:NX2)=-1.0
        CALL SLEEFITS(FILE_RT,.FALSE.,0,4,.TRUE.,0)
        CALL CHECK_TRUE('LBOX9 image returned in IMAGEN_', &
         ALL(IMAGEN_(1:NX1,1:NX2).EQ.F))
        CALL CHECK_TRUE('LBOX9 NAXIS of buffer unchanged', &
         (NAXIS(1,4).EQ.-1).AND.(NAXIS(2,4).EQ.-1))
!------------------------------------------------------------------------------
! BITPIX=16 (integer reading path), 4x3 image with values 10*I+J
        DO I=1,3
          DO J=1,4
            JDATA((I-1)*4+J)=10*I+J
          END DO
        END DO
        ISTATUS=0
        NAXES=(/4,3/)
        CALL FTINIT(IUNIT,'!'//FILE_I16,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,16,2,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPPRJ(IUNIT,1,1,12,JDATA,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing BITPIX=16 file',ISTATUS,0)
        CALL SLEEFITS(FILE_I16,.FALSE.,0,5,.FALSE.,0)
        CALL CHECK_INT('BITPIX=16 NAXIS1',NAXIS(1,5),4)
        CALL CHECK_INT('BITPIX=16 NAXIS2',NAXIS(2,5),3)
        NBAD=0
        DO I=1,3
          DO J=1,4
            IF(IMAGEN(J,I,5).NE.REAL(10*I+J)) NBAD=NBAD+1
          END DO
        END DO
        CALL CHECK_INT('BITPIX=16 mismatched pixels',NBAD,0)
!------------------------------------------------------------------------------
! NAXIS=1 (single spectrum)
        FDATA=(/1.5,2.5,3.5,4.5,5.5,6.5/)
        ISTATUS=0
        NAXES(1)=6
        CALL FTINIT(IUNIT,'!'//FILE_1D,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,1,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPPRE(IUNIT,1,1,6,FDATA,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing NAXIS=1 file',ISTATUS,0)
        CALL SLEEFITS(FILE_1D,.FALSE.,0,6,.FALSE.,0)
        CALL CHECK_INT('NAXIS=1 NAXIS1',NAXIS(1,6),6)
        CALL CHECK_INT('NAXIS=1 NAXIS2',NAXIS(2,6),1)
        CALL CHECK_TRUE('NAXIS=1 pixel values',ALL(IMAGEN(1:6,1,6).EQ.FDATA))
!------------------------------------------------------------------------------
! wavelength calibration keywords and HST photometry keywords (IBUFF<>0):
! EXPTIME present, PHOTFLAM and PHOTZPT absent
        ISTATUS=0
        NAXES=(/NX1,NX2/)
        CALL FTINIT(IUNIT,'!'//FILE_WCS,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.FALSE.,ISTATUS)
        CALL FTPKYS(IUNIT,'CTYPE1','WAVE','wavelength axis',ISTATUS)
        CALL FTPKYS(IUNIT,'CUNIT1','Angstrom','units',ISTATUS)
        CALL FTPKYE(IUNIT,'CRPIX1',1.5,7,'reference pixel',ISTATUS)
        CALL FTPKYE(IUNIT,'CRVAL1',5000.0,7,'wavelength at CRPIX1',ISTATUS)
        CALL FTPKYE(IUNIT,'CDELT1',2.5,7,'dispersion',ISTATUS)
        CALL FTPKYE(IUNIT,'EXPTIME',300.0,7,'exposure time',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2,F,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing WCS file',ISTATUS,0)
        CALL SLEEFITS(FILE_WCS,.FALSE.,0,7,.FALSE.,7)
        CALL CHECK_TRUE('LWAVECAL=.TRUE.',LWAVECAL(7))
        CALL CHECK_REAL('CRPIX1',CRPIX1(7),1.5,1.E-6,0.0)
        CALL CHECK_REAL('CRVAL1',CRVAL1(7),5000.0,1.E-6,0.0)
        CALL CHECK_REAL('CDELT1',CDELT1(7),2.5,1.E-6,0.0)
        CALL CHECK_STR('CTYPE1',CTYPE1(7),'WAVE')
        CALL CHECK_STR('CUNIT1',CUNIT1(7),'Angstrom')
        CALL CHECK_TRUE('L_EXPTIME=.TRUE.',L_EXPTIME(7))
        CALL CHECK_REAL('EXPTIME',EXPTIME(7),300.0,1.E-6,0.0)
        CALL CHECK_TRUE('L_PHOTFLAM=.FALSE.',.NOT.L_PHOTFLAM(7))
        CALL CHECK_TRUE('L_PHOTZPT=.FALSE.',.NOT.L_PHOTZPT(7))
        CALL CHECK_TRUE('WCS file pixel values', &
         ALL(IMAGEN(1:NX1,1:NX2,7).EQ.F))
! wavelength calibration with rotation: with IROTATE=+-180 the X axis is
! reversed, so CRPIX1 -> NAXIS1-CRPIX1+1 and CDELT1 -> -CDELT1, and the
! wavelength of the new pixel X'=NX1 (original pixel 1) must not change;
! with IROTATE=+-90 and +-270 the calibration is not applicable
        IROT=(/180,-180,90,270,-90,-270,0/)
        DO K=1,6
          CALL SLEEFITS(FILE_WCS,.FALSE.,IROT(K),8,.FALSE.,0)
          WRITE(CNAME,'(A,I0)') 'WCS file IROTATE=',IROT(K)
          IF(ABS(IROT(K)).EQ.180)THEN
            CALL CHECK_TRUE(TRIM(CNAME)//' LWAVECAL=.TRUE.',LWAVECAL(8))
            CALL CHECK_REAL(TRIM(CNAME)//' CRPIX1',CRPIX1(8), &
             REAL(NX1)-1.5+1.0,1.E-6,0.0)
            CALL CHECK_REAL(TRIM(CNAME)//' CDELT1',CDELT1(8),-2.5,1.E-6,0.0)
            CALL CHECK_REAL(TRIM(CNAME)//' CRVAL1',CRVAL1(8),5000.0, &
             1.E-6,0.0)
            CALL CHECK_REAL(TRIM(CNAME)//' wavelength at X=NAXIS1', &
             (REAL(NX1)-CRPIX1(8))*CDELT1(8)+CRVAL1(8), &
             (1.0-1.5)*2.5+5000.0,1.E-6,0.0)
          ELSE
            CALL CHECK_TRUE(TRIM(CNAME)//' LWAVECAL=.FALSE.', &
             .NOT.LWAVECAL(8))
          END IF
        END DO
!------------------------------------------------------------------------------
! accepted values of CTYPE1 (WAVECTYPE): case and blanks are ignored
        CALL CHECK_TRUE('WAVECTYPE WAVE',WAVECTYPE('WAVE'))
        CALL CHECK_TRUE('WAVECTYPE AWAV',WAVECTYPE('AWAV'))
        CALL CHECK_TRUE('WAVECTYPE wavelength',WAVECTYPE(' wavelength'))
        CALL CHECK_TRUE('WAVECTYPE Lambda',WAVECTYPE('Lambda  '))
        CALL CHECK_TRUE('WAVECTYPE WAVE-LOG rejected',.NOT.WAVECTYPE('WAVE-LOG'))
        CALL CHECK_TRUE('WAVECTYPE LINEAR rejected',.NOT.WAVECTYPE('LINEAR'))
        CALL CHECK_TRUE('WAVECTYPE RA---TAN rejected',.NOT.WAVECTYPE('RA---TAN'))
        CALL CHECK_TRUE('WAVECTYPE blank rejected',.NOT.WAVECTYPE(' '))
! wavelength calibration accepted or rejected by SLEEFITS (buffer 9):
! CTYPE1 absent, celestial CTYPE1, lowercase 'lambda', CD1_1 instead of
! CDELT1, and CDELT1=0
        CALL WRITE_WCS(' ','CDELT1',2.5)
        CALL SLEEFITS(FILE_WCS,.FALSE.,0,9,.FALSE.,0)
        CALL CHECK_TRUE('no CTYPE1: LWAVECAL=.FALSE.',.NOT.LWAVECAL(9))
        CALL WRITE_WCS('RA---TAN','CDELT1',2.5)
        CALL SLEEFITS(FILE_WCS,.FALSE.,0,9,.FALSE.,0)
        CALL CHECK_TRUE('CTYPE1=RA---TAN: LWAVECAL=.FALSE.',.NOT.LWAVECAL(9))
        CALL CHECK_REAL('CTYPE1=RA---TAN: CDELT1 set to 0',CDELT1(9),0.0, &
         0.0,0.0)
        CALL WRITE_WCS('lambda','CDELT1',2.5)
        CALL SLEEFITS(FILE_WCS,.FALSE.,0,9,.FALSE.,0)
        CALL CHECK_TRUE('CTYPE1=lambda: LWAVECAL=.TRUE.',LWAVECAL(9))
        CALL WRITE_WCS('AWAV','CD1_1',-1.25)
        CALL SLEEFITS(FILE_WCS,.FALSE.,0,9,.FALSE.,0)
        CALL CHECK_TRUE('CD1_1: LWAVECAL=.TRUE.',LWAVECAL(9))
        CALL CHECK_REAL('CD1_1: CDELT1',CDELT1(9),-1.25,0.0,0.0)
        CALL CHECK_STR('CD1_1: CTYPE1',CTYPE1(9),'AWAV')
        CALL CHECK_STR('CD1_1: CUNIT1 (absent)',CUNIT1(9),' ')
        CALL WRITE_WCS('WAVE','CDELT1',0.0)
        CALL SLEEFITS(FILE_WCS,.FALSE.,0,9,.FALSE.,0)
        CALL CHECK_TRUE('CDELT1=0: LWAVECAL=.FALSE.',.NOT.LWAVECAL(9))
!------------------------------------------------------------------------------
! round trip of the wavelength calibration: SESCRFITS (buffer 1, calibrated)
! -> SLEEFITS (buffer 10)
        CALL DELETE_FILE(FILE_RTW)
        IMAGEN(1:NX1,1:NX2,1)=F
        NAXIS(1,1)=NX1
        NAXIS(2,1)=NX2
        LWAVECAL(1)=.TRUE.
        CRPIX1(1)=3.0
        CRVAL1(1)=21234.5
        CDELT1(1)=-2.75
        CTYPE1(1)='AWAV'
        CUNIT1(1)='Angstrom'
        CALL SESCRFITS(FILE_RTW,1,'none')
        CALL SLEEFITS(FILE_RTW,.FALSE.,0,10,.FALSE.,0)
        CALL CHECK_TRUE('round trip with calibration: pixel values', &
         ALL(IMAGEN(1:NX1,1:NX2,10).EQ.F))
        CALL CHECK_TRUE('round trip with calibration: LWAVECAL',LWAVECAL(10))
        CALL CHECK_REAL('round trip with calibration: CRPIX1',CRPIX1(10), &
         3.0,0.0,0.0)
        CALL CHECK_REAL('round trip with calibration: CRVAL1',CRVAL1(10), &
         21234.5,0.0,0.0)
        CALL CHECK_REAL('round trip with calibration: CDELT1',CDELT1(10), &
         -2.75,0.0,0.0)
        CALL CHECK_STR('round trip with calibration: CTYPE1',CTYPE1(10), &
         'AWAV')
        CALL CHECK_STR('round trip with calibration: CUNIT1',CUNIT1(10), &
         'Angstrom')
!------------------------------------------------------------------------------
! MEGARA LCB RSS image with a FIBERS extension (buffer 11)
        CALL WRITE_MEGARA('MEGARA',NFIBMEGARA,.TRUE.,.FALSE.,PSMEG)
        CALL SLEEFITS(FILE_MEG//'[0]',.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_INT('MEGARA: NAXIS2',NAXIS(2,11),NFIBMEGARA)
        CALL CHECK_TRUE('MEGARA: LMEGARA',LMEGARA(11))
        CALL MEGARA_POS(300,XEXP,YEXP)
        CALL CHECK_REAL('MEGARA: X of fibre 300 (arcsec)',XFIB(300,11), &
         PSMEG*XEXP,1.E-5,1.E-6)
        CALL CHECK_REAL('MEGARA: Y of fibre 300 (arcsec)',YFIB(300,11), &
         PSMEG*YEXP,1.E-5,1.E-6)
        CALL CHECK_STR('MEGARA: units',CFIBUNIT(11),'arcsec')
        CALL CHECK_INT('MEGARA: valid fibre',IFIBFLAG(1,11),1)
        CALL CHECK_INT('MEGARA: inactive fibre (FIB005_A=F)', &
         IFIBFLAG(5,11),2)
        CALL CHECK_INT('MEGARA: invalid fibre (FIB623_V=F)', &
         IFIBFLAG(NFIBMEGARA,11),2)
        CALL CHECK_INT('MEGARA: sky fibre (bundle 93)',IFIBFLAG(610,11),0)
        CALL CHECK_INT('MEGARA: number of sky fibres', &
         COUNT(IFIBFLAG(:,11).EQ.0),7)
        CALL CHECK_REAL('MEGARA: HEXSIZE (sky fibres excluded, arcsec)', &
         HEXSIZE(11),PSMEG*DMEG,1.E-4,0.0)
! SESCRMEGCUBE: cube from the MEGARA image of buffer 11 (values 100*K+I in
! column K and row I), with a wavelength calibration; plane K must be
! MEGARA_RASTER of column K
        DO I=1,NFIBMEGARA
          DO K=1,NXMEG
            IMAGEN(K,I,11)=100.0*REAL(K)+REAL(I)
          END DO
        END DO
        LWAVECAL(11)=.TRUE.
        CRPIX1(11)=2.0
        CRVAL1(11)=6000.0
        CDELT1(11)=0.5
        CTYPE1(11)='AWAV'
        CUNIT1(11)='Angstrom'
        CALL DELETE_FILE(FILE_MCUBE)
        CALL SESCRMEGCUBE(FILE_MCUBE,11,11,PIXMC,.TRUE.,.FALSE.,LOKMC)
        CALL CHECK_TRUE('SESCRMEGCUBE: written',LOKMC)
        CALL MEGARA_GRID(11,PIXMC,NXG,NYG,X0G,Y0G)
        ALLOCATE(FCUBE(NXG,NYG,NXMEG),FM(NXG,NYG))
        ISTATUS=0
        CALL FTOPEN(IUNIT,FILE_MCUBE,0,BLOCKSIZE,ISTATUS)
        CALL FTGKNJ(IUNIT,'NAXIS',1,3,NAX3,NFOUND,ISTATUS)
        CALL CHECK_TRUE('SESCRMEGCUBE: dimensions',(NFOUND.EQ.3).AND. &
         (NAX3(1).EQ.NXG).AND.(NAX3(2).EQ.NYG).AND.(NAX3(3).EQ.NXMEG))
        CALL FTGPVE(IUNIT,1,1,NXG*NYG*NXMEG,0.0,FCUBE,ANYF,ISTATUS)
        CALL FTGKYS(IUNIT,'CTYPE1',CKEY,CCOM,ISTATUS)
        CALL CHECK_STR('SESCRMEGCUBE: CTYPE1',CKEY,'XOFFSET')
        CALL FTGKYS(IUNIT,'CUNIT2',CKEY,CCOM,ISTATUS)
        CALL CHECK_STR('SESCRMEGCUBE: CUNIT2',CKEY,'arcsec')
        CALL FTGKYE(IUNIT,'CRPIX1',RKEY,CCOM,ISTATUS)
        CALL CHECK_REAL('SESCRMEGCUBE: CRPIX1',RKEY,1.0-X0G/PIXMC,1.E-6,1.E-6)
        CALL FTGKYE(IUNIT,'CRPIX2',RKEY,CCOM,ISTATUS)
        CALL CHECK_REAL('SESCRMEGCUBE: CRPIX2',RKEY,1.0-Y0G/PIXMC,1.E-6,1.E-6)
        CALL FTGKYE(IUNIT,'CDELT1',RKEY,CCOM,ISTATUS)
        CALL CHECK_REAL('SESCRMEGCUBE: CDELT1',RKEY,PIXMC,1.E-6,0.0)
        CALL FTGKYS(IUNIT,'CTYPE3',CKEY,CCOM,ISTATUS)
        CALL CHECK_STR('SESCRMEGCUBE: CTYPE3',CKEY,'AWAV')
        CALL FTGKYS(IUNIT,'CUNIT3',CKEY,CCOM,ISTATUS)
        CALL CHECK_STR('SESCRMEGCUBE: CUNIT3',CKEY,'Angstrom')
        CALL FTGKYE(IUNIT,'CRPIX3',RKEY,CCOM,ISTATUS)
        CALL CHECK_REAL('SESCRMEGCUBE: CRPIX3',RKEY,2.0,0.0,0.0)
        CALL FTGKYE(IUNIT,'CRVAL3',RKEY,CCOM,ISTATUS)
        CALL CHECK_REAL('SESCRMEGCUBE: CRVAL3',RKEY,6000.0,0.0,0.0)
        CALL FTGKYE(IUNIT,'CDELT3',RKEY,CCOM,ISTATUS)
        CALL CHECK_REAL('SESCRMEGCUBE: CDELT3',RKEY,0.5,0.0,0.0)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('SESCRMEGCUBE: CFITSIO status reading the cube', &
         ISTATUS,0)
        NOK=0
        DO K=1,NXMEG
          SYM(1:NFIBMEGARA)=IMAGEN(K,1:NFIBMEGARA,11)
          CALL MEGARA_RASTER(11,SYM,PIXMC,.TRUE.,.FALSE.,NXG,NYG,X0G,Y0G,FM)
          IF(ALL(ABS(FCUBE(:,:,K)-FM).LE.1.E-6*ABS(FM))) NOK=NOK+1
        END DO
        CALL CHECK_INT('SESCRMEGCUBE: planes = MEGARA_RASTER',NOK,NXMEG)
        CALL CHECK_REAL('SESCRMEGCUBE: flux of the last plane', &
         SUM(FCUBE(:,:,NXMEG)),SUM(SYM(1:NFIBMEGARA), &
         MASK=(IFIBFLAG(:,11).NE.0)),1.E-5,0.0)
! error cube: errors 2 in buffer 12 (no fibre geometry), geometry and
! wavelength calibration of buffer 11, contributions in quadrature
        NAXIS(:,12)=NAXIS(:,11)
        IMAGEN(1:NXMEG,1:NFIBMEGARA,12)=2.0
        CALL DELETE_FILE(FILE_MCUBE)
        CALL SESCRMEGCUBE(FILE_MCUBE,12,11,PIXMC,.FALSE.,.TRUE.,LOKMC)
        CALL CHECK_TRUE('SESCRMEGCUBE errors: written',LOKMC)
        CALL FTOPEN(IUNIT,FILE_MCUBE,0,BLOCKSIZE,ISTATUS)
        CALL FTGPVE(IUNIT,1,1,NXG*NYG*NXMEG,0.0,FCUBE,ANYF,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        SYM=2.0
        CALL MEGARA_RASTER(11,SYM,PIXMC,.FALSE.,.TRUE.,NXG,NYG,X0G,Y0G,FM)
        CALL CHECK_TRUE('SESCRMEGCUBE errors: planes in quadrature', &
         ALL(ABS(FCUBE(:,:,1)-FM).LE.1.E-6*FM).AND. &
         ALL(ABS(FCUBE(:,:,NXMEG)-FM).LE.1.E-6*FM))
! not written: no MEGARA geometry, pixel size 0
        CALL DELETE_FILE(FILE_MCUBE)
        CALL SESCRMEGCUBE(FILE_MCUBE,11,12,PIXMC,.TRUE.,.FALSE.,LOKMC)
        CALL CHECK_TRUE('SESCRMEGCUBE: not without MEGARA geometry', &
         .NOT.LOKMC)
        CALL SESCRMEGCUBE(FILE_MCUBE,11,11,0.0,.TRUE.,.FALSE.,LOKMC)
        CALL CHECK_TRUE('SESCRMEGCUBE: not with pixel size 0',.NOT.LOKMC)
        DEALLOCATE(FCUBE,FM)
        NAXIS(:,12)=0
        LWAVECAL(11)=.FALSE.
! FUNIT='mm' without PSCALE: positions kept in mm
        CALL WRITE_MEGARA('MEGARA',NFIBMEGARA,.TRUE.,.FALSE.,0.0)
        CALL SLEEFITS(FILE_MEG//'[0]',.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_TRUE('MEGARA without PSCALE: LMEGARA',LMEGARA(11))
        CALL CHECK_STR('MEGARA without PSCALE: units',CFIBUNIT(11),'mm')
        CALL CHECK_REAL('MEGARA without PSCALE: X of fibre 300', &
         XFIB(300,11),XEXP,1.E-5,1.E-6)
        CALL CHECK_REAL('MEGARA without PSCALE: HEXSIZE',HEXSIZE(11), &
         DMEG,1.E-4,0.0)
! without FUNIT: positions in arcsec (PSCALE is not used)
        CALL WRITE_MEGARA('MEGARA',NFIBMEGARA,.TRUE.,.FALSE.,-1.0)
        CALL SLEEFITS(FILE_MEG//'[0]',.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_STR('MEGARA without FUNIT: units',CFIBUNIT(11),'arcsec')
        CALL CHECK_REAL('MEGARA without FUNIT: X of fibre 300', &
         XFIB(300,11),XEXP,1.E-5,1.E-6)
        CALL WRITE_MEGARA('MEGARA',NFIBMEGARA,.TRUE.,.FALSE.,PSMEG)
        CALL SLEEFITS(FILE_MEG//'[0]',.FALSE.,0,11,.FALSE.,0)
! the same file read with IROTATE=90: rows are no longer fibres
        CALL SLEEFITS(FILE_MEG//'[0]',.FALSE.,90,11,.FALSE.,0)
        CALL CHECK_TRUE('MEGARA: not with IROTATE=90',.NOT.LMEGARA(11))
! another instrument
        CALL WRITE_MEGARA('OTHER',NFIBMEGARA,.TRUE.,.FALSE.,PSMEG)
        CALL SLEEFITS(FILE_MEG//'[0]',.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_TRUE('MEGARA: not for INSTRUME=OTHER',.NOT.LMEGARA(11))
! NAXIS2 different from 623 (e.g. MOS mode)
        CALL WRITE_MEGARA('MEGARA',644,.TRUE.,.FALSE.,PSMEG)
        CALL SLEEFITS(FILE_MEG//'[0]',.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_TRUE('MEGARA: not with NAXIS2=644',.NOT.LMEGARA(11))
! no FIBERS extension
        CALL WRITE_MEGARA('MEGARA',NFIBMEGARA,.FALSE.,.FALSE.,PSMEG)
        CALL SLEEFITS(FILE_MEG,.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_TRUE('MEGARA: not without FIBERS',.NOT.LMEGARA(11))
! incomplete FIBERS extension (FIB300_Y missing)
        CALL WRITE_MEGARA('MEGARA',NFIBMEGARA,.TRUE.,.TRUE.,PSMEG)
        CALL SLEEFITS(FILE_MEG//'[0]',.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_TRUE('MEGARA: not with incomplete FIBERS', &
         .NOT.LMEGARA(11))
! a valid MEGARA image followed by another image in the same buffer
        CALL WRITE_MEGARA('MEGARA',NFIBMEGARA,.TRUE.,.FALSE.,PSMEG)
        CALL SLEEFITS(FILE_MEG//'[0]',.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_TRUE('MEGARA: LMEGARA again',LMEGARA(11))
        CALL SLEEFITS(FILE_RT,.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_TRUE('MEGARA: cleared by a new image',.NOT.LMEGARA(11))
!------------------------------------------------------------------------------
! FRIDA RSS image with slice IDs (buffer 11): 30 slices of 2 rows, read as
! an RSS image built from a cube 60x2xNXFRI with option -2 and
! oversampling_slice_width 2
        DO K=1,NSLCIDFRIDA
          IF(MOD(K,2).EQ.1)THEN
            IDFRI(K)=(K+1)/2
          ELSE
            IDFRI(K)=NSLCIDFRIDA+1-K/2
          END IF
        END DO
        CALL WRITE_FRIDA('FRIDA',2*NSLCIDFRIDA,0)
        CALL SLEEFITS(FILE_FRI,.FALSE.,0,11,.FALSE.,0)
        CALL CHECK_TRUE('FRIDA: LSLCID',LSLCID(11))
        CALL CHECK_TRUE('FRIDA: slice IDs',ALL(ISLCID(:,11).EQ.IDFRI))
        CALL CHECK_INT('FRIDA: NSLICEPIX',NSLICEPIX(11),2)
        CALL CHECK_INT('FRIDA: ISLICEAXIS',ISLICEAXIS(11),2)
        CALL CHECK_INT('FRIDA: NSLICES',NSLICES(11),NSLCIDFRIDA)
        CALL CHECK_INT('FRIDA: ISLICE1',ISLICE1(11),1)
        CALL CHECK_INT('FRIDA: ISLICEDIR',ISLICEDIR(11),1)
        CALL CHECK_INT('FRIDA: cube NAXIS1',NCUBE(1,11),2*NSLCIDFRIDA)
        CALL CHECK_INT('FRIDA: cube NAXIS2',NCUBE(2,11),2)
        CALL CHECK_INT('FRIDA: cube NAXIS3',NCUBE(3,11),NXFRI)
        CALL CHECK_INT('FRIDA: NOVERCUBE (NSLWIDTH)',NOVERCUBE(11),2)
        CALL CHECK_INT('FRIDA: IOPTCUBE',IOPTCUBE(11),-2)
        CALL CHECK_INT('FRIDA: RSSCUBE_STATUS',RSSCUBE_STATUS(11),2)
        CALL CHECK_TRUE('FRIDA: IFU available',IFU_AVAILABLE(11))
        CALL CHECK_TRUE('FRIDA: not MEGARA',.NOT.LMEGARA(11))
! the same file read with IROTATE=90: not an RSS image
        CALL SLEEFITS(FILE_FRI,.FALSE.,90,11,.FALSE.,0)
        CALL CHECK_TRUE('FRIDA: not with IROTATE=90',.NOT.LSLCID(11))
        CALL CHECK_INT('FRIDA: no slices with IROTATE=90',NSLICEPIX(11),0)
! cases that are not handled as FRIDA RSS images (a valid image is read
! first, so that the slice information must be removed)
        DO K=1,6
          CALL WRITE_FRIDA('FRIDA',2*NSLCIDFRIDA,0)
          CALL SLEEFITS(FILE_FRI,.FALSE.,0,11,.FALSE.,0)
          IF(K.EQ.1)THEN
            CALL WRITE_FRIDA('OTHER',2*NSLCIDFRIDA,0)
            CNAME='INSTRUME=OTHER'
          ELSEIF(K.EQ.2)THEN
            CALL WRITE_FRIDA('FRIDA',2*NSLCIDFRIDA,1)
            CNAME='no SLCIDnn'
          ELSEIF(K.EQ.3)THEN
            CALL WRITE_FRIDA('FRIDA',2*NSLCIDFRIDA,2)
            CNAME='SLCID17 missing'
          ELSEIF(K.EQ.4)THEN
            CALL WRITE_FRIDA('FRIDA',2*NSLCIDFRIDA,3)
            CNAME='repeated slice ID'
          ELSEIF(K.EQ.5)THEN
            CALL WRITE_FRIDA('FRIDA',2*NSLCIDFRIDA+2,0)
            CNAME='NAXIS2 not a multiple of 30'
          ELSE
            CALL WRITE_FRIDA('FRIDA',2*NSLCIDFRIDA,4)
            CNAME='NIFU inconsistent with NAXIS2'
          END IF
          CALL SLEEFITS(FILE_FRI,.FALSE.,0,11,.FALSE.,0)
          CALL CHECK_TRUE('FRIDA: not with '//TRIM(CNAME),.NOT.LSLCID(11))
          CALL CHECK_INT('FRIDA: no slices with '//TRIM(CNAME), &
           NSLICEPIX(11),0)
        END DO
!------------------------------------------------------------------------------
        CALL DELETE_FILE(FILE_FRI)
        CALL DELETE_FILE(FILE_MEG)
        CALL DELETE_FILE(FILE_MCUBE)
        CALL DELETE_FILE(FILE_RT)
        CALL DELETE_FILE(FILE_NULL)
        CALL DELETE_FILE(FILE_I16)
        CALL DELETE_FILE(FILE_1D)
        CALL DELETE_FILE(FILE_WCS)
        CALL DELETE_FILE(FILE_RTW)
        CALL Deallocate_Array_IMAGEN
        CALL Deallocate_Array_IMAGEN_
        CALL Deallocate_Array_LNULL
        CALL TEST_SUMMARY()
!
        CONTAINS
!------------------------------------------------------------------------------
! SUBROUTINE CHECK_ORIENTATION(LABEL,IROTATE,NBUFF)
!
! Check dimensions, pixel values and null mask of buffer NBUFF after reading
! FILE_NULL with SLEEFITS and the given IROTATE (see the convention in the
! header of this file). The null pixel must have value 0.0.
!
! Parameters
! ----------
! LABEL : CHARACTER*(*)
!     Prefix for the names of the checks.
! IROTATE : INTEGER
!     Rotation angle employed in SLEEFITS.
! NBUFF : INTEGER
!     Buffer where the image was read.
!------------------------------------------------------------------------------
        SUBROUTINE CHECK_ORIENTATION(LABEL,IROTATE,NBUFF)
        CHARACTER*(*), INTENT(IN) :: LABEL
        INTEGER, INTENT(IN) :: IROTATE,NBUFF
!
        INTEGER II,JJ,JD,ID,NBADV,NBADM,NEXP1,NEXP2
        REAL FEXP
        LOGICAL LEXP
!
        SELECT CASE(IROTATE)
        CASE(90,-270,270,-90)
          NEXP1=NX2
          NEXP2=NX1
        CASE DEFAULT
          NEXP1=NX1
          NEXP2=NX2
        END SELECT
        CALL CHECK_INT(LABEL//' NAXIS1',NAXIS(1,NBUFF),NEXP1)
        CALL CHECK_INT(LABEL//' NAXIS2',NAXIS(2,NBUFF),NEXP2)
        IF((NAXIS(1,NBUFF).NE.NEXP1).OR.(NAXIS(2,NBUFF).NE.NEXP2)) RETURN
!
        NBADV=0
        NBADM=0
        DO II=1,NX2
          DO JJ=1,NX1
            SELECT CASE(IROTATE)
            CASE(0)
              JD=JJ
              ID=II
            CASE(90,-270)
              JD=NX2-II+1
              ID=JJ
            CASE(180,-180)
              JD=NX1-JJ+1
              ID=NX2-II+1
            CASE DEFAULT                                          !270,-90
              JD=II
              ID=NX1-JJ+1
            END SELECT
            LEXP=((JJ.EQ.JNULL).AND.(II.EQ.INULL))
            IF(LEXP)THEN
              FEXP=0.0
            ELSE
              FEXP=F(JJ,II)
            END IF
            IF(IMAGEN(JD,ID,NBUFF).NE.FEXP) NBADV=NBADV+1
            IF(LNULL(JD,ID,NBUFF).NEQV.LEXP) NBADM=NBADM+1
          END DO
        END DO
        CALL CHECK_INT(LABEL//' mismatched pixel values',NBADV,0)
        CALL CHECK_INT(LABEL//' mismatched null mask pixels',NBADM,0)
        END SUBROUTINE CHECK_ORIENTATION
!------------------------------------------------------------------------------
! SUBROUTINE WRITE_WCS(CTYPE,CKEYDELT,DELT)
!
! Write FILE_WCS (image F) with CRPIX1=1, CRVAL1=5000, the dispersion DELT
! in the keyword CKEYDELT ('CDELT1' or 'CD1_1') and CTYPE1=CTYPE (not
! written if blank).
!------------------------------------------------------------------------------
        SUBROUTINE WRITE_WCS(CTYPE,CKEYDELT,DELT)
        CHARACTER*(*) CTYPE,CKEYDELT
        REAL DELT
!
        ISTATUS=0
        NAXES=(/NX1,NX2/)
        CALL FTINIT(IUNIT,'!'//FILE_WCS,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAXES,0,1,.FALSE.,ISTATUS)
        IF(LEN_TRIM(CTYPE).GT.0)THEN
          CALL FTPKYS(IUNIT,'CTYPE1',CTYPE,'axis type',ISTATUS)
        END IF
        CALL FTPKYE(IUNIT,'CRPIX1',1.0,7,'reference pixel',ISTATUS)
        CALL FTPKYE(IUNIT,'CRVAL1',5000.0,7,'value at CRPIX1',ISTATUS)
        CALL FTPKYE(IUNIT,CKEYDELT,DELT,7,'increment',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NX1*NX2,F,ISTATUS)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing '//TRIM(CTYPE)//' '// &
         TRIM(CKEYDELT)//' file',ISTATUS,0)
        END SUBROUTINE WRITE_WCS
!------------------------------------------------------------------------------
! SUBROUTINE MEGARA_POS(K,X,Y)
!
! Position of fibre K in the synthetic MEGARA files (WRITE_MEGARA): a
! hexagonal grid of columns of 20 fibres, with adjacent fibres at the
! distance DMEG (odd columns shifted by DMEG/2 along Y), except the sky
! fibres 610 to 616 (bundle 93), placed at X=80+0.1*(K-610), Y=0 (closer
! than DMEG, so that HEXSIZE checks that they are excluded).
!------------------------------------------------------------------------------
        SUBROUTINE MEGARA_POS(K,X,Y)
        INTEGER, INTENT(IN) :: K
        REAL, INTENT(OUT) :: X,Y
!
        INTEGER ICOL,IROW
!
        IF((K.GE.610).AND.(K.LE.616))THEN
          X=80.0+0.1*REAL(K-610)
          Y=0.0
        ELSE
          ICOL=(K-1)/20
          IROW=MOD(K-1,20)
          X=REAL(ICOL)*DMEG*SQRT(3.0)/2.0
          Y=(REAL(IROW)+0.5*REAL(MOD(ICOL,2)))*DMEG
        END IF
        END SUBROUTINE MEGARA_POS
!------------------------------------------------------------------------------
! SUBROUTINE WRITE_MEGARA(CINSTR,NY,LFIBERS,LMISSING,PSCL)
!
! Write FILE_MEG: primary image NXMEG x NY (BITPIX=-32, value of row I =
! I) with INSTRUME=CINSTR and, if LFIBERS, an image extension FIBERS
! (NAXIS=0) with NFIBERS=623 and, for each fibre nnn, FIBnnn_X, FIBnnn_Y
! (MEGARA_POS), FIBnnn_B (93 for the sky fibres, 0 otherwise) and FIBnnn_A
! (F for fibre 5), FIB623_V=F, and BUN000_T='UNASSIGNED', BUN093_T='SKY'.
! If LMISSING, the keyword FIB300_Y is not written. Units: FUNIT='mm' and
! PSCALE=PSCL if PSCL > 0; only FUNIT='mm' if PSCL=0; neither if PSCL < 0.
!------------------------------------------------------------------------------
        SUBROUTINE WRITE_MEGARA(CINSTR,NY,LFIBERS,LMISSING,PSCL)
        CHARACTER*(*), INTENT(IN) :: CINSTR
        INTEGER, INTENT(IN) :: NY
        LOGICAL, INTENT(IN) :: LFIBERS,LMISSING
        REAL, INTENT(IN) :: PSCL
!
        INTEGER KK,IB
        INTEGER NAX(2)
        REAL X,Y
        REAL, ALLOCATABLE :: FM(:)
        CHARACTER*6 CFIB
!
        CALL DELETE_FILE(FILE_MEG)
        ALLOCATE(FM(NXMEG*NY))
        DO KK=1,NXMEG*NY
          FM(KK)=REAL((KK-1)/NXMEG+1)
        END DO
        ISTATUS=0
        NAX=(/NXMEG,NY/)
        CALL FTINIT(IUNIT,'!'//FILE_MEG,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAX,0,1,.TRUE.,ISTATUS)
        CALL FTPKYS(IUNIT,'INSTRUME',CINSTR,'instrument',ISTATUS)
        CALL FTPPRE(IUNIT,1,1,NXMEG*NY,FM,ISTATUS)
        DEALLOCATE(FM)
        IF(LFIBERS)THEN
          CALL FTCRIM(IUNIT,-32,0,NAX,ISTATUS)
          CALL FTPKYS(IUNIT,'EXTNAME','FIBERS','fibre configuration',ISTATUS)
          CALL FTPKYJ(IUNIT,'NFIBERS',NFIBMEGARA,'number of fibres',ISTATUS)
          IF(PSCL.GE.0.0)THEN
            CALL FTPKYS(IUNIT,'FUNIT','mm','units of X/Y',ISTATUS)
          END IF
          IF(PSCL.GT.0.0)THEN
            CALL FTPKYE(IUNIT,'PSCALE',PSCL,7,'arcsec/mm',ISTATUS)
          END IF
          CALL FTPKYS(IUNIT,'BUN000_T','UNASSIGNED','bundle type',ISTATUS)
          CALL FTPKYS(IUNIT,'BUN093_T','SKY','bundle type',ISTATUS)
          DO KK=1,NFIBMEGARA
            WRITE(CFIB,'(A3,I3.3)') 'FIB',KK
            CALL MEGARA_POS(KK,X,Y)
            IB=0
            IF((KK.GE.610).AND.(KK.LE.616)) IB=93
            CALL FTPKYE(IUNIT,CFIB//'_X',X,8,'X position (mm)',ISTATUS)
            IF(.NOT.(LMISSING.AND.(KK.EQ.300)))THEN
              CALL FTPKYE(IUNIT,CFIB//'_Y',Y,8,'Y position (mm)',ISTATUS)
            END IF
            CALL FTPKYJ(IUNIT,CFIB//'_B',IB,'bundle',ISTATUS)
            CALL FTPKYL(IUNIT,CFIB//'_A',(KK.NE.5),'active',ISTATUS)
            IF(KK.EQ.NFIBMEGARA)THEN
              CALL FTPKYL(IUNIT,CFIB//'_V',.FALSE.,'valid',ISTATUS)
            END IF
          END DO
        END IF
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing MEGARA file ('// &
         TRIM(CINSTR)//')',ISTATUS,0)
        END SUBROUTINE WRITE_MEGARA
!------------------------------------------------------------------------------
! SUBROUTINE WRITE_FRIDA(CINSTR,NY,IMODE)
!
! Write FILE_FRI: image NXFRI x NY (BITPIX=-32, value of row I = I) with
! INSTRUME=CINSTR, NSLWIDTH=2, NIFU=NY/30 and SLCIDnn=IDFRI(nn), except:
! IMODE=1, no SLCIDnn; IMODE=2, SLCID17 missing; IMODE=3, SLCID05 with
! the value of SLCID04; IMODE=4, NIFU=NY/30+1.
!------------------------------------------------------------------------------
        SUBROUTINE WRITE_FRIDA(CINSTR,NY,IMODE)
        CHARACTER*(*), INTENT(IN) :: CINSTR
        INTEGER, INTENT(IN) :: NY,IMODE
!
        INTEGER KK,NIFU,ID
        INTEGER NAX(2)
        REAL, ALLOCATABLE :: FM(:)
        CHARACTER*7 CKEY
!
        CALL DELETE_FILE(FILE_FRI)
        ALLOCATE(FM(NXFRI*NY))
        DO KK=1,NXFRI*NY
          FM(KK)=REAL((KK-1)/NXFRI+1)
        END DO
        ISTATUS=0
        NAX=(/NXFRI,NY/)
        CALL FTINIT(IUNIT,'!'//FILE_FRI,1,ISTATUS)
        CALL FTPHPR(IUNIT,.TRUE.,-32,2,NAX,0,1,.TRUE.,ISTATUS)
        CALL FTPKYS(IUNIT,'INSTRUME',CINSTR,'instrument',ISTATUS)
        NIFU=NY/NSLCIDFRIDA
        IF(IMODE.EQ.4) NIFU=NIFU+1
        CALL FTPKYJ(IUNIT,'NIFU',NIFU,'rows per slice',ISTATUS)
        CALL FTPKYJ(IUNIT,'NSLWIDTH',2,'pixels across each slice',ISTATUS)
        IF(IMODE.NE.1)THEN
          DO KK=1,NSLCIDFRIDA
            WRITE(CKEY,'(A5,I2.2)') 'SLCID',KK
            ID=IDFRI(KK)
            IF((IMODE.EQ.3).AND.(KK.EQ.5)) ID=IDFRI(4)
            IF(.NOT.((IMODE.EQ.2).AND.(KK.EQ.17)))THEN
              CALL FTPKYJ(IUNIT,CKEY,ID,'slice ID',ISTATUS)
            END IF
          END DO
        END IF
        CALL FTPPRE(IUNIT,1,1,NXFRI*NY,FM,ISTATUS)
        DEALLOCATE(FM)
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL CHECK_INT('CFITSIO status writing FRIDA file ('// &
         TRIM(CINSTR)//')',ISTATUS,0)
        END SUBROUTINE WRITE_FRIDA
!
        END PROGRAM TEST_FITSIO
