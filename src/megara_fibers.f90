!------------------------------------------------------------------------------
! SUBROUTINE MEGARA_FIBERS(FITSFILE,NBUFF,LTRY)
!
! Read the positions of the fibres of a MEGARA LCB RSS image from the
! FIBERS extension of the FITS file from which it was read, so that the
! IFU reconstruction of the image in buffer NBUFF can be displayed
! (PLOTIFU, MEGARA_PLOT). The information is stored in the COMMON block
! BLKMEGARA (see megara.inc).
!
! Parameters
! ----------
! FITSFILE : CHARACTER*(*)
!     Name of the FITS file (without the extension suffix "[EXT]").
! NBUFF : INTEGER
!     Buffer (1 to NMAXBUFF) with the image read from FITSFILE.
! LTRY : LOGICAL
!     If .FALSE., the buffer is only marked as not containing a MEGARA RSS
!     image. SLEEFITS sets it to .TRUE. for a 2D FITS image read with
!     IROTATE=0 (so that row K of the buffer is row K of the file).
!
! Notes
! -----
! LMEGARA(NBUFF) is set to .TRUE. only when INSTRUME='MEGARA' in the
! primary HDU, the image in the buffer has NAXIS2=NFIBMEGARA (623, LCB
! mode; row nnn is fibre nnn), and the header of the HDU FIBERS (which
! describes the fibres, as read by megaradrp.instrument.focalplane) has
! NFIBERS=623 and, for each fibre nnn, the keywords FIBnnn_X and FIBnnn_Y
! (position in the focal plane, in units FUNIT, usually mm), FIBnnn_B
! (bundle bbb), FIBnnn_A (active) and BUNbbb_T (type of the bundle);
! FIBnnn_V (valid) is optional (default T). IFIBFLAG(nnn,NBUFF) is 0 for
! the fibres of SKY bundles (not displayed), 2 for inactive or invalid
! fibres (displayed as outlines), and 1 otherwise. HEXSIZE(NBUFF) is the
! minimum distance between the centres of the displayed fibres (sky fibres
! excluded), i.e. the distance between the flat sides of the hexagons.
! The positions (and HEXSIZE) are converted into arcsec when FUNIT is mm
! and the keyword PSCALE (plate scale, arcsec/mm) of the FIBERS extension
! is available and positive; CFIBUNIT(NBUFF) is then 'arcsec'. Without
! FUNIT the positions are assumed to be in arcsec (as in megaradrp).
! Otherwise they are kept in units FUNIT (CFIBUNIT=FUNIT). If
! INSTRUME is MEGARA and NAXIS2=623 but this information is missing or
! incomplete, a warning is printed and the IFU view is not available.
!------------------------------------------------------------------------------
        SUBROUTINE MEGARA_FIBERS(FITSFILE,NBUFF,LTRY)
        IMPLICIT NONE
        CHARACTER*(*) FITSFILE
        INTEGER NBUFF
        LOGICAL LTRY
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        INTEGER IUNIT
        PARAMETER (IUNIT=85)             !SLEEFITS has already closed unit 80
!
        INTEGER SLEEFITS_FINDHDU
!
        INTEGER ISTATUS,BLOCKSIZE,HDUTYPE,NHDU,IHDU,NFIBERS
        INTEGER K,L,IB,NSKY,NBAD
        INTEGER IFLAG(NFIBMEGARA)
        REAL XF(NFIBMEGARA),YF(NFIBMEGARA)
        REAL D,DMIN
        REAL PSCALE
        CHARACTER*8 CUNIT,CUNITU
        LOGICAL LACTIVE,LVALID
        CHARACTER*6 CFIB,CBUN
        CHARACTER*68 CVALUE
        CHARACTER*80 COMMENT
        CHARACTER*80 CERR
        CHARACTER*20 CDUMMY
        INTEGER NAXIS(2,NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
!------------------------------------------------------------------------------
        LMEGARA(NBUFF)=.FALSE.
        IF(.NOT.LTRY) RETURN
        IF(NAXIS(2,NBUFF).NE.NFIBMEGARA) RETURN
! the primary HDU is the current one after opening the file
        ISTATUS=0
        CALL FTOPEN(IUNIT,FITSFILE,0,BLOCKSIZE,ISTATUS)
        IF(ISTATUS.NE.0)THEN
          ISTATUS=0
          CALL FTCLOS(IUNIT,ISTATUS)
          CALL FTCMSG
          RETURN
        END IF
        CALL FTGKYS(IUNIT,'INSTRUME',CVALUE,COMMENT,ISTATUS)
        IF((ISTATUS.NE.0).OR.(TRIM(ADJUSTL(CVALUE)).NE.'MEGARA'))THEN
          ISTATUS=0
          CALL FTCLOS(IUNIT,ISTATUS)
          CALL FTCMSG
          RETURN
        END IF
!------------------------------------------------------------------------------
        CERR=' '
        CALL FTTHDU(IUNIT,NHDU,ISTATUS)
        IHDU=0
        IF(ISTATUS.EQ.0) IHDU=SLEEFITS_FINDHDU(IUNIT,NHDU,'FIBERS')
        IF(IHDU.EQ.0)THEN
          CERR='no FIBERS extension'
          GOTO 900
        END IF
        ISTATUS=0
        CALL FTMAHD(IUNIT,IHDU,HDUTYPE,ISTATUS)
        CALL FTGKYJ(IUNIT,'NFIBERS',NFIBERS,COMMENT,ISTATUS)
        IF(ISTATUS.NE.0)THEN
          CERR='keyword NFIBERS not found in the FIBERS extension'
          GOTO 900
        END IF
        IF(NFIBERS.NE.NFIBMEGARA)THEN
          WRITE(CDUMMY,*) NFIBERS
          CERR='NFIBERS='//TRIM(ADJUSTL(CDUMMY))//' in the FIBERS extension'
          GOTO 900
        END IF
! units of the positions (FUNIT, default arcsec) and plate scale (PSCALE)
        CALL FTGKYS(IUNIT,'FUNIT',CVALUE,COMMENT,ISTATUS)
        IF(ISTATUS.EQ.202)THEN
          ISTATUS=0
          CALL FTCMSG
          CVALUE='arcsec'
        END IF
        CVALUE=ADJUSTL(CVALUE)
        CUNIT=CVALUE(1:8)
        CUNITU=CUNIT
        CALL CHUPPER(CUNITU)
        IF(CUNITU.EQ.'ARCSEC') CUNIT='arcsec'
        PSCALE=0.0
        IF(CUNITU.EQ.'MM')THEN
          CALL FTGKYE(IUNIT,'PSCALE',PSCALE,COMMENT,ISTATUS)
          IF(ISTATUS.EQ.202)THEN
            ISTATUS=0
            CALL FTCMSG
            PSCALE=0.0
          END IF
        END IF
        IF(ISTATUS.NE.0)THEN
          CERR='invalid keyword FUNIT or PSCALE'
          GOTO 900
        END IF
        NSKY=0
        NBAD=0
        DO K=1,NFIBMEGARA
          WRITE(CFIB,'(A3,I3.3)') 'FIB',K
          CALL FTGKYE(IUNIT,CFIB//'_X',XF(K),COMMENT,ISTATUS)
          CALL FTGKYE(IUNIT,CFIB//'_Y',YF(K),COMMENT,ISTATUS)
          CALL FTGKYJ(IUNIT,CFIB//'_B',IB,COMMENT,ISTATUS)
          CALL FTGKYL(IUNIT,CFIB//'_A',LACTIVE,COMMENT,ISTATUS)
          IF(ISTATUS.NE.0)THEN
            CERR='keywords '//CFIB//'_X, _Y, _B or _A not found'
            GOTO 900
          END IF
          CALL FTGKYL(IUNIT,CFIB//'_V',LVALID,COMMENT,ISTATUS)
          IF(ISTATUS.EQ.202)THEN                      !FIBnnn_V is optional
            ISTATUS=0
            CALL FTCMSG
            LVALID=.TRUE.
          ELSEIF(ISTATUS.NE.0)THEN
            CERR='invalid keyword '//CFIB//'_V'
            GOTO 900
          END IF
          IF((IB.LT.0).OR.(IB.GT.999))THEN
            CERR='invalid bundle number in '//CFIB//'_B'
            GOTO 900
          END IF
          WRITE(CBUN,'(A3,I3.3)') 'BUN',IB
          CALL FTGKYS(IUNIT,CBUN//'_T',CVALUE,COMMENT,ISTATUS)
          IF(ISTATUS.NE.0)THEN
            CERR='keyword '//CBUN//'_T not found'
            GOTO 900
          END IF
          IF(TRIM(ADJUSTL(CVALUE)).EQ.'SKY')THEN
            IFLAG(K)=0
            NSKY=NSKY+1
          ELSEIF(LACTIVE.AND.LVALID)THEN
            IFLAG(K)=1
          ELSE
            IFLAG(K)=2
            NBAD=NBAD+1
          END IF
        END DO
! distance between the flat sides of the hexagons: in a hexagonal grid it
! is the distance between the centres of adjacent fibres
        DMIN=-1.0
        DO K=1,NFIBMEGARA-1
          IF(IFLAG(K).NE.0)THEN
            DO L=K+1,NFIBMEGARA
              IF(IFLAG(L).NE.0)THEN
                D=SQRT((XF(L)-XF(K))**2+(YF(L)-YF(K))**2)
                IF(D.GT.0.0)THEN
                  IF((DMIN.LT.0.0).OR.(D.LT.DMIN)) DMIN=D
                END IF
              END IF
            END DO
          END IF
        END DO
        IF(DMIN.LE.0.0)THEN
          CERR='fibre positions in the FIBERS extension are not valid'
          GOTO 900
        END IF
!------------------------------------------------------------------------------
! conversion from mm into arcsec
        IF(PSCALE.GT.0.0)THEN
          DO K=1,NFIBMEGARA
            XF(K)=XF(K)*PSCALE
            YF(K)=YF(K)*PSCALE
          END DO
          DMIN=DMIN*PSCALE
          CUNIT='arcsec'
        END IF
        DO K=1,NFIBMEGARA
          XFIB(K,NBUFF)=XF(K)
          YFIB(K,NBUFF)=YF(K)
          IFIBFLAG(K,NBUFF)=IFLAG(K)
        END DO
        HEXSIZE(NBUFF)=DMIN
        CFIBUNIT(NBUFF)=CUNIT
        LMEGARA(NBUFF)=.TRUE.
        WRITE(*,'(A)') 'MEGARA LCB RSS image: fibre positions read from '// &
         'the FIBERS extension (IFU view available)'
        WRITE(*,'(A,I3,A,I3)') '=> sky fibres (not displayed): ',NSKY, &
         ', inactive or invalid fibres: ',NBAD
        IF(PSCALE.GT.0.0)THEN
          WRITE(CDUMMY,'(F10.4)') PSCALE
          WRITE(*,'(A)') '=> fibre positions converted from mm into '// &
           'arcsec with PSCALE='//TRIM(ADJUSTL(CDUMMY))//' arcsec/mm'
        ELSEIF(CUNIT.NE.'arcsec')THEN
          WRITE(*,'(A)') '=> fibre positions in '//TRIM(CUNIT)// &
           ' (no conversion into arcsec: PSCALE not available)'
        END IF
        ISTATUS=0
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL FTCMSG
        RETURN
!------------------------------------------------------------------------------
900     CONTINUE
        WRITE(*,'(A)') 'WARNING: MEGARA RSS image with 623 rows, but the '// &
         'IFU view is not available: '//TRIM(CERR)
        ISTATUS=0
        CALL FTCLOS(IUNIT,ISTATUS)
        CALL FTCMSG
        END
