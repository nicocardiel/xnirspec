!------------------------------------------------------------------------------
! SUBROUTINE FRIDA_RSS(IUNIT,NY,LTRY,LOK,NOVER,IDS)
!
! Check whether the current HDU of the FITS file open on unit IUNIT holds a
! FRIDA RSS (raw stacked slices) image stored as a 2D image: INSTRUME is
! 'FRIDA' and the keywords SLCID01 to SLCID30 give the slice ID (position
! in the IFU, 1 on the left) of each of the NSLCIDFRIDA=30 slices stacked
! along Y (SLCIDnn is the ID of the nn-th slice, counted from the first
! rows of the image; e.g. SLCID02=30 means that the second slice is the
! rightmost one in the IFU).
!
! Parameters
! ----------
! IUNIT : INTEGER
!     Logical unit of the FITS file (open, positioned at the HDU that has
!     been read).
! NY : INTEGER
!     Number of rows of the image (NAXIS2).
! LTRY : LOGICAL
!     If .FALSE., nothing is done and LOK=.FALSE. is returned.
!
! Returns
! -------
! LOK : LOGICAL
!     .TRUE. if the image is a FRIDA RSS image with valid slice IDs.
! NOVER : INTEGER
!     Number of pixels across each slice in the IFU (keyword NSLWIDTH;
!     asked to the user, default 2, when the keyword is missing). Only
!     set when LOK=.TRUE.
! IDS : INTEGER array (NSLCIDFRIDA)
!     IDS(NN) is the value of SLCIDnn. Only set when LOK=.TRUE.
!
! Notes
! -----
! Nothing is printed when INSTRUME is not 'FRIDA' (leading blanks are
! ignored) or SLCID01 does not exist. Otherwise, a WARNING with the reason
! is printed and LOK=.FALSE. is returned if any SLCIDnn is missing, if
! their values are not a permutation of 1 to NSLCIDFRIDA, if NY is not a
! multiple of NSLCIDFRIDA, if the keyword NIFU (rows per slice), when
! present, is not NY/NSLCIDFRIDA, or if NSLWIDTH is not a positive
! integer. The CFITSIO error messages produced by missing keywords are
! cleared. The file is not closed.
!------------------------------------------------------------------------------
        SUBROUTINE FRIDA_RSS(IUNIT,NY,LTRY,LOK,NOVER,IDS)
        IMPLICIT NONE
        INCLUDE 'dimensions.inc'
        INCLUDE 'largest.inc'
        INCLUDE 'frida.inc'
        INTEGER IUNIT,NY
        LOGICAL LTRY,LOK
        INTEGER NOVER
        INTEGER IDS(NSLCIDFRIDA)
!
        INTEGER READILIM
!
        INTEGER ISTATUS,NN,NIFU,NSLW,NSLWMAX
        INTEGER IDTMP(NSLCIDFRIDA)
        LOGICAL LUSED(NSLCIDFRIDA)
        CHARACTER*7 CKEY
        CHARACTER*20 CINSTRUME
        CHARACTER*80 COMMENT
        CHARACTER*80 CERR
        CHARACTER*12 CDUMMY
!------------------------------------------------------------------------------
        LOK=.FALSE.
        IF(.NOT.LTRY) RETURN
        ISTATUS=0
        CALL FTGKYS(IUNIT,'INSTRUME',CINSTRUME,COMMENT,ISTATUS)
        IF(ISTATUS.NE.0)THEN
          CALL FTCMSG
          RETURN
        END IF
        IF(ADJUSTL(CINSTRUME).NE.'FRIDA') RETURN
        CALL FTGKYJ(IUNIT,'SLCID01',IDTMP(1),COMMENT,ISTATUS)
        IF(ISTATUS.EQ.202)THEN                !not an RSS image with slice IDs
          CALL FTCMSG
          RETURN
        END IF
!------------------------------------------------------------------------------
! slice IDs: a permutation of 1,...,NSLCIDFRIDA
        LUSED=.FALSE.
        DO NN=1,NSLCIDFRIDA
          WRITE(CKEY,'(A5,I2.2)') 'SLCID',NN
          CALL FTGKYJ(IUNIT,CKEY,IDTMP(NN),COMMENT,ISTATUS)
          IF(ISTATUS.NE.0)THEN
            CERR='keyword '//CKEY//' not found or not valid'
            GOTO 900
          END IF
          IF((IDTMP(NN).LT.1).OR.(IDTMP(NN).GT.NSLCIDFRIDA))THEN
            CERR='invalid slice ID in '//CKEY
            GOTO 900
          END IF
          IF(LUSED(IDTMP(NN)))THEN
            CERR='repeated slice ID in '//CKEY
            GOTO 900
          END IF
          LUSED(IDTMP(NN))=.TRUE.
        END DO
! rows per slice
        WRITE(CDUMMY,'(I12)') NSLCIDFRIDA
        IF((NY.LT.NSLCIDFRIDA).OR.(MOD(NY,NSLCIDFRIDA).NE.0))THEN
          CERR='NAXIS2 is not a multiple of '//TRIM(ADJUSTL(CDUMMY))
          GOTO 900
        END IF
        CALL FTGKYJ(IUNIT,'NIFU',NIFU,COMMENT,ISTATUS)
        IF(ISTATUS.EQ.202)THEN                            !NIFU is optional
          ISTATUS=0
          CALL FTCMSG
        ELSEIF(ISTATUS.NE.0)THEN
          CERR='invalid keyword NIFU'
          GOTO 900
        ELSEIF(NIFU.NE.NY/NSLCIDFRIDA)THEN
          CERR='NIFU is not NAXIS2/'//TRIM(ADJUSTL(CDUMMY))
          GOTO 900
        END IF
! pixels across each slice
        CALL FTGKYJ(IUNIT,'NSLWIDTH',NSLW,COMMENT,ISTATUS)
        IF(ISTATUS.EQ.202)THEN
          ISTATUS=0
          CALL FTCMSG
          WRITE(*,'(A)') 'FRIDA RSS image: keyword NSLWIDTH not found'
! upper limit: the cube NAXIS1 (NSLCIDFRIDA*NSLW) is kept within NXYMAX
          NSLWMAX=NXYMAX
          NSLWMAX=NSLWMAX/NSLCIDFRIDA
          NSLW=READILIM('Number of pixels across each slice (NSLWIDTH)', &
           '2',1,NSLWMAX)
        ELSEIF(ISTATUS.NE.0)THEN
          CERR='invalid keyword NSLWIDTH'
          GOTO 900
        ELSEIF(NSLW.LT.1)THEN
          CERR='NSLWIDTH must be a positive integer'
          GOTO 900
        END IF
!------------------------------------------------------------------------------
        NOVER=NSLW
        IDS=IDTMP
        LOK=.TRUE.
        WRITE(CDUMMY,'(I12)') NY/NSLCIDFRIDA
        WRITE(*,'(A,I2,A)') 'FRIDA RSS image: ',NSLCIDFRIDA,' slices of '// &
         TRIM(ADJUSTL(CDUMMY))//' rows, slice IDs from SLCIDnn '// &
         '(IFU view available)'
        WRITE(CDUMMY,'(I12)') NSLW
        WRITE(*,'(A)') '=> pixels across each slice (NSLWIDTH): '// &
         TRIM(ADJUSTL(CDUMMY))
        RETURN
!------------------------------------------------------------------------------
900     CONTINUE
        WRITE(*,'(A)') 'WARNING: FRIDA image with SLCID01, but it is not '// &
         'handled as an RSS image (no IFU view): '//TRIM(CERR)
        CALL FTCMSG
        END
