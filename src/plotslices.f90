!------------------------------------------------------------------------------
! SUBROUTINE PLOTSLICES(NBUFF)
!
! Draw thin dotted lines at the boundaries between the slices of the image
! in buffer NBUFF, when it is a 2D RSS image obtained from a 3D cube (slice
! information in the COMMON block BLKSLICES, see SLICES_COPY), and write
! the number of each slice (COMMON block BLKSLICENUM; the slice ID, COMMON
! block BLKSLCID, for FRIDA RSS images read as 2D images, see FRIDA_RSS)
! outside the image:
! on the right, centred vertically on the slice, when the slices are
! stacked along Y, or above the image, centred horizontally, when they are
! stacked along X. Nothing is done if the buffer has no slices.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer (1 to NMAXBUFF) whose image has just been drawn (SUBLOOK).
!
! Notes
! -----
! The lines are drawn in world coordinates (pixel I spans I-0.5 to I+0.5)
! across the displayed region (NX1,NX2,NY1,NY2 in BLKXYLIMPLOT), with colour
! index 15 (grey, 0.6 as defined by RPGBEGOK, visible over both the dark
! and the bright colours of the image), dotted line style and the thinnest
! line width. Only the boundaries strictly inside the image are drawn, and
! PGPLOT clips the lines to the viewport.
!
! Only the slice numbers between 1 and NSLICES are written (bands without
! data, e.g. after a shift, are not numbered), centred on the visible part
! of the slice (as limited by the image and by the displayed region); a
! slice whose visible part is smaller than its number (height, or width
! when the slices are stacked along X) is not numbered.
! PGPLOT does not clip text, so the numbers can be written outside the
! viewport: on the right, where SUBLOOK draws no numeric labels, or on
! top, where SUBLOOK then writes the image title inside the image. The
! character height is CHNUM (as the axis labels of SUBLOOK), reduced when
! needed so that every slice is numbered without overlaps: the numbers
! must fit in the height of a slice (stacked along Y) or the widest one in
! its width (stacked along X). On the right, the widest number must also
! fit between the image and the right edge of the view surface (NDC
! X=1). With the slices stacked along X and a wavelength calibration
! (whose scale is drawn along the top edge), the numbers are not written.
!
! The numbers are written with the same grey (colour index 15).
! Line style, width, character height and colour are restored on exit.
!------------------------------------------------------------------------------
        SUBROUTINE PLOTSLICES(NBUFF)
        IMPLICIT NONE
        INTEGER NBUFF
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'frida.inc'
!
        REAL CHNUM                !character height of the slice numbers
        PARAMETER (CHNUM=0.8)
        REAL FILLNUM      !maximum fraction of the slice size used by a number
        PARAMETER (FILLNUM=0.8)
!
        INTEGER K,K1,K2,NAX,NUM,L
        INTEGER OLD_LS,OLD_LW,OLD_CI
        REAL C,CMIN,CMAX,C1,C2,CMID
        REAL OLD_CH,CH,XCH,YCH,XL,YL
        REAL XV1,XV2,YV1,YV2,XCHN,YCHN,FCH
        CHARACTER*12 CNUM
        INTEGER NX1,NX2,NY1,NY2
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        INTEGER NSLICES(NMAXBUFF),ISLICE1(NMAXBUFF),ISLICEDIR(NMAXBUFF)
        INTEGER NAXIS(2,NMAXBUFF)
        LOGICAL LWAVECAL(NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        COMMON/BLKSLICENUM/NSLICES,ISLICE1,ISLICEDIR
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKXYLIMPLOT/NX1,NX2,NY1,NY2
        COMMON/BLKWAVECAL2/LWAVECAL
!------------------------------------------------------------------------------
        IF(NSLICEPIX(NBUFF).LE.0) RETURN
! boundaries C=SLICE0+K*NSLICEPIX with 0.5 < C < NAXIS+0.5 along the slice
! axis, restricted to the displayed region
        NAX=NAXIS(ISLICEAXIS(NBUFF),NBUFF)
        IF(ISLICEAXIS(NBUFF).EQ.1)THEN
          CMIN=MAX(0.5,REAL(NX1)-0.5)
          CMAX=MIN(REAL(NAX)+0.5,REAL(NX2)+0.5)
        ELSE
          CMIN=MAX(0.5,REAL(NY1)-0.5)
          CMAX=MIN(REAL(NAX)+0.5,REAL(NY2)+0.5)
        END IF
        K1=FLOOR((CMIN-SLICE0(NBUFF))/REAL(NSLICEPIX(NBUFF)))
        K2=CEILING((CMAX-SLICE0(NBUFF))/REAL(NSLICEPIX(NBUFF)))
!
        CALL PGBBUF
        CALL PGQLS(OLD_LS)
        CALL PGQLW(OLD_LW)
        CALL PGQCI(OLD_CI)
        CALL PGSLS(4)                                                  !dotted
        CALL PGSLW(1)
        CALL PGSCI(15)                                                   !grey
        DO K=K1,K2
          C=SLICE0(NBUFF)+REAL(K*NSLICEPIX(NBUFF))
          IF((C.GT.0.5).AND.(C.LT.REAL(NAX)+0.5).AND. &
           (C.GE.CMIN).AND.(C.LE.CMAX))THEN
            IF(ISLICEAXIS(NBUFF).EQ.1)THEN
              CALL PGMOVE(C,REAL(NY1)-0.5)
              CALL PGDRAW(C,REAL(NY2)+0.5)
            ELSE
              CALL PGMOVE(REAL(NX1)-0.5,C)
              CALL PGDRAW(REAL(NX2)+0.5,C)
            END IF
          END IF
        END DO
        CALL PGSLS(OLD_LS)
        CALL PGSLW(OLD_LW)
! slice numbers (same grey as the lines)
        IF((NSLICES(NBUFF).GT.0).AND. &
         ((ISLICEAXIS(NBUFF).EQ.2).OR.(.NOT.LWAVECAL(NBUFF))))THEN
          CALL PGQCH(OLD_CH)
! character size in world coordinates for a character height of 1, and
! character height that fits in a slice (the widest number has the digits
! of NSLICES)
          CALL PGSCH(1.0)
          CALL PGQCS(4,XCH,YCH)
          IF(ISLICEAXIS(NBUFF).EQ.1)THEN
            WRITE(CNUM,'(I12)') NSLICES(NBUFF)
            CALL PGLEN(4,TRIM(ADJUSTL(CNUM)),XL,YL)
            CH=MIN(CHNUM,FILLNUM*REAL(NSLICEPIX(NBUFF))/XL)
          ELSE
            CH=MIN(CHNUM,FILLNUM*REAL(NSLICEPIX(NBUFF))/YCH)
! the widest number, plus the gap of 0.4 character heights, must fit
! between the right edge of the image and NDC X=1 (with a small margin);
! both scale with the character height (NDC units in PGLEN and PGQCS)
            CALL PGSCH(CH)
            WRITE(CNUM,'(I12)') NSLICES(NBUFF)
            CALL PGLEN(0,TRIM(ADJUSTL(CNUM)),XL,YL)
            CALL PGQCS(0,XCHN,YCHN)
            CALL PGQVP(0,XV1,XV2,YV1,YV2)
            FCH=(1.0-XV2-0.005)/(XL+0.4*XCHN)
            IF(FCH.LT.1.0) CH=CH*FCH
          END IF
          CALL PGSCH(CH)
          CALL PGQCS(4,XCH,YCH)
          DO K=K1-1,K2
            NUM=ISLICE1(NBUFF)+ISLICEDIR(NBUFF)*K
            IF((NUM.GE.1).AND.(NUM.LE.NSLICES(NBUFF)))THEN
! visible part of the band between the boundaries K and K+1
              C1=MAX(CMIN,SLICE0(NBUFF)+REAL(K*NSLICEPIX(NBUFF)))
              C2=MIN(CMAX,SLICE0(NBUFF)+REAL((K+1)*NSLICEPIX(NBUFF)))
! slice ID instead of the position in the RSS image (FRIDA RSS images)
              IF(LSLCID(NBUFF).AND.(NUM.LE.NSLCIDFRIDA))THEN
                WRITE(CNUM,'(I12)') ISLCID(NUM,NBUFF)
              ELSE
                WRITE(CNUM,'(I12)') NUM
              END IF
              CNUM=ADJUSTL(CNUM)
              L=LEN_TRIM(CNUM)
              IF(ISLICEAXIS(NBUFF).EQ.1)THEN
                CALL PGLEN(4,CNUM(1:L),XL,YL)
              ELSE
                XL=YCH
              END IF
              IF(C2-C1.GE.XL)THEN
                CMID=0.5*(C1+C2)
                IF(ISLICEAXIS(NBUFF).EQ.1)THEN
! above the image, as the numeric labels of PGBOX on top (baseline 0.7
! character heights above the top edge)
                  CALL PGPTXT(CMID,REAL(NY2)+0.5+0.7*YCH,0.0,0.5,CNUM(1:L))
                ELSE
! on the right of the image, left-justified, with the centre of the
! characters (half their height above the baseline) at CMID
                  CALL PGPTXT(REAL(NX2)+0.5+0.4*XCH,CMID-0.5*YCH,0.0,0.0, &
                   CNUM(1:L))
                END IF
              END IF
            END IF
          END DO
          CALL PGSCH(OLD_CH)
        END IF
        CALL PGSCI(OLD_CI)
        CALL PGEBUF
        END
