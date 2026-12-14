! if LOVER=.TRUE. then overplot
! if LREVERSE=.TRUE. reverse BG and FG (useful for postscript plots)
        SUBROUTINE SUBLOOK(LOVER,NCBUFF,LREVERSE)
        USE Dynamic_Array_IMAGEN
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
! subroutine arguments
        LOGICAL LOVER
        INTEGER NCBUFF
        LOGICAL LREVERSE
!
        INCLUDE 'dimensions.inc'
!
        REAL CHAXES
        PARAMETER (CHAXES=0.8)          !character height of the axis labels
!
        INTEGER JUST
        INTEGER NX1,NX2,NY1,NY2             !limits of current displayed region
!delete REAL IMAGEN(NXMAX,NYMAX,NMAXBUFF)
        REAL BG,FG
        REAL TR(6)                          !auxiliary matrix for PGIMAG/PGGRAY
        REAL OLD_CH                                !previous character height
        REAL XV1,XV2,YV1,YV2                          !viewport (NDC)
        INTEGER NPALETTE              !current color palette (see PALETTE)
        CHARACTER*255 INFILE(NMAXBUFF)
        CHARACTER*258 CTITLE         !title (file name), truncated if needed
        INTEGER LTITLE
        LOGICAL LDS9REG(NMAXBUFF)
        LOGICAL LASCREG(NMAXBUFF)
        REAL CRPIX1(NMAXBUFF),CRVAL1(NMAXBUFF),CDELT1(NMAXBUFF)
        LOGICAL LWAVECAL(NMAXBUFF)
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        LOGICAL LTOPNUM        !slice numbers written above the image
! common blocks
!delete COMMON/BLKIMAGEN1/IMAGEN             !imagen FITS leida en formato REAL
        COMMON/BLKBGFG/BG,FG
        COMMON/BLKJUST/JUST
        COMMON/BLKXYLIMPLOT/NX1,NX2,NY1,NY2
        COMMON/BLKINFILE/INFILE
        COMMON/BLKLDS9REG/LDS9REG
        COMMON/BLKLASCREG/LASCREG
        COMMON/BLKPALETTE/NPALETTE
        COMMON/BLKWAVECAL1/CRPIX1,CRVAL1,CDELT1         !wavelength calibration
        COMMON/BLKWAVECAL2/LWAVECAL
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0              !RSS slices
!------------------------------------------------------------------------------
        TR(1)=0.
        TR(2)=1.
        TR(3)=0.
        TR(4)=0.
        TR(5)=0.
        TR(6)=1.
!------------------------------------------------------------------------------
        IF(.NOT.LOVER)THEN
          IF(LREVERSE)THEN !postscript file
            CALL PGENV(REAL(NX1)-0.6,REAL(NX2)+0.6,REAL(NY1)-0.6,REAL(NY2)+0.6,JUST,-2)
          ELSE
            CALL RPGERASW(0.4,1.0,0.0,0.76,0)
            CALL RPGENV(REAL(NX1)-0.6,REAL(NX2)+0.6,REAL(NY1)-0.6,REAL(NY2)+0.6,JUST,-2)
          END IF
        ELSEIF(.NOT.LREVERSE)THEN
! the image is redrawn over the previous one (e.g. another buffer of the
! same size): erase the strip between the top edge of the image and the
! row of buttons, which holds the title or the wavelength scale of the
! previous image (both are drawn again below), and the margins on the
! left, right and below the image, which may hold the slice numbers of
! the previous image (PLOTSLICES) and are redrawn below with the axis
! labels; the label of PLOTVERSION, in the lower-right corner, is redrawn
! below
          CALL PGQVP(0,XV1,XV2,YV1,YV2)
          CALL RPGERASW(0.4,1.0,YV2,0.76,0)
          CALL RPGERASW(0.4,XV1,0.0,YV2,0)
          CALL RPGERASW(XV2,1.0,0.0,YV2,0)
          CALL RPGERASW(XV1,XV2,0.0,YV1,0)
        END IF
        IF(LREVERSE)THEN
          CALL PALETTE(4)                                   !gray scale
          CALL PGGRAY(IMAGEN(1,1,NCBUFF),NXMAX,NYMAX,NX1,NX2,NY1,NY2,BG,FG,TR)
          CALL PALETTE(NPALETTE)        !restore the palette chosen by the user
        ELSE
          CALL PGIMAG(IMAGEN(1,1,NCBUFF),NXMAX,NYMAX,NX1,NX2,NY1,NY2,FG,BG,TR)
        END IF
! boundaries between the slices of an RSS image obtained from a 3D cube
        CALL PLOTSLICES(NCBUFF)
! rows or columns of the content of the upper-left plot area, when they
! have been shifted with the buttons 57 and 58 (not in postscript plots)
        IF(.NOT.LREVERSE) CALL PLOTCUTMARK
! axis labels with character height CHAXES (as the wavelength scale, see
! WVSCALEBOX), so that the numbers of the X axis leave room for the label
! written by PLOTVERSION in the lower-right corner of the window
! (tick marks drawn inside the image, as those of the wavelength scale).
! The numbers of the slices of an RSS image (PLOTSLICES) are written on
! the right side (slices stacked along Y) or above the image (along X,
! without wavelength calibration: LTOPNUM), where PGBOX writes no labels
        LTOPNUM=((NSLICEPIX(NCBUFF).GT.0).AND.(ISLICEAXIS(NCBUFF).EQ.1).AND. &
         (.NOT.LWAVECAL(NCBUFF)))
        CALL PGQCH(OLD_CH)
        CALL PGSCH(CHAXES)
        IF(LWAVECAL(NCBUFF))THEN
! wavelength calibrated image: wavelength scale along the top edge
          CALL PGBOX('BTSN',0.0,0,'BCTSN',0.0,0)
          CALL WVSCALEBOX(CRPIX1(NCBUFF),CRVAL1(NCBUFF),CDELT1(NCBUFF))
        ELSE
          CALL PGBOX('BCTSN',0.0,0,'BCTSN',0.0,0)
        END IF
        CALL PGSCH(OLD_CH)
! program name and version (the lower-right corner of the window has been
! erased by RPGERASW when the image is not redrawn over a previous one)
        IF(.NOT.LREVERSE) CALL PLOTVERSION
        IF((.NOT.LOVER).OR.(.NOT.LREVERSE))THEN
! title with the same character height as in the plot of cuts (SUBPLOT), so
! that it does not reach the row of buttons above the image; with the
! wavelength scale there is no room above the image, and the title is
! written inside it (upper-left corner). The title is also written when the
! image is redrawn (LOVER=.TRUE.), since the strip above the image has been
! erased (or the image has been drawn over the title). A title that does
! not fit within the width of the image (inside: between 0.02 and 0.98 of
! the width) is truncated on the left (TRUNCLEFT_PG), so that the end of
! the file name is visible
          CALL PGQCH(OLD_CH)
          CALL PGSCH(0.8)
          CALL PGSCI(5)
          IF(LWAVECAL(NCBUFF).OR.LTOPNUM)THEN
! (also inside the image when the slice numbers are written on top)
            CALL TRUNCLEFT_PG(INFILE(NCBUFF),0.96,CTITLE,LTITLE)
            CALL PGMTXT('T',-1.5,0.02,0.0,CTITLE(1:LTITLE))
          ELSE
            CALL TRUNCLEFT_PG(INFILE(NCBUFF),1.0,CTITLE,LTITLE)
            CALL PGMTXT('T',1.0,0.5,0.5,CTITLE(1:LTITLE))
          END IF
          CALL PGSCI(1)
          CALL PGSCH(OLD_CH)
        END IF
!------------------------------------------------------------------------------
        IF(LDS9REG(NCBUFF)) CALL PLOTDS9REG(NCBUFF)
        IF(LASCREG(NCBUFF)) CALL PLOTASCREG(NCBUFF)
!------------------------------------------------------------------------------
        END
