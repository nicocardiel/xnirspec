!------------------------------------------------------------------------------
! SUBROUTINE HPLOT(COMMAND)
!
! Redraw the 1-D cuts displayed in the upper-left plot (the last profile
! drawn by SUBPLOT and, if any, the cuts of the other data buffers) with
! new plot limits. The box, labels and title are drawn as in SUBPLOT
! (SUBPLOTBOX), with the wavelength scale of the profile, if any.
!
! Parameters
! ----------
! COMMAND : CHARACTER*(*)
!     Determines how the new limits are computed:
!     'zoom'    : rectangle selected with the cursor (two clicks);
!     'whole'   : limits of the whole profile;
!     'min,max' : Y limits from the minimum and maximum of all the displayed
!                 cuts, using only the points within the current X limits
!                 (the Y limits do not change if there are no such points);
!     'manual'  : Xmin, Xmax, Ymin and Ymax are read from the terminal,
!                 using the current limits as default values (Xmax must
!                 be greater than Xmin, and Ymax greater than Ymin). Nothing
!                 is done if no profile has been drawn yet.
!------------------------------------------------------------------------------
        SUBROUTINE HPLOT(COMMAND)
        USE Dynamic_Arrays_XYPB
        IMPLICIT NONE
        INCLUDE 'plotregion.inc'                   !YTOPPLOT
        INCLUDE 'interface_xypb.inc'
! subroutine parameter
        CHARACTER*(*) COMMAND
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'largest.inc'
!
        INTEGER TRUEBEG,TRUELEN
        REAL READF
!
        INTEGER L1,L2
        INTEGER NLAST,N1LAST,N2LAST
        INTEGER ICOLORLAST,NSYMBLAST
        INTEGER NB
        REAL XPLAST(NXYMAX*NOVERSAMPMAX),YPLAST(NXYMAX*NOVERSAMPMAX)
        REAL XMIN,XMAX,YMIN,YMAX,DX,DY
        REAL XV1,XV2,YV1,YV2
        REAL XW1,XW2,YW1,YW2
        REAL OLD_CH
        REAL XC,YC,XC1,XC2,YC1,YC2
        REAL CHLAST
        REAL XMINNEW,XMAXNEW,YMINNEW,YMAXNEW
!delete REAL XPB(NXYMAX*NOVERSAMPMAX,NMAXBUFF)
!delete REAL YPB(NXYMAX*NOVERSAMPMAX,NMAXBUFF)
        CHARACTER*1 CH
        CHARACTER*50 CDEF
        LOGICAL LREPEAT
        LOGICAL LFOUND,LFOUNDB
        CHARACTER*2 CBUFF
        CHARACTER*255 CLABX,CLABY,CLABG
        LOGICAL LPB(NMAXBUFF)
!
        COMMON/BLKPLIMITS/XMIN,XMAX,YMIN,YMAX
        COMMON/BLKPNLAST/NLAST,N1LAST,N2LAST
        COMMON/BLKPLAST/XPLAST,YPLAST
        COMMON/BLKPCOLSYMB/ICOLORLAST,NSYMBLAST
        COMMON/BLKPCH/CHLAST
        COMMON/BLKPLABELS/CLABX,CLABY,CLABG
        COMMON/BLKP_ALLBUFF_L/LPB
!delete COMMON/BLKP_ALLBUFF_XY/XPB,YPB
!------------------------------------------------------------------------------
! manual limits: they are read before buffering the graphic output, so that
! the plot is not frozen while the user answers
        IF(COMMAND.EQ.'manual')THEN
          IF(NLAST.LE.0)THEN
            WRITE(*,101) 'ERROR: there is no 1-D profile displayed'
            RETURN
          END IF
          LREPEAT=.TRUE.
          DO WHILE(LREPEAT)
            WRITE(CDEF,*) XMIN
            XMINNEW=READF('Xmin',CDEF)
            WRITE(CDEF,*) XMAX
            XMAXNEW=READF('Xmax',CDEF)
            LREPEAT=(XMAXNEW.LE.XMINNEW)
            IF(LREPEAT) WRITE(*,101) 'ERROR: Xmax must be greater than Xmin. Try again.'
          END DO
          LREPEAT=.TRUE.
          DO WHILE(LREPEAT)
            WRITE(CDEF,*) YMIN
            YMINNEW=READF('Ymin',CDEF)
            WRITE(CDEF,*) YMAX
            YMAXNEW=READF('Ymax',CDEF)
            LREPEAT=(YMAXNEW.LE.YMINNEW)
            IF(LREPEAT) WRITE(*,101) 'ERROR: Ymax must be greater than Ymin. Try again.'
          END DO
          XMIN=XMINNEW
          XMAX=XMAXNEW
          YMIN=YMINNEW
          YMAX=YMAXNEW
        END IF
!------------------------------------------------------------------------------
! comenzamos buffering
        CALL PGBBUF
! almacenamos region de dibujo actual
        CALL PGQVP(0,XV1,XV2,YV1,YV2)
        CALL PGQWIN(XW1,XW2,YW1,YW2)
        CALL PGQCH(OLD_CH)
! definimos nueva region de dibujo para el plot
        CALL PGSCH(0.8)
        CALL PGSVP(0.05,0.37,YBOTUPPLOT,YTOPPLOT)
! definimos las nuevas coordenadas
        CALL PGSWIN(XMIN,XMAX,YMIN,YMAX)
!------------------------------------------------------------------------------
        IF(COMMAND.EQ.'zoom')THEN
          CALL RPGBAND(0,0,0.,0.,XC,YC,CH)
          XC1=XC
          YC1=YC
          CALL PGSCI(5)
          CALL RPGBAND(2,0,XC1,YC1,XC,YC,CH)
          CALL PGSCI(1)
          XC2=XC
          YC2=YC
          IF(XC2.LT.XC1)THEN
            XC=XC2
            XC2=XC1
            XC1=XC
          END IF
          IF(YC2.LT.YC1)THEN
            YC=YC2
            YC2=YC1
            YC1=YC
          END IF
          IF(XC1.LT.XMIN) XC1=XMIN
          IF(YC1.LT.YMIN) YC1=YMIN
          IF(XC2.GT.XMAX) XC2=XMAX
          IF(YC2.GT.YMAX) YC2=YMAX
          XMIN=XC1
          XMAX=XC2
          YMIN=YC1
          YMAX=YC2
          N1LAST=1
          N2LAST=NLAST
!..............................................................................
        ELSEIF(COMMAND.EQ.'whole')THEN
          CALL FINDMML(NLAST,1,NLAST,XPLAST,XMIN,XMAX)
          CALL FINDMML(NLAST,1,NLAST,YPLAST,YMIN,YMAX)
          DX=XMAX-XMIN
          XMIN=XMIN-DX/20.
          XMAX=XMAX+DX/20.
          DY=YMAX-YMIN
          YMIN=YMIN-DY/20.
          YMAX=YMAX+DY/20.
          N1LAST=1
          N2LAST=NLAST
!..............................................................................
        ELSEIF(COMMAND.EQ.'min,max')THEN
! Y limits from the points of all the displayed cuts (the last profile and
! the cuts of the other data buffers, drawn below with the same N1LAST,
! N2LAST range) whose X lies within the current X limits
          CALL FINDMMLX(NLAST,N1LAST,N2LAST,XPLAST,YPLAST,XMIN,XMAX, &
           YMINNEW,YMAXNEW,LFOUND)
          DO NB=1,NMAXBUFF/2
            IF(LPB(NB))THEN
              CALL FINDMMLX(NXYMAX*NOVERSAMPMAX,N1LAST,N2LAST,XPB(:,NB),YPB(:,NB), &
               XMIN,XMAX,YC1,YC2,LFOUNDB)
              IF(LFOUNDB)THEN
                IF(LFOUND)THEN
                  YMINNEW=MIN(YMINNEW,YC1)
                  YMAXNEW=MAX(YMAXNEW,YC2)
                ELSE
                  YMINNEW=YC1
                  YMAXNEW=YC2
                  LFOUND=.TRUE.
                END IF
              END IF
            END IF
          END DO
          IF(LFOUND)THEN
            DY=YMAXNEW-YMINNEW
! avoid a null Y range (constant signal) in PGSWIN
            IF(DY.LE.0.0) DY=MAX(ABS(YMAXNEW),1.0)
            YMIN=YMINNEW-DY/20.
            YMAX=YMAXNEW+DY/20.
          ELSE
            WRITE(*,101) 'WARNING: no points of the displayed cuts within the X range'
            WRITE(*,101) '=> Y limits unchanged'
          END IF
!..............................................................................
        ELSEIF(COMMAND.EQ.'manual')THEN
! the new limits have already been read; the whole profile is drawn (PGPLOT
! clips it at the viewport edges)
          N1LAST=1
          N2LAST=NLAST
!..............................................................................
        ELSE
          WRITE(*,101) '***FATAL ERROR***'
          WRITE(*,101) '=> unexpected COMMAND variable in HPLOT'
          WRITE(*,100) '=> COMMAND='
          L1=TRUEBEG(COMMAND)
          L2=TRUELEN(COMMAND)
          WRITE(*,101) COMMAND(L1:L2)
          INCLUDE 'deallocate_arrays.inc'
          STOP
        END IF
!------------------------------------------------------------------------------
! borramos plot previo
        CALL RPGERASW(0.00,0.40,YLEFTSPLIT,0.76,0)
! dibujamos caja y datos
        CALL PGSWIN(XMIN,XMAX,YMIN,YMAX)
        CALL SUBPLOTBOX(CLABX,CLABY,CLABG)
! dibujamos cortes adicionales
        DO NB=1,NMAXBUFF/2
          WRITE(CBUFF,'(A1,I1)') '#',NB
          CALL PGSCI(NB)
          CALL PGMTXT('R',1.2,REAL(NB-1)/REAL(NMAXBUFF/2),0.0,CBUFF)
          IF(LPB(NB))THEN
            CALL PGBIN(N2LAST-N1LAST+1,XPB(N1LAST,NB),YPB(N1LAST,NB),.TRUE.)
          END IF
        END DO
        CALL PGSCI(1)
! dibujamos el ultimo corte el ultimo para que quede por encima
        CALL PGSCI(ICOLORLAST)
        CALL PGSCH(CHLAST)
        IF(NSYMBLAST.LE.100)THEN
          CALL PGPOINT(N2LAST-N1LAST+1,XPLAST(N1LAST),YPLAST(N1LAST),NSYMBLAST)
        ELSEIF(NSYMBLAST.LE.105)THEN
          CALL PGSLS(NSYMBLAST-100)
          CALL PGLINE(N2LAST-N1LAST+1,XPLAST(N1LAST),YPLAST(N1LAST))
          CALL PGSLS(1)
        ELSEIF(NSYMBLAST.LE.205)THEN
          CALL PGSLS(NSYMBLAST-200)
          CALL PGBIN(N2LAST-N1LAST+1,XPLAST(N1LAST),YPLAST(N1LAST),.TRUE.)
          CALL PGSLS(1)
        END IF
        CALL PGSCI(1)
!------------------------------------------------------------------------------
! recuperamos region de dibujo inicial
        CALL PGSVP(XV1,XV2,YV1,YV2)
        CALL PGSWIN(XW1,XW2,YW1,YW2)
        CALL PGSCH(OLD_CH)
! terminamos buffering
        CALL PGEBUF
!------------------------------------------------------------------------------
100     FORMAT(A,$)
101     FORMAT(A)
        END
