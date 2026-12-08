!------------------------------------------------------------------------------
! SUBROUTINE MEGARA_ASKPIX(NBUFF,PIXSIZE,LFLUX)
!
! Ask the parameters of the resampling of the hexagons of the MEGARA LCB
! RSS image in buffer NBUFF onto square pixels (see MEGARA_RASTER).
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer with a MEGARA LCB RSS image (LMEGARA(NBUFF) in the COMMON
!     block BLKMEGARA, see MEGARA_FIBERS).
!
! Returns
! -------
! PIXSIZE : REAL
!     Pixel size (positive), in the units of the fibre positions
!     (CFIBUNIT(NBUFF), usually arcsec). Default: 0.3 arcsec (the default
!     of convert_rss_cube in megaradrp); in other units, the same fraction
!     of the fibre spacing (0.537 arcsec), i.e. 0.3/0.537*HEXSIZE(NBUFF).
! LFLUX : LOGICAL
!     .TRUE. for flux conservation (default), .FALSE. for surface
!     brightness.
!------------------------------------------------------------------------------
        SUBROUTINE MEGARA_ASKPIX(NBUFF,PIXSIZE,LFLUX)
        IMPLICIT NONE
        INTEGER NBUFF
        REAL PIXSIZE
        LOGICAL LFLUX
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        REAL READF
        CHARACTER*255 READC
!
        CHARACTER*20 CDEF
        CHARACTER*255 COPT
!------------------------------------------------------------------------------
        IF(TRIM(CFIBUNIT(NBUFF)).EQ.'arcsec')THEN
          CDEF='0.3'
        ELSE
          WRITE(CDEF,'(G12.5)') 0.3/0.537*HEXSIZE(NBUFF)
          CDEF=ADJUSTL(CDEF)
        END IF
        PIXSIZE=0.0
        DO WHILE(.NOT.(PIXSIZE.GT.0.0))
          PIXSIZE=READF('Pixel size ('//TRIM(CFIBUNIT(NBUFF))//')', &
           TRIM(CDEF))
          IF(.NOT.(PIXSIZE.GT.0.0))THEN
            WRITE(*,101) 'ERROR: the pixel size must be positive'
          END IF
        END DO
        COPT=READC('Pixel values: [f]lux (conserved) or '// &
         '[s]urface brightness (f/s)','f','fs')
        LFLUX=(COPT(1:1).EQ.'f')
!------------------------------------------------------------------------------
101     FORMAT(A)
        END
