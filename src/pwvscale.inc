! Wavelength scale along the top axis of the plot of 1D cuts (upper-left
! plot area), for cuts along X of a wavelength calibrated buffer (the X
! axis of the plot is in pixels, as that of the image).
! - Request (COMMON block BLKPWVREQ): before calling SUBPLOT, the caller
!   sets LPWVREQ=.TRUE. and NBPWVREQ=buffer of the cut; SUBPLOT draws the
!   scale if that buffer is wavelength calibrated, and clears the request
!   (LPWVREQ=.FALSE.), so that the other plots drawn by SUBPLOT have no
!   wavelength scale.
! - Displayed plot (COMMON block BLKPWVSHOWN): LPWVSHOWN is .TRUE. if the
!   plot drawn by SUBPLOT has a wavelength scale, with the calibration of
!   the buffer at that time (CRPIXPWV, CRVALPWV, CDELTPWV), so that HPLOT
!   can redraw it with new limits (SUBPLOTBOX).
        LOGICAL LPWVREQ
        INTEGER NBPWVREQ
        COMMON/BLKPWVREQ/LPWVREQ,NBPWVREQ
        LOGICAL LPWVSHOWN
        REAL CRPIXPWV,CRVALPWV,CDELTPWV
        COMMON/BLKPWVSHOWN/LPWVSHOWN,CRPIXPWV,CRVALPWV,CDELTPWV
