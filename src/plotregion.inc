! Upper limit (normalized device coordinates) of the plot regions below the
! rows of buttons (main image, 1D cuts, IFU image, centroid, offsets,
! box-9 histograms, extraction). The 6th row of buttons (51 to 60) ends at
! Y=0.76; the plot titles and the numeric labels above the top axes need
! the space between YTOPPLOT and the buttons. After changing this value,
! run "make clean && make" (Automake does not track INCLUDE dependencies).
        REAL YTOPPLOT
        PARAMETER (YTOPPLOT=0.707)
! Lower limit (NDC) of the rows of buttons 1 to 60, i.e. upper limit of
! the regions of the figures below them (see DRAWPANELS)
        REAL YBUTTBAR
        PARAMETER (YBUTTBAR=0.76)
