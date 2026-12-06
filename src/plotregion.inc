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
! Left column of figures: the upper region (1D cuts, IFU image) goes from
! YLEFTSPLIT to YBUTTBAR, with the plots from YBOTUPPLOT to YTOPPLOT; the
! lower region (histogram) goes from 0 to YLEFTSPLIT and contains the row
! of buttons 171-174 (Y 0.28 to 0.32) and, below it, the histogram, whose
! erased area ends at YHISTOERASE and whose plot ends at YTOPHISTO.
! YLEFTSPLIT is just above the buttons, so that the 3D border of the lower
! region (DRAWPANELS, two 1-pixel lines inside it) lies a couple of pixels
! above their top edge
        REAL YLEFTSPLIT,YBOTUPPLOT
        PARAMETER (YLEFTSPLIT=0.325)
! below the 1D cuts there are only the numeric labels and the X-axis label
! of PGLABEL (3.2 character heights of 0.8, i.e. 0.064 in NDC), plus a
! small margin above the border of the region
        PARAMETER (YBOTUPPLOT=YLEFTSPLIT+0.075)
        REAL YHISTOERASE,YTOPHISTO
        PARAMETER (YHISTOERASE=0.277,YTOPHISTO=0.26)
