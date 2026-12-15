# Changelog

Notable user-visible changes in each version of xnirspec, newest first.
The git history has the details of every change.

## Unreleased

- The title of the IFU image gives the buffer of the RSS image it comes
  from, e.g. `IFU X=[2009,2019] of #1` (`of err #N` for an error buffer),
  with the buffer in the colour of its 1D cut.
- No compiler warnings (`-Wsurprising`) when the maximum image dimensions
  are configured above 16384: the large local arrays are declared with the
  `SAVE` attribute.
- Cuts along X of wavelength calibrated images: the top axis of the plot
  shows the wavelength scale (as the image), and the averaged rows are
  written inside the plot instead of above it.
- The file name written as the title of the image (above it, or inside it
  for wavelength calibrated images) is truncated on the left, starting with
  `...`, when it does not fit within the width of the image, so that its
  end is visible.
- Buttons moved: [w]hole from 6 to 7, x[=]y from 7 to 8, [m]apping from 8
  to 20 and s[Tt]atistic from 20 to 60 (button 6 is left free). The
  keyboard shortcuts are unchanged.
- New button 6, [u]nzoom (key u): goes back to the region of the image
  displayed before the last [z]oom or [w]hole, and so on backwards (up to
  100 steps). It is disabled while there is nothing to go back to. The
  history is kept when changing to another buffer with the same
  dimensions, and emptied when the displayed image has other dimensions.
- unrectify (button 28) no longer has a keyboard shortcut (the key u is
  now used by [u]nzoom).
- Questions that ask for two integers (e.g. the channel and scan regions
  of s[Tt]atistic): the answer must contain exactly two integers,
  separated by blanks and/or a comma; otherwise the question is asked
  again. A single number used to end the program with a runtime error,
  and answers such as ",5" (first value left unchanged), "5 7 9" or
  "2*7" (read as 7,7) were accepted.
- Statistics of a region (s[Tt]atistic and others): the minimum or
  maximum located at the first pixel of the region was reported at
  (1,1); regions with fewer than 20 pixels ended the program with a
  segmentation fault; and when a single pixel was selected (mask or BG-FG
  range), its value was taken from the first pixel of the region and
  nothing was printed (now its value and position are shown).

## 7.0 (2026-12-08)

- IFU reconstruction of FRIDA RSS images: 2D images with `INSTRUME='FRIDA'`
  and the keywords `SLCID01` to `SLCID30` are handled as RSS images, with
  the slice IDs written on the right of the image; the IFU image and the
  3D cube saved from them have the slices in IFU order.
- 3D cubes with `INSTRUME='FRIDA'`: the default collapse option is -2 (RSS
  image) and the default `oversampling_slice_width` is 2 (1 if 2 does not
  divide the cube dimension across the slices).
- New button 3, "IFU -> buff": stores the displayed IFU image (and its
  errors, if available) in a data buffer. For MEGARA LCB RSS images, the
  hexagons of the fibres are resampled onto square pixels with the exact
  pixel-hexagon overlaps; the pixel size (default 0.3 arcsec) and the type
  of values (flux conserved or surface brightness) are asked.
- Button 2 ([s]ave) with a MEGARA LCB RSS image: it can be saved as the 2D
  RSS image or as a 3D cube in which each wavelength is resampled onto
  square pixels as with button 3 (spatial axes `XOFFSET`/`YOFFSET`, no
  celestial WCS; errors added in quadrature). The messages also tell FRIDA
  RSS images apart from RSS images obtained from a 3D cube.
- Buttons 4 and 14 ("find lines 1" and "find lines 2") are merged into
  button 14, "find lines", which asks for the type of search; [b]oundary
  moves from button 3 to button 4.
- Button 15 has a fourth mode, "manual": the [x] and [y] cuts ask in the
  terminal for the first and last row or column (any rows or columns of
  the image; the defaults are the limits of the displayed region).
- When changing buffers, the IFU image or the 1D cut displayed in the
  upper-left plot is redrawn for the new buffer if it has the same
  properties; otherwise the previous plot is kept.
- 2D gaussian fit (button 24, [Cc]entroid, and box-9 offsets): the data
  are normalised by their peak value before the fit, so that the result
  does not depend on the units of the image (the fit failed for values of
  ~1e-5).
- New file CHANGELOG.md with the changes of each version.

## 6.9 (2026-12-07)

- RSS images obtained from 3D cubes: dashed grey lines between the slices,
  with the slice numbers (original cube numbering) on the right; they can
  be saved as 2D images or as the rebuilt 3D cube.
- Button 52 (IFU=TRUE/FALSE): [y] cut displays the IFU reconstruction of
  RSS images, with a colour bar, square pixels and the IFU coordinates and
  signal printed when clicking on it.
- IFU reconstruction of MEGARA LCB RSS images (`INSTRUME='MEGARA'`, 623
  rows): one hexagon per fibre at its position from the FIBERS extension,
  in arcsec (`PSCALE`), with grey borders, sky fibres hidden and invalid
  fibres outlined; a click prints the fibre number and its signal.
- Arrow buttons 57 and 58 (keys - and +) shift the columns of the IFU
  image, or the rows/columns of the displayed [x]/[y] cut, by their own
  width; the range is marked on the image (the first press only marks it).
- Button 44 toggles between automatic and manual limits of the 1D cuts;
  manual limits are kept for later cuts along the same axis.
- Layout: tick marks of the main image drawn inside, sunken 3D borders
  around the three figure regions, taller upper-left plots, histogram
  buttons moved to 171-174.

## 6.8 (2026-12-04)

- 3D IFU cubes can be converted into 2D RSS images when reading them
  (options -2 and -3, with `oversampling_slice_width` and the wavelength
  calibration taken from axis 3).
- The extension of a FITS file can be given in the command line as
  `file.fits[N]` (number counted from 0) or `file.fits[NAME]` (`EXTNAME`);
  the program stops with an error if it does not exist.
- New command-line options `-h`/`--help` and `-v`/`--version`, and Usage
  section in README.md.
- The program name and version are shown in the lower-right corner of the
  graphics window; the axis numbers of the image are smaller.

## 6.7 (2026-11-27)

- FITS extensions are numbered from 0 (primary HDU), as in astropy; the
  extension number is only asked when the file has more than one HDU, the
  default is the first image HDU, and the answer -1 lists the HDUs
  (fitsinfo layout); tables and empty HDUs are rejected.
- Tile-compressed images are read correctly (named `COMPRESSED_IMAGE` when
  `EXTNAME` is missing).
- New button 44 to set the limits of the 1D cuts plot manually (gauss fit
  moved to button 53); the min,max button uses only the displayed X range.
- The default `SEXPATH` is the directory containing `sex`.
- README converted to Markdown with updated installation instructions.

## 6.6 (2026-11-23)

- New buttons: color palette (55, viridis by default), gaussian fit to the
  displayed cut (44) and saving of the displayed cut in a FITS file (54);
  [o]ffsets moved to button 56.
- Wavelength scale on top of wavelength-calibrated images.
- The wavelength calibration requires a wavelength `CTYPE1` (`CD1_1` is
  accepted), is kept consistent with the image of each buffer, and is
  saved by SESCRFITS.
- Fix of the initial amplitude of the 2D gaussian fit (centroid).

## 6.5 (2026-11-21)

- Button 51 (overplot of cuts) is visible from the start and only active
  with more than one buffer.
- The plots are lowered so that they do not overlap the buttons (freeing
  the rest of the button row above the image).

## 6.4 (2026-11-21)

- Fixes in SLEEFITS, SESCRFITS and SUBIMATH that change the behaviour of
  the program: null mask orientation, box-9 offsets, wavelength
  calibration of rotated images, duplicated header records and error
  propagation when dividing by an X-cut with zeros.

## Earlier versions

Up to 6.3 (2026-11-11, when the version started to be taken from
`configure.ac`), see the git history.
