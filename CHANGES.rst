1.0 (unreleased)
================

TBD -- First stable release.

New Features
------------

- The cursor-information readout (X/Y, RA/Dec, pixel value) is now shared
  between the ginga and bqplot backends via
  ``astrowidgets.cursor_info.CursorInfoMixin``. Both backends have a
  ``cursor`` property (``'top'``, ``'bottom'``, or ``None``) and a new
  ``sky_coordinate_format`` property that selects decimal degrees (the
  default) or sexagesimal for the RA/Dec display. The ginga readout now
  defaults to decimal degrees; set ``sky_coordinate_format`` to
  ``'sexagesimal'`` for the previous display. [#222]

- The bqplot ``ImageWidget`` no longer sends the whole image to the
  browser each time the cuts, stretch or colormap change. The pixels are
  sent once, when an image is loaded, and the cuts and stretch are applied
  in the browser, through the limits and the colors of the color scale. A
  stretch too steep to be drawn that way without banding, such as
  ``SqrtStretch`` or the default ``LogStretch``, is still applied to the
  pixels and sent when the cuts or stretch change, but as 8 bit, a quarter
  of the size; so are cuts too close together for the browser's 32 bit
  floats to tell apart. A stretch applied in the browser, such as the
  default ``AsinhStretch``, is drawn in 256 even steps between the cuts,
  so it shows fewer shades at the faint end than it did. After editing
  data in place, call ``load_image`` again: until then the picture may mix
  values from before and after the edit. Removing catalogs no longer sends
  the image either. [#244]

- The bqplot ``ImageWidget`` no longer sends every pixel of a big image to
  the browser. An image with more pixels than the viewer can show is
  averaged down to the size of the viewer before it is sent: about 1 MB
  for the default 500 pixel viewer, where a 4096 x 4096 camera frame was
  67 MB. When the view is zoomed in, the part of the image on view is sent
  at the resolution that zoom needs, a moment after the view stops moving,
  and drawn over the coarser picture of the whole image. Pixel
  coordinates, markers and the cursor readout are unchanged. A new
  ``pixel_density`` argument sets how many pixels are sent for each screen
  pixel of the viewer: the default is 1, and 2 gives a picture as sharp as
  a high-density screen can show, at four times the data.

Bug Fixes
---------

- Adapted the astropy-stretch color distribution used by the ginga
  ``ImageWidget`` to the new ColorDist hash contract in the upcoming
  ginga 7.1 (normalized float curve instead of integer levels), using
  ginga's new public ``set_hash()`` API where available while remaining
  compatible with released ginga. [#226, #229]

- Fixed the RA/Dec shown in the bqplot ``ImageWidget`` cursor readout,
  which transposed the x and y pixel coordinates when converting to sky
  coordinates. Also fixed both backends reading pixel 0's value for
  cursor positions slightly outside the image on the negative side.

- Fixed the bqplot ``ImageWidget`` so that mouse clicks no longer raise
  ``AttributeError`` and no longer block user-registered ``on_msg``
  callbacks. The dead click-to-center and interactive-marking code left
  over from before the switch to ``astro-image-display-api`` was removed;
  those features will be rebuilt (see #201). [#206]
