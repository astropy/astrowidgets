import asyncio
import math
from contextlib import contextmanager
from pathlib import Path

import astropy.visualization as apviz
import ipywidgets as ipw
import numpy as np
from astro_image_display_api.image_viewer_logic import (
    ImageViewerLogic,
    docs_from_image_viewer_logic_if_missing,
)
from astropy.nddata import NDData
from bqplot import Axis, ColorScale, Figure, LinearScale, PanZoom, Scatter
from bqplot_image_gl import ImageGL
from bqplot_image_gl.interacts import (
    MouseInteraction,
    keyboard_events,
    mouse_events,
)
from matplotlib import pyplot
from matplotlib.colors import to_hex

from astrowidgets.cursor_info import CursorInfoMixin


class _AstroImage(ipw.VBox):
    """
    Encapsulate an image as a bqplot figure inside a box.

    bqplot is involved for its pan/zoom capabilities, and it presents as
    a box to obscure the usual bqplot properties and methods.
    """

    def __init__(
        self, image_data=None, display_width=500, viewer_aspect_ratio=1.0
    ):
        super().__init__()

        self._viewer_aspect_ratio = viewer_aspect_ratio

        self._display_width = display_width
        self._display_height = self._viewer_aspect_ratio * self._display_width

        layout = ipw.Layout(
            width=f"{self._display_width}px",
            height=f"{self._display_height}px",
            justify_content="center",
        )

        self._figure_layout = layout

        scale_x = LinearScale(
            min=0,
            max=1,  # self._image_shape[1],
            allow_padding=False,
        )
        scale_y = LinearScale(
            min=0,
            max=1,  # self._image_shape[0],
            allow_padding=False,
        )
        self._scales = {"x": scale_x, "y": scale_y}
        axis_x = Axis(scale=scale_x, visible=False)
        axis_y = Axis(scale=scale_y, orientation="vertical", visible=False)
        scales_image = {
            "x": scale_x,
            "y": scale_y,
            "image": ColorScale(max=1, min=0, scheme="Greys"),
        }

        self._image_shape = None

        self._scatter_marks = {}

        self._figure = Figure(
            scales=self._scales,
            axes=[axis_x, axis_y],
            fig_margin={"top": 0, "left": 0, "right": 0, "bottom": 0},
            layout=layout,
        )

        # The picture of the whole image. Never compressed, whatever
        # bqplot-image-gl's environment variable says: compressing squeezes
        # each array into 8 bits over its own range, which is wrong for
        # pixels that the color scale's limits are still to be applied to.
        self._image = ImageGL(
            image=np.zeros(shape=[1, 1]),
            scales=scales_image,
            compression="none",
        )
        # A sharper picture of part of the image, drawn over the first when
        # that one is coarser than the screen: see `set_detail`. It shares
        # the color scale, so the cuts and colors of the two always match.
        self._detail = ImageGL(
            image=np.zeros(shape=[1, 1], dtype=np.float32),
            scales=scales_image,
            compression="none",
            visible=False,
        )

        self._figure.marks = (self._image, self._detail)

        panzoom = PanZoom(
            scales={"x": [scales_image["x"]], "y": [scales_image["y"]]}
        )
        interaction = MouseInteraction(
            x_scale=scales_image["x"],
            y_scale=scales_image["y"],
            move_throttle=70,
            next=panzoom,
            events=keyboard_events + mouse_events,
        )

        self._figure.interaction = interaction

        # Keep track of this separately so that it is easy to change
        # its state.
        self._panzoom = panzoom

        if image_data:
            self.set_data(image_data, reset_view=True)

        self.children = (self._figure,)

    @property
    def data_aspect_ratio(self):
        """
        Aspect ratio of the image data, horizontal size over vertical size.
        """
        return self._image_shape[0] / self._image_shape[1]

    def reset_scale_to_fit_image(self):
        wide = self.data_aspect_ratio < 1
        tall = self.data_aspect_ratio > 1
        square = self.data_aspect_ratio == 1

        if wide:
            self._scales["x"].min = 0
            self._scales["x"].max = self._image_shape[1]
            self._set_scale_aspect_ratio_to_match_viewer()
        elif tall or square:
            self._scales["y"].min = 0
            self._scales["y"].max = self._image_shape[0]
            self._set_scale_aspect_ratio_to_match_viewer(reset_scale="x")

        # Great, now let's center
        self.center = (self._image_shape[1] / 2, self._image_shape[0] / 2)

    def _set_scale_aspect_ratio_to_match_viewer(self, reset_scale="y"):
        # Set the scales so that they match the aspect ratio
        # of the viewer, preserving the current image center.
        width_x, width_y = self.scale_widths
        frozen_width = {"y": width_x, "x": width_y}
        scale_aspect = width_x / width_y
        figure_x = float(self._figure.layout.width[:-2])
        figure_y = float(self._figure.layout.height[:-2])
        figure_aspect = figure_x / figure_y
        current_center = self.center
        if abs(figure_aspect - scale_aspect) > 1e-4:
            # Make the scale aspect ratio match the
            # figure layout aspect ratio
            if reset_scale == "y":
                scale_factor = 1 / figure_aspect
            else:
                scale_factor = figure_aspect

            self._scales[reset_scale].min = 0
            self._scales[reset_scale].max = (
                frozen_width[reset_scale] * scale_factor
            )
            self.center = current_center

    @contextmanager
    def _hold_all_sync(self):
        """
        Batch trait sync messages for the image mark, its color scale and
        both axis scales so that the front end receives a single state
        update per widget, and hence redraws once, instead of redrawing
        after every trait assignment.

        These are separate widgets, so each still syncs its own message and
        the front end redraws on each. On exit the contexts release -- and
        each widget flushes -- in reverse of the order entered here, so the
        entry order is chosen to make the image marks flush first, then the
        color scale, then the scales. That way the front end never draws
        the old image against the new scales (a "refit" flash) nor recolors
        the old image before the new data arrives.
        """
        with (
            self._scales["y"].hold_sync(),
            self._scales["x"].hold_sync(),
            self._image.scales["image"].hold_sync(),
            self._image.hold_sync(),
            self._detail.hold_sync(),
        ):
            yield

    def set_data(self, image_data, reset_view=True, image_shape=None, block=1):
        """
        Set the picture of the whole image.

        Parameters
        ----------
        image_data : `numpy.ndarray`
            The picture: the image itself, or a smaller version of it.
        reset_view : bool, optional
            If True, set the view to fit the image.
        image_shape : tuple of int, optional
            The shape of the image, if ``image_data`` is a smaller version
            of it.
        block : int, optional
            The number of image pixels, in each direction, that one pixel
            of ``image_data`` is drawn over.
        """
        if image_shape is None:
            image_shape = image_data.shape
        self._image_shape = tuple(image_shape)

        with self._hold_all_sync():
            if reset_view:
                self.reset_scale_to_fit_image()

            # Set the image data and map it to the bqplot figure so that
            # cursor location corresponds to the underlying array index.
            # The offset follows the convention that the index corresponds
            # to the center of the pixel.
            self._image.image = image_data
            self._image.x = [-0.5, image_data.shape[1] * block - 0.5]
            self._image.y = [-0.5, image_data.shape[0] * block - 0.5]

    def set_detail(self, image_data, x_start, y_start, block=1, alone=False):
        """
        Draw a sharper picture of part of the image over the whole one.

        Parameters
        ----------
        image_data : `numpy.ndarray`
            The picture.
        x_start, y_start : int
            Index of the image pixel at the bottom left of the picture.
        block : int, optional
            The number of image pixels, in each direction, that one pixel
            of ``image_data`` is drawn over.
        alone : bool, optional
            If True, hide the picture of the whole image, so that it does
            not show through where this one has pixels that are not drawn.
        """
        with self._image.hold_sync(), self._detail.hold_sync():
            self._detail.image = image_data
            self._detail.x = [
                x_start - 0.5,
                x_start + image_data.shape[1] * block - 0.5,
            ]
            self._detail.y = [
                y_start - 0.5,
                y_start + image_data.shape[0] * block - 0.5,
            ]
            self._detail.visible = True
            self._image.visible = not alone

    def remove_detail(self):
        """
        Leave only the picture of the whole image on the screen.
        """
        with self._image.hold_sync(), self._detail.hold_sync():
            if self._detail.visible:
                self._detail.visible = False
                # Let the front end drop the picture it holds.
                self._detail.image = np.zeros(shape=[1, 1], dtype=np.float32)
            self._image.visible = True

    @property
    def scale_widths(self):
        width_x = self._scales["x"].max - self._scales["x"].min
        width_y = self._scales["y"].max - self._scales["y"].min
        return (width_x, width_y)

    @property
    def viewer_size(self):
        """
        The size of the viewer in pixels, as a tuple of (width, height).
        """
        width = float(self._figure.layout.width[:-2])
        height = float(self._figure.layout.height[:-2])
        return (width, height)

    @property
    def center(self):
        """
        Center of current view in pixels in x, y.
        """
        x_center = (self._scales["x"].min + self._scales["x"].max) / 2
        y_center = (self._scales["y"].min + self._scales["y"].max) / 2
        return (x_center, y_center)

    @center.setter
    def center(self, value):
        x_c, y_c = value

        width_x, width_y = self.scale_widths
        self._scales["x"].max = x_c + width_x / 2
        self._scales["x"].min = x_c - width_x / 2
        self._scales["y"].max = y_c + width_y / 2
        self._scales["y"].min = y_c - width_y / 2

    @property
    def interaction(self):
        return self._figure.interaction

    def set_color(self, colors):
        # colors here means a list of hex colors
        self._image.scales["image"].colors = colors

    def set_color_limits(self, low, high):
        """
        Set the pixel values drawn in the first and last of the colors.

        The front end maps pixel values to colors on the GPU, so this
        changes the display by sending two numbers, not the image.

        Parameters
        ----------
        low, high : float
            The pixel values drawn in the first and in the last color.
            Values outside this range are drawn in the nearer of the two.
        """
        color_scale = self._image.scales["image"]
        with color_scale.hold_sync():
            color_scale.min = float(low)
            color_scale.max = float(high)

    def _check_file_exists(self, filename, overwrite=False):
        if Path(filename).exists() and not overwrite:
            raise ValueError(
                f"File named {filename} already exists. Use "
                f"overwrite=True to overwrite it."
            )

    def save_png(self, filename, overwrite=False):
        self._check_file_exists(filename, overwrite=overwrite)
        self._figure.save_png(filename)

    def save_svg(self, filename, overwrite=False):
        self._check_file_exists(filename, overwrite=overwrite)
        self._figure.save_svg(filename)

    def set_pan(self, on_or_off):
        self._panzoom.allow_pan = on_or_off

    def set_scroll_zoom(self, on_or_off):
        self._panzoom.allow_zoom = on_or_off

    def set_size(self, size, direction):
        """
        Set the size of the scales to the desired size.

        Parameters
        ----------
        size : float
            The size in pixels to set the scale to.

        direction : {'x', 'y', 'smallest'}
            The direction in which to set the size. If 'x', the x scale
            will be set to the desired size. If 'y', the y scale will be
            set to the desired size. If 'smallest', the scale with the
            smallest viewer size will be set to the desired size.
        """
        if direction == "smallest":
            # Set the scale with the smallest width to the desired size
            if self.viewer_size[0] < self.viewer_size[1]:
                direction = "x"
            else:
                direction = "y"

        scale_to_set = self._scales[direction]
        cen = {}
        cen["x"], cen["y"] = self.center
        with scale_to_set.hold_trait_notifications():
            scale_to_set.min = cen[direction] - size / 2
            scale_to_set.max = cen[direction] + size / 2

        reset_scale = "x" if direction == "y" else "y"

        self._set_scale_aspect_ratio_to_match_viewer(reset_scale)

    def set_zoom_level(self, zoom_level):
        """
        Set zoom level of viewer. A zoom level of 1 means 1 pixel
        in the image is 1 pixel in the viewer, i.e. the scale width
        in the horizontal direction matches the width in pixels
        of the figure.
        """

        # The width is reset here but the height could be set instead
        # and the result would be the same.
        figure_width = float(self._figure.layout.width[:-2])
        new_width = figure_width / zoom_level
        self.set_size(new_width, "x")
        self._set_scale_aspect_ratio_to_match_viewer("y")

    def get_current_width(self):
        """
        Get the zoom level of the current view, if such a view has been set.

        A zoom level of 1 means 1 pixel in the image is 1 pixel in the viewer,
        i.e. the scale width in the horizontal direction matches the width in
        pixels of the figure.
        """
        if self._image_shape is None:
            return None

        # The width is used here but the height could be used instead
        # and the result would be the same since the pixels are square.
        scale_width = self.scale_widths[1]

        return scale_width

    def plot_named_markers(
        self, x, y, mark_id, color="yellow", size=100, shape="circle", **kwd
    ):
        scale_dict = {"x": self._scales["x"], "y": self._scales["y"]}
        sc = Scatter(
            scales=scale_dict,
            x=np.asarray(x),
            y=np.asarray(y),
            colors=[color],
            default_size=size,
            marker=shape,
            fill=False,
        )

        self._scatter_marks[mark_id] = sc
        self._update_marks()

    def remove_named_markers(self, mark_id):
        if isinstance(mark_id, str):
            if mark_id == "*":
                self.remove_markers()
                return
            else:
                mark_id = [mark_id]
        for m_id in mark_id:
            try:
                del self._scatter_marks[m_id]
            except KeyError:
                raise ValueError(f"Markers {m_id} are not present.")

        self._update_marks()

    def remove_markers(self):
        self._scatter_marks = {}
        self._update_marks()

    def _update_marks(self):
        marks = [self._image, self._detail, *self._scatter_marks.values()]
        self._figure.marks = marks


# The number of colors the bqplot-image-gl front end draws an image in: it
# resamples whatever list of colors it is given to this many.
_LEVELS = 256

# The biggest step in brightness, as a fraction of black to white, that a
# stretch may make from one color to the next and still be built into the
# colors. Building a stretch in sorts the pixels into `_LEVELS` equal bins
# between the cuts *before* stretching them, so a stretch that is steep
# somewhere draws everything in one of those bins as a single shade: the
# default log stretch puts the faintest 0.4% of the range, which it spreads
# over a quarter of the way from black to white, into one. A stretch
# steeper than this is applied to the pixels instead, which costs sending
# the image again each time the cuts or the stretch change.
#
# The linear stretch steps by 1 / 255, the default asinh by 0.013, the
# square root by 0.063 at its steepest and the default log by 0.23. At
# 0.05 the square root is applied to the pixels: built into the colors,
# its first step is 16 of 255 levels of brightness.
_MAX_BUILT_IN_STEP = 0.05


def _stretch_fits_in_colors(stretch):
    """
    Decide whether a stretch can be built into the colors of an image.

    Parameters
    ----------
    stretch : `astropy.visualization.BaseStretch`
        The stretch.

    Returns
    -------
    bool
        True if the stretch never steps by more than `_MAX_BUILT_IN_STEP`
        from one of the `_LEVELS` colors to the next, so that drawing with
        it built into the colors -- see `bqcolors` -- looks the same as
        stretching the pixels.
    """
    levels = np.asarray(stretch(np.linspace(0, 1, _LEVELS)), dtype=float)
    if not np.all(np.isfinite(levels)):
        return False
    return bool(np.max(np.abs(np.diff(levels))) <= _MAX_BUILT_IN_STEP)


def _scale_to_levels(data, low, high, stretch):
    """
    Scale an image to the number of the color each pixel is drawn in.

    Parameters
    ----------
    data : array-like
        The image, two dimensional.
    low, high : float
        The pixel values drawn in the first and in the last color.
    stretch : `astropy.visualization.BaseStretch`
        The stretch applied between them.

    Returns
    -------
    `numpy.ndarray`
        The image as uint8, a quarter the size of float32, each pixel the
        number of the color it is drawn in: the front end has only `_LEVELS`
        colors, so nothing that reaches the screen is lost. If the image
        has NaNs, which uint8 cannot hold and which the front end leaves
        undrawn, it is float32 from 0 to 1 instead.
    """
    # One float32 buffer, filled and then worked on in place. The interval
    # subtracts in the precision of the data before the result is stored,
    # so an image that float32 cannot hold is still scaled exactly.
    scaled = apviz.ManualInterval(low, high)(
        data, out=np.empty(np.shape(data), dtype=np.float32)
    )
    stretch(scaled, out=scaled, clip=True)
    if np.isnan(scaled).any():
        return scaled
    # The front end draws a value from 0 to 1 in color number
    # floor(256 * value), and the last color for 1 itself.
    scaled *= _LEVELS
    np.minimum(scaled, _LEVELS - 1, out=scaled)
    return scaled.astype(np.uint8)


def _cuts_fit_in_float32(low, high):
    """
    Decide whether the front end can apply a pair of cut levels itself.

    Parameters
    ----------
    low, high : float
        The pixel values to draw in the first and in the last color.

    Returns
    -------
    bool
        True if the front end, which holds the pixels and these limits as
        32 bit floats and divides by their difference, can tell `_LEVELS`
        values apart between them. False if they are not numbers, are
        equal or reversed, or are closer together than that, as a few
        counts on top of a large offset are. Such cuts are applied to the
        pixels instead, as astropy's interval applies them.
    """
    biggest = max(abs(low), abs(high))
    if not biggest <= np.finfo(np.float32).max:
        # Not numbers, or too big for a 32 bit float.
        return False
    return bool(high - low > _LEVELS * np.spacing(np.float32(biggest)))


# How long, in seconds, the view has to stay as it is after a pan or zoom
# in the browser before the part of the image on view is sent sharp. A pan
# or zoom arrives as a stream of changes, and the browser stretches the
# picture it has until this long after the last of them.
SHARPEN_DELAY = 0.3


# How many rows of an image are averaged at a time, to keep what
# averaging needs in memory to a few megabytes.
_ROWS_PER_BAND = 256


def block_mean(data, block):
    """
    Average an image over squares of ``block`` x ``block`` pixels.

    Parameters
    ----------
    data : array-like
        The image, two dimensional.
    block : int
        The size of the squares.

    Returns
    -------
    `numpy.ndarray`
        The means, as float64, of the squares that start at the first
        pixel of the image. Pixels at the top and right that do not fill a
        square are left out: drawn as a full square they would reach past
        the edge of the image. NaN pixels are left out of the mean of
        their square, which is NaN only if all of it is.
    """
    data = np.asarray(data)
    n_y, n_x = (size // block for size in data.shape)
    means = np.empty((n_y, n_x), dtype=np.float64)
    rows_per_band = max(_ROWS_PER_BAND // block, 1)
    for start in range(0, n_y, rows_per_band):
        stop = min(start + rows_per_band, n_y)
        squares = data[start * block : stop * block, : n_x * block].reshape(
            stop - start, block, n_x, block
        )
        band = squares.mean(axis=(1, 3), dtype=np.float64)
        if np.isnan(band).any():
            present = ~np.isnan(squares)
            total = np.where(present, squares, 0).sum(
                axis=(1, 3), dtype=np.float64
            )
            # Nothing divided by nothing is the NaN wanted for a square
            # with no pixels present.
            with np.errstate(invalid="ignore"):
                band = total / present.sum(axis=(1, 3))
        means[start:stop] = band
    return means


def _whole_blocks(image_pixels_per_sample):
    # The number of image pixels to average into each pixel sent, rounded
    # down so that the picture is never coarser than asked for. A hair is
    # added first so that a view of, say, exactly 8 image pixels to each
    # does not come out as 7 from rounding in the arithmetic of the view.
    return max(1, math.floor(image_pixels_per_sample + 1e-6))


def whole_image_block(image_shape, viewer_size, pixel_density=1):
    """
    Work out how far a picture of a whole image can be averaged down.

    Parameters
    ----------
    image_shape : tuple of int
        The shape of the image, rows then columns.
    viewer_size : tuple of float
        The width and height of the viewer, in screen pixels.
    pixel_density : float, optional
        The number of pixels to send, in each direction, for each screen
        pixel.

    Returns
    -------
    int
        The size of the squares of pixels that can be averaged into one
        -- see `block_mean` -- and still leave ``pixel_density`` pixels to
        each screen pixel when the whole image is fitted in the viewer.
        It is 1 if the image has to be sent as it is.
    """
    n_y, n_x = image_shape
    width, height = viewer_size
    block = _whole_blocks(max(n_x / width, n_y / height) / pixel_density)
    # An image far longer than it is wide still gets a pixel across.
    return max(1, min(block, n_y, n_x))


def part_on_view(image_shape, x_range, y_range, viewer_size, pixel_density=1):
    """
    Work out which part of an image a view shows, and how sharp it can be.

    Parameters
    ----------
    image_shape : tuple of int
        The shape of the image, rows then columns.
    x_range, y_range : tuple of float
        The ends of the view in each direction, in pixel coordinates,
        where a pixel is drawn from half a pixel below its index to half
        a pixel above.
    viewer_size : tuple of float
        The width and height of the viewer, in screen pixels.
    pixel_density : float, optional
        The number of pixels to send, in each direction, for each screen
        pixel.

    Returns
    -------
    x_start, x_stop, y_start, y_stop, block : int
        The view shows ``image[y_start:y_stop, x_start:x_stop]``, which
        can be averaged over squares of ``block`` pixels -- see
        `block_mean` -- and still leave ``pixel_density`` pixels to each
        screen pixel. The part is widened to whole squares counted from
        the first pixel of the image, so that the squares of one view line
        up with those of the next, but never past the last whole square.
        `None` if the view shows none of the image.
    """
    width, height = viewer_size
    image_pixels_per_screen_pixel = min(
        (x_range[1] - x_range[0]) / width, (y_range[1] - y_range[0]) / height
    )
    if not image_pixels_per_screen_pixel > 0:
        return None
    block = _whole_blocks(image_pixels_per_screen_pixel / pixel_density)

    part = []
    n_y, n_x = image_shape
    for (low, high), size in ((x_range, n_x), (y_range, n_y)):
        start = max(math.floor(low + 0.5), 0)
        stop = min(math.ceil(high + 0.5), size)
        start = start // block * block
        stop = min(-(-stop // block) * block, size // block * block)
        if stop <= start:
            return None
        part += [start, stop]
    return (*part, block)


def bqcolors(colormap, reverse=False, stretch=None):
    """
    Make the list of colors bqplot draws an image in.

    Parameters
    ----------
    colormap : str
        Name of a matplotlib colormap.
    reverse : bool, optional
        If True, reverse the order of the colors.
    stretch : `astropy.visualization.BaseStretch`, optional
        A stretch to build into the colors. The front end picks a color by
        where a pixel value falls, linearly, between the two color limits.
        A stretch is applied to that same 0 to 1 quantity, so spacing the
        colors by the stretch draws the stretched image without the pixel
        values having to be changed.

    Returns
    -------
    list of str
        `_LEVELS` colors, as hex strings.
    """
    levels = np.linspace(0, 1, _LEVELS)
    if stretch is not None:
        levels = np.clip(stretch(levels), 0, 1)

    # Make a matplotlib colormap object
    mpl = pyplot.get_cmap(colormap, _LEVELS)

    # Get RGBA colors
    mpl_colors = mpl(levels)

    # Convert RGBA to hex
    bq_colors = [to_hex(mpl_colors[i, :]) for i in range(_LEVELS)]

    if reverse:
        bq_colors = bq_colors[::-1]

    return bq_colors


# The inheritance order below matters -- VBox needs to come first
@docs_from_image_viewer_logic_if_missing
class ImageWidget(ipw.VBox, CursorInfoMixin, ImageViewerLogic):
    def __init__(
        self,
        *args,
        display_width=500,
        display_aspect_ratio=1,
        pixel_density=1,
    ):
        """
        Parameters
        ----------
        display_width : int, optional
            Width of the viewer, in screen pixels.
        display_aspect_ratio : float, optional
            Height of the viewer divided by its width.
        pixel_density : float, optional
            The number of pixels sent to the browser, in each direction,
            for each screen pixel of the viewer. An image with more pixels
            than the viewer can show is averaged down to this before it is
            sent, and the part on view is sent sharper once the view is
            zoomed in. Use 2 for a picture as sharp as a high-density
            ("retina") screen can show, at four times the data.
        """
        if not pixel_density > 0:
            raise ValueError(
                f"pixel_density must be greater than zero, not {pixel_density}"
            )
        super().__init__(*args)
        # ImageViewerLogic is a dataclass; we do not run its __init__, so run
        # the post-init hook it would otherwise provide to set up its state.
        ImageViewerLogic.__post_init__(self)

        self._astro_im = _AstroImage(
            display_width=display_width,
            viewer_aspect_ratio=display_aspect_ratio,
        )
        # Cut out the sky background at the bottom and clip only the
        # brightest pixels at the top.
        self._default_cuts = apviz.AsymmetricPercentileInterval(30, 96)
        self._default_stretch = None
        self._default_colormap = "Greys_r"
        # The API layer stores settings per image, so nothing can be stored
        # before a load; apply the default colormap directly to the front
        # end so the empty viewer already shows it. When the first image is
        # loaded, _render_image stores the widget defaults for it so that
        # the get_* methods report what is displayed.
        self._astro_im.set_color(bqcolors(self._default_colormap))

        self._data = None
        self._wcs = None

        self._pixel_density = pixel_density

        # The picture of the whole image that the front end is sent: the
        # image itself if the viewer can show every pixel of it, otherwise
        # its mean over squares of this many pixels.
        self._whole = None
        self._whole_block = 1

        # True while the front end holds that picture as pixel values, so
        # that it need not be sent again.
        self._front_end_has_pixels = False

        # True while the front end applies the cuts and the stretch: see
        # ``_update_display``.
        self._front_end_scales = True

        # The cuts and stretch applied to the pixels before they are sent,
        # as (low, high, stretch), or None while the front end applies them.
        self._scaling = None

        # The part of the image the front end holds a sharper picture of,
        # as `part_on_view` gives it, or None; the pixel values of that
        # picture; and whether it was sent with the cuts and stretch
        # applied.
        self._detail_part = None
        self._detail_pixels = None
        self._detail_is_scaled = False

        # The timer running until the view has stopped changing.
        self._sharpen_timer = None

        # Inside _batch_update the _apply_* hooks only note, here, that the
        # display or the sharp part needs bringing up to date; it is done
        # once at the end.
        self._batching = False
        self._display_is_stale = False
        self._view_is_stale = False

        # Use this to manage whether or not to send changes in zoom level
        # to the viewer.
        self._viewport_change_source_is_gui = False

        # Guards re-entrancy while we programmatically update the viewport.
        self._updating_viewport = False

        # Provide an Output widget to which prints can be directed for
        # debugging.
        self._print_out = ipw.Output()

        self._init_mouse_callbacks()
        self._init_watch_image_changes()
        self.children = [self._astro_im, self._init_cursor_info()]

    def _init_mouse_callbacks(self):

        def on_mouse_message(interaction, event_data, buffers):
            """
            This function simply detects the event type then dispatches
            to the method that handles that event.

            The ``event_data`` contains all of the information we need.
            """
            if event_data["event"] == "mousemove":
                self._mouse_move(event_data)
            elif event_data["event"] == "click":
                self._mouse_click(event_data)

        self._astro_im.interaction.on_msg(on_mouse_message)

    def _mouse_move(self, event_data):
        self._update_cursor_text(
            event_data["domain"]["x"], event_data["domain"]["y"]
        )

    def _mouse_click(self, event_data):
        if self._data is None:
            # Nothing to display, so exit
            return

        # Interactive click features (click-to-center, interactive marking)
        # were removed in the migration to the astro-image-display-api and
        # will be rebuilt, see #201. Until then this is intentionally a
        # no-op so that clicks do not raise and user-registered on_msg
        # callbacks still run.

    # Update the viewport to match changes in the UI
    def _init_watch_image_changes(self):
        """
        Watch for changes to the image scales, which indicate the user
        has either changed the zoom or has panned, and update the stored
        viewport (center and field of view) to match.
        """

        def update_viewport(event):
            """
            Watch for changes in the viewport (pan or zoom) from the viewer.
            """
            new_width = self._astro_im.get_current_width()
            if (
                new_width is None
                or self._updating_viewport
                or not self._displayed_image_labels
            ):
                # There is no image yet, or this object is in the process
                # of changing the viewport, so return
                return

            # A pan or zoom in the GUI is always a change to the view of
            # the displayed image.
            image_label = self._displayed_image_labels[0]
            current = self.get_viewport(
                sky_or_pixel="pixel", image_label=image_label
            )
            old_width = current["fov"]
            old_center = current["center"]
            new_center = self._astro_im.center

            width_changed = np.abs(new_width - old_width) > 1e-3
            center_changed = (
                old_center is None
                or np.abs(new_center[0] - old_center[0]) > 1e-3
                or np.abs(new_center[1] - old_center[1]) > 1e-3
            )

            # Do nothing if neither the zoom nor the pan has changed
            if width_changed or center_changed:
                # Let the viewport handler know the GUI itself generated this
                # change, which means the GUI does not need to be updated.
                self._viewport_change_source_is_gui = True
                self.set_viewport(
                    center=new_center, fov=new_width, image_label=image_label
                )

        # Observe changes to the maximum of both the x and y scales so that
        # horizontal pan, vertical pan, and zoom are all detected. Observing
        # the maximum (rather than the minimum) of each scale is sufficient
        # because a pan shifts both ends of a scale.
        #
        # If things seem laggy in the future, check whether throttling
        # the updates helps.
        for scale in (
            self._astro_im._scales["x"],
            self._astro_im._scales["y"],
        ):
            scale.observe(update_viewport, names="max")

    def _color_limits(self, image_label):
        """
        Work out the pixel values the cuts stored for a label stand for.

        Parameters
        ----------
        image_label : str
            Resolved label of a displayed image.

        Returns
        -------
        low, high : float
            The pixel values to draw in the first and in the last color,
            as the cuts give them: they may be equal, reversed or not
            numbers at all. See `_cuts_fit_in_float32`.
        """
        cuts = self.get_cuts(image_label=image_label)
        low, high = cuts.get_limits(np.asarray(self._data))
        return float(low), float(high)

    def _colors(self, image_label):
        """
        Make the colors to draw a label's image in.

        Parameters
        ----------
        image_label : str
            Resolved label of a displayed image.

        Returns
        -------
        list of str
            The colors of the label's stored colormap, with its stored
            stretch built in while the front end applies the cuts and
            stretch. While they are applied to the pixels instead, the
            colors are evenly spaced.
        """
        stretch = None
        if self._front_end_scales:
            stretch = self.get_stretch(image_label=image_label)
        return bqcolors(
            self.get_colormap(image_label=image_label), stretch=stretch
        )

    def _update_display(self, image_label):
        """
        Bring the front end up to date with the settings stored for a label.

        What is sent depends on the stretch and the cuts -- see
        `_stretch_fits_in_colors` and `_cuts_fit_in_float32`.

        Usually the front end applies both: the pixels are sent once, as
        they are, the cuts become the limits of the color scale and the
        stretch the spacing of its colors. The front end maps pixel values
        to colors on the GPU, so after the first time this sends two
        numbers or a list of colors, never the image.

        For a stretch too steep to build into the colors, or cuts the
        front end cannot apply, the cuts and the stretch are applied to
        the pixels here, and the result sent, each time either changes.

        Data edited in place has to be loaded again. Until it is, the
        front end may hold pixels from before the edit while the limits,
        and any pixels sent since, come from the data as it is now.

        The pixels sent are not all of a big image, but two pictures no
        bigger than the viewer can show: one of the whole image and, when
        that is coarser than the screen, one of the part on view -- see
        ``_update_detail``.

        Parameters
        ----------
        image_label : str
            Resolved label of a displayed image.
        """
        if self._data is None:
            return
        if self._batching:
            self._display_is_stale = True
            return

        stretch = self.get_stretch(image_label=image_label)
        low, high = self._color_limits(image_label)
        self._front_end_scales = _stretch_fits_in_colors(
            stretch
        ) and _cuts_fit_in_float32(low, high)
        placement = {
            "reset_view": False,
            "image_shape": np.shape(self._data),
            "block": self._whole_block,
        }

        with self._astro_im._hold_all_sync():
            if self._front_end_scales:
                self._scaling = None
                if not self._front_end_has_pixels:
                    # float32 is the one type the front end draws by
                    # value: it reads uint8 as a fraction of 255, converts
                    # float64 itself after it has been sent at twice the
                    # size, and refuses the rest. Always a copy: handed
                    # the caller's own array, the image trait would see
                    # no change when that array is edited and loaded
                    # again, and send nothing.
                    self._astro_im.set_data(
                        np.array(self._whole, dtype=np.float32), **placement
                    )
                    self._front_end_has_pixels = True
                self._astro_im.set_color_limits(low, high)
                # The sharp part is sent again only if the front end
                # holds it with the cuts and stretch applied.
                self._update_detail(resend=self._detail_is_scaled)
            else:
                self._scaling = (low, high, stretch)
                self._front_end_has_pixels = False
                self._astro_im.set_data(
                    _scale_to_levels(self._whole, low, high, stretch),
                    **placement,
                )
                # Both forms _scale_to_levels sends run from 0 to 1 as the
                # front end reads them.
                self._astro_im.set_color_limits(0, 1)
                self._update_detail(resend=True)
            self._astro_im.set_color(self._colors(image_label))

    def _update_detail(self, resend=False):
        """
        Send the part of the image on view, if the screen can show it
        sharper than the picture of the whole image is.

        That picture is averaged down to what the viewer can show of the
        whole image, so it is coarse once the view is zoomed in. The part
        on view is then sent as well, as sharp as the screen can show at
        that zoom, and drawn over it. The coarse picture stays underneath,
        for the browser to show while the view is being moved.

        Parameters
        ----------
        resend : bool, optional
            If True, send the part on view even if the front end already
            holds it, because the cuts or stretch applied to it changed.
        """
        if self._data is None:
            return

        astro_im = self._astro_im
        scales = astro_im._scales
        part = part_on_view(
            np.shape(self._data),
            (scales["x"].min, scales["x"].max),
            (scales["y"].min, scales["y"].max),
            astro_im.viewer_size,
            self._pixel_density,
        )
        if part is None or part[-1] >= self._whole_block:
            # None of the image is on view, or the picture of the whole
            # image is already as sharp as the screen.
            astro_im.remove_detail()
            self._detail_part = None
            self._detail_pixels = None
            return

        x_start, x_stop, y_start, y_stop, block = part
        if part != self._detail_part:
            cutout = np.asarray(self._data)[y_start:y_stop, x_start:x_stop]
            if block > 1:
                self._detail_pixels = block_mean(cutout, block)
            else:
                self._detail_pixels = cutout
        elif not resend:
            return

        pixels = self._detail_pixels
        # The front end leaves a NaN pixel undrawn. The picture of the
        # whole image averages around NaNs, so it would show through one
        # as if the pixel had a value; it is hidden while there are any.
        has_nans = bool(np.isnan(pixels).any())
        if self._scaling is None:
            pixels = np.array(pixels, dtype=np.float32)
        else:
            pixels = _scale_to_levels(pixels, *self._scaling)
        astro_im.set_detail(pixels, x_start, y_start, block, alone=has_nans)
        self._detail_part = part
        self._detail_is_scaled = self._scaling is not None

    def _sharpen_when_view_settles(self):
        """
        Send the part of the image on view once a pan or zoom in the
        browser has stopped.

        Waiting takes the event loop that a Jupyter kernel runs, so
        nothing is sent while the kernel is busy. With no event loop the
        part on view is sent straight away.
        """
        if self._whole_block == 1:
            # The front end has every pixel.
            return
        try:
            loop = asyncio.get_running_loop()
        except RuntimeError:
            self._update_detail()
            return
        if self._sharpen_timer is not None:
            self._sharpen_timer.cancel()
        self._sharpen_timer = loop.call_later(
            SHARPEN_DELAY, self._update_detail
        )

    # ------------------------------------------------------------------
    # Rendering hooks
    #
    # The public API methods inherited from ImageViewerLogic are templates
    # that own all state handling and label resolution, then call these
    # hooks with already-resolved labels to push the stored state into the
    # bqplot figure. The _apply_* hooks are only called for the displayed
    # image.
    # ------------------------------------------------------------------
    @contextmanager
    def _batch_update(self):
        """
        Batch the front-end updates of a group of state changes.

        Overrides the no-op hook from
        `~astro_image_display_api.ImageViewerLogic`; ``load_image`` wraps
        its state changes and rendering-hook calls in this context.

        The front-end sync of the image mark, its color scale and the axis
        scales is held for the whole block, so each widget sends one state
        message, with the image mark flushing first -- see
        ``_AstroImage._hold_all_sync``. The ``_apply_*`` hooks called in the
        block do not each bring the display up to date; that is done once,
        at the end, while the sync is still held.
        """
        with self._astro_im._hold_all_sync():
            self._batching = True
            try:
                yield
            finally:
                self._batching = False
                # Only if something in the block changed what is drawn:
                # this is also used around changes to catalogs, which do
                # not, and bringing the display up to date can mean
                # sending the image.
                view_is_stale, self._view_is_stale = self._view_is_stale, False
                if self._display_is_stale:
                    self._display_is_stale = False
                    for image_label in self._displayed_image_labels:
                        self._update_display(image_label)
                elif view_is_stale:
                    self._update_detail()

    def _render_image(self, image_label):
        """
        Make the image stored under a label the one the widget displays.

        Overrides the no-op rendering hook from
        `~astro_image_display_api.ImageViewerLogic`. ``load_image`` calls it
        after storing the image data and settings; the ``_apply_*`` hooks
        are called afterwards to push the stored settings into the display.

        Parameters
        ----------
        image_label : str
            Resolved label of the image to display.
        """
        info = self._images[image_label]

        if info.colormap is None:
            # load_image carries the displayed image's cuts, stretch and
            # colormap forward to the new image, and any image that has been
            # displayed has a colormap (this very block guarantees it), so a
            # missing colormap means nothing was carried forward: this image
            # is the first to be displayed. Store the widget's defaults for
            # it so that the get_* methods report what is displayed.
            info.colormap = self._default_colormap
            info.cuts = self._default_cuts
            if self._default_stretch is not None:
                info.stretch = self._default_stretch

        data = info.data
        self._data = data.data if isinstance(data, NDData) else data
        self._wcs = info.wcs

        self._whole_block = whole_image_block(
            np.shape(self._data),
            self._astro_im.viewer_size,
            self._pixel_density,
        )
        # In the precision of the data, so that cuts and a stretch applied
        # here are applied exactly; it is cut to float32 only to be sent.
        if self._whole_block == 1:
            self._whole = np.asarray(self._data)
        else:
            self._whole = block_mean(self._data, self._whole_block)

        # The front end still holds the image shown before. The viewport
        # (zoom/pan) is left untouched; it is owned by the
        # ``_apply_viewport`` hook.
        self._front_end_has_pixels = False
        self._detail_part = None
        self._detail_pixels = None
        self._update_display(image_label)

    def _apply_cuts(self, image_label):
        """
        Push the cut levels stored for a label into the display.

        Overrides the no-op rendering hook from
        `~astro_image_display_api.ImageViewerLogic`; only called when the
        label is displayed. See ``_update_display`` for what is sent.

        Parameters
        ----------
        image_label : str
            Resolved label whose stored cuts to apply.
        """
        self._update_display(image_label)

    def _apply_stretch(self, image_label):
        """
        Push the stretch stored for a label into the display.

        Overrides the no-op rendering hook from
        `~astro_image_display_api.ImageViewerLogic`; only called when the
        label is displayed. See ``_update_display`` for what is sent.

        Parameters
        ----------
        image_label : str
            Resolved label whose stored stretch to apply.
        """
        self._update_display(image_label)

    def _apply_colormap(self, image_label):
        """
        Push the colormap stored for a label into the bqplot color scale.

        Overrides the no-op rendering hook from
        `~astro_image_display_api.ImageViewerLogic`; only called when the
        label is displayed. Only the colors are sent, never the image.

        Parameters
        ----------
        image_label : str
            Resolved label whose stored colormap to apply.
        """
        self._astro_im.set_color(self._colors(image_label))

    def _apply_viewport(self, image_label):
        """
        Push the viewport stored for a label into the bqplot scales.

        Overrides the no-op rendering hook from
        `~astro_image_display_api.ImageViewerLogic`; only called when the
        label is displayed.

        Parameters
        ----------
        image_label : str
            Resolved label whose stored viewport (center and field of view)
            to apply.
        """
        if self._viewport_change_source_is_gui:
            # The GUI itself (a pan or zoom in the browser) generated this
            # viewport change, so the front end already has the view. What
            # it may lack is a sharp picture of what the view now shows.
            self._viewport_change_source_is_gui = False
            self._sharpen_when_view_settles()
            return

        # Get the viewport in pixel coordinates; the API layer handles all
        # of the WCS stuff in the event the stored fov is in sky units.
        viewport = self.get_viewport(
            image_label=image_label, sky_or_pixel="pixel"
        )

        # Suppress the handling of the scale changes made below as if they
        # were a pan or zoom from the GUI.
        self._updating_viewport = True
        try:
            self._astro_im.center = viewport["center"]
            self._astro_im.set_size(viewport["fov"], direction="x")
        finally:
            self._updating_viewport = False

        if self._batching:
            self._view_is_stale = True
        else:
            self._update_detail()

    def _draw_catalog(self, catalog_label):
        """
        Draw (or redraw) a catalog's markers as a bqplot scatter mark.

        Overrides the no-op rendering hook from
        `~astro_image_display_api.ImageViewerLogic`; called by
        ``load_catalog`` and ``set_catalog_style``.

        Parameters
        ----------
        catalog_label : str
            Resolved label of the catalog to draw. Its markers are drawn
            under a mark id equal to the label, replacing any previous
            scatter mark for that catalog.
        """
        catalog = self.get_catalog(catalog_label=catalog_label)
        style = self.get_catalog_style(catalog_label=catalog_label)

        self._astro_im.plot_named_markers(
            catalog["x"],
            catalog["y"],
            catalog_label,
            color=style.get("color", "red"),
            # bqplot expects the size in pixels squared
            size=style.get("size", 5) ** 2,
            shape=style.get("shape", "circle"),
        )

    def _remove_catalog_marks(self, catalog_label):
        """
        Remove a catalog's scatter mark from the bqplot figure.

        Overrides the no-op rendering hook from
        `~astro_image_display_api.ImageViewerLogic`; ``remove_catalog``
        calls it once per removed catalog (after expanding ``"*"``).

        Parameters
        ----------
        catalog_label : str
            Resolved label of the catalog whose markers to remove.
        """
        self._astro_im.remove_named_markers(catalog_label)

    # Saving contents of the view and accessing the view
    def save(self, filename, overwrite=False, **kwargs):
        """
        Saving for this backend requires a running browser.
        """
        p = Path(filename)

        if p.suffix == ".png":
            self._astro_im.save_png(filename, overwrite=overwrite)
        elif p.suffix == ".svg":
            self._astro_im.save_svg(filename, overwrite=overwrite)
        else:
            raise ValueError(
                "Saving is not supported for that file type. Use .png or .svg"
            )

    @property
    def print_out(self):
        """
        Return an output widget for display in the notebook which
        captures any printed output produced by the viewer widget.

        Intended primarily for debugging.
        """
        return self._print_out
