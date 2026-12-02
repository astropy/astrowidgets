import astropy.visualization as apviz
import numpy as np
import pytest
from astro_image_display_api import ImageViewerInterface
from astro_image_display_api.api_test import ImageAPITest
from astropy.table import Table
from matplotlib.colors import to_rgb
from traitlets import TraitError

bqplot = pytest.importorskip(
    "bqplot", reason="Package required for test is not available."
)
from astrowidgets.bqplot import (
    ImageWidget,
    _scale_to_levels,
    _stretch_fits_in_colors,
    bqcolors,
)


def assert_displayed(widget, arr, cuts, stretch=None, colormap="Greys_r"):
    """
    Check what a widget has sent the front end to draw an image with.

    The front end draws a pixel in color number
    ``(value - min) / (max - min)`` of the color scale, so what is on the
    screen is fixed by the pixels, the limits and the colors it is sent.
    Which of the two ways the widget sends them depends on the stretch.

    Parameters
    ----------
    widget : `astrowidgets.bqplot.ImageWidget`
        The widget to check.
    arr : array-like
        The image that should be displayed.
    cuts : `astropy.visualization.BaseInterval`
        The cuts whose limits the color scale should run between.
    stretch : `astropy.visualization.BaseStretch`, optional
        The stretch that should be built into the colors.
    colormap : str, optional
        The colormap the colors should be from.
    """
    image_mark = widget._astro_im._image
    color_scale = image_mark.scales["image"]
    arr = np.asarray(arr)
    low, high = cuts.get_limits(arr)

    if stretch is None or _stretch_fits_in_colors(stretch):
        # The pixels as they are, the cuts as the limits of the color
        # scale and the stretch as the spacing of its colors.
        assert image_mark.image.dtype == np.float32
        np.testing.assert_array_equal(image_mark.image, arr)
        np.testing.assert_allclose(
            (color_scale.min, color_scale.max), (low, high)
        )
        assert color_scale.colors == bqcolors(colormap, stretch=stretch)
    else:
        # The pixels with the cuts and stretch applied, as the number of
        # the color each is drawn in, and evenly spaced colors.
        assert image_mark.image.dtype == np.uint8
        scaled = stretch(apviz.ManualInterval(low, high)(arr))
        np.testing.assert_array_equal(
            image_mark.image, np.minimum(np.floor(scaled * 256), 255)
        )
        assert (color_scale.min, color_scale.max) == (0, 1)
        assert color_scale.colors == bqcolors(colormap)


def screen_levels(widget):
    """
    Work out what the front end draws, as the fragment shader does.

    Parameters
    ----------
    widget : `astrowidgets.bqplot.ImageWidget`
        A widget showing an image in the ``gray`` colormap, whose
        brightness rises evenly from black to white. (``Greys_r``, the
        default, does not rise evenly.)

    Returns
    -------
    `numpy.ndarray`
        The brightness each pixel is drawn at, from 0 to 1.
    """
    image_mark = widget._astro_im._image
    color_scale = image_mark.scales["image"]
    pixels = np.asarray(image_mark.image)
    if pixels.dtype == np.uint8:
        # The GPU reads an 8 bit texture as a fraction of 255.
        pixels = pixels / 255
    # The GPU holds the pixels and the limits as 32 bit floats.
    pixels = pixels.astype(np.float32)
    low, high = np.float32(color_scale.min), np.float32(color_scale.max)
    with np.errstate(invalid="ignore", divide="ignore"):
        value = (pixels - low) / (high - low)
    # The colors are a texture 256 wide, read at the nearest texel and
    # clamped at its ends. A value that is not a number is not drawn.
    index = np.clip(np.floor(np.nan_to_num(value) * 256), 0, 255).astype(int)
    greys = np.array([to_rgb(color)[0] for color in color_scale.colors])
    return np.where(np.isnan(value), np.nan, greys[index])


def test_instance():
    image = ImageWidget()
    assert isinstance(image, ImageViewerInterface)


def test_mouse_click_does_not_raise_or_block_callbacks():
    # Regression test for #206: the built-in click handler referenced
    # attributes that no longer exist, so any click raised AttributeError
    # and, because ipywidgets runs on_msg callbacks in registration order
    # with no exception isolation, blocked user-registered callbacks.
    image = ImageWidget()

    # A click before any image is loaded should be a no-op.
    image._mouse_click({"domain": {"x": 3, "y": 3}})

    image.load_image(np.zeros((10, 10)))

    calls = []

    def user_callback(interaction, event_data, buffers):
        calls.append(event_data)

    image._astro_im.interaction.on_msg(user_callback)

    # Simulate the comm message a real mouse click produces; this invokes
    # all registered on_msg callbacks in order, built-in handler first.
    click_event = {"event": "click", "domain": {"x": 3, "y": 3}}
    image._astro_im.interaction._handle_custom_msg(click_event, [])

    assert calls == [click_event]


@pytest.mark.parametrize(
    "shape", ["circle", "square", "crosshair", "plus", "diamond"]
)
def test_catalog_markers_use_scatter_shape_size_and_arrays(shape):
    image = ImageWidget()

    image.load_catalog(
        Table({"x": [1.0], "y": [2.0]}),
        catalog_label="test",
        catalog_style={"color": "red", "shape": shape, "size": 6},
    )
    marker = image._astro_im._scatter_marks["test"]
    assert type(marker) is bqplot.Scatter
    assert marker.default_size == 36
    np.testing.assert_array_equal(marker.x, [1.0])
    np.testing.assert_array_equal(marker.y, [2.0])

    image.set_catalog_style(catalog_label="test", size=7, shape=shape)

    marker = image._astro_im._scatter_marks["test"]
    assert type(marker) is bqplot.Scatter
    assert marker.default_size == 49
    assert marker.marker == shape


def test_catalog_marks_use_resolved_label():
    # Regression test for #213: set_catalog_style and remove_catalog used
    # the caller's (unresolved) catalog_label as the bqplot mark id, so an
    # unlabeled set_catalog_style call plotted an orphan second scatter
    # under the id "None" and an unlabeled remove_catalog raised. The
    # resolved label must always be the mark id.
    image = ImageWidget()
    image.load_catalog(Table({"x": [1.0], "y": [2.0]}), catalog_label="test")
    assert list(image._astro_im._scatter_marks) == ["test"]

    image.set_catalog_style(size=7)
    assert list(image._astro_im._scatter_marks) == ["test"]
    assert image._astro_im._scatter_marks["test"].default_size == 49

    image.remove_catalog()
    assert image._astro_im._scatter_marks == {}


def test_catalog_default_label_targets_marks():
    # A catalog loaded without a label goes under the shared default
    # label; styling or removing it by that label must target its marks.
    image = ImageWidget()
    image.load_catalog(Table({"x": [1.0], "y": [2.0]}))

    label = image.catalog_labels[0]
    assert list(image._astro_im._scatter_marks) == [label]

    image.set_catalog_style(catalog_label=label, size=7)
    assert list(image._astro_im._scatter_marks) == [label]
    assert image._astro_im._scatter_marks[label].default_size == 49

    image.remove_catalog(catalog_label=label)
    assert image._astro_im._scatter_marks == {}


class TestBQplotWidget(ImageAPITest):
    image_widget_class = ImageWidget
    cursor_error_classes = (ValueError, TraitError)

    @pytest.mark.skip(
        reason="Saving is done in javascript and requires a running browser."
    )
    def test_save(self, tmp_path):
        pass

    @pytest.mark.skip(
        reason="Saving is done in javascript and requires a running browser."
    )
    def test_save_overwrite(self, tmp_path):
        pass

    def test_initial_display_uses_stored_cuts(self):
        # A high-dynamic-range image: narrow uint16 background plus a single
        # saturated pixel. Scaling to the full data range would render the
        # background essentially black, so the initial display must use the
        # stored cuts (a percentile interval), not min/max.
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        arr[25, 30] = 65535

        self.image.load_image(arr)

        assert_displayed(self.image, arr, self.image.get_cuts())
        # The background is spread over the colors, not crushed into the
        # first few of them by the saturated pixel.
        self.image.set_colormap("gray")
        assert np.median(screen_levels(self.image)) > 0.2

    def test_default_cuts_are_30_96_percentile(self):
        # When no cuts are stored or passed, the widget's fallback should
        # be the 30-96 percentile interval, which cuts out the sky
        # background and clips only the brightest pixels.
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        arr[25, 30] = 65535

        self.image.load_image(arr)
        assert_displayed(
            self.image, arr, apviz.AsymmetricPercentileInterval(30, 96)
        )

    def test_default_colormap_is_greys_r(self, data):
        # With no colormap explicitly set, the display should use Greys_r
        # (low = black, high = white), the usual astronomical convention,
        # both before and after an image is loaded. Settings are stored per
        # image, so get_colormap can only report it once an image is loaded.
        greys_r = bqcolors("Greys_r")
        assert self.image._astro_im._image.scales["image"].colors == greys_r

        self.image.load_image(data)
        assert self.image.get_colormap() == "Greys_r"
        assert self.image._astro_im._image.scales["image"].colors == greys_r

    def test_load_image_new_label_gets_default_settings(self):
        # Loading an image under a new label should display it with the
        # widget's default cuts, stretch and colormap -- not settings
        # carried forward from the previously displayed image -- and the
        # previous label keeps its own settings untouched.
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        arr[25, 30] = 65535

        self.image.load_image(arr, image_label="first")
        cuts = apviz.AsymmetricPercentileInterval(5, 90)
        stretch = apviz.LogStretch()
        self.image.set_cuts(cuts, image_label="first")
        self.image.set_stretch(stretch, image_label="first")
        self.image.set_colormap("viridis", image_label="first")

        self.image.load_image(arr, image_label="second")

        second_cuts = self.image.get_cuts(image_label="second")
        assert isinstance(second_cuts, apviz.AsymmetricPercentileInterval)
        assert second_cuts.lower_percentile == 30
        assert second_cuts.upper_percentile == 96
        assert isinstance(
            self.image.get_stretch(image_label="second"), apviz.LinearStretch
        )
        assert self.image.get_colormap(image_label="second") == "Greys_r"
        assert self.image._astro_im._image.scales["image"].colors == bqcolors(
            "Greys_r"
        )

        assert_displayed(
            self.image, arr, second_cuts, stretch=apviz.LinearStretch()
        )

        # The first label's settings are untouched.
        assert self.image.get_cuts(image_label="first") is cuts
        assert self.image.get_stretch(image_label="first") is stretch
        assert self.image.get_colormap(image_label="first") == "viridis"

    def test_reload_existing_label_keeps_its_settings(self):
        # Loading new data under an existing image label keeps the settings
        # already stored for that label -- not the settings of the image it
        # replaces on the display -- and redisplays with them.
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        arr[25, 30] = 65535

        first_cuts = apviz.AsymmetricPercentileInterval(5, 90)
        first_stretch = apviz.LogStretch()
        self.image.load_image(arr, image_label="first")
        self.image.set_cuts(first_cuts, image_label="first")
        self.image.set_stretch(first_stretch, image_label="first")
        self.image.set_colormap("viridis", image_label="first")

        self.image.load_image(arr, image_label="second")
        self.image.set_cuts(
            apviz.ManualInterval(1100, 1300), image_label="second"
        )
        self.image.set_stretch(apviz.SqrtStretch(), image_label="second")
        self.image.set_colormap("plasma", image_label="second")

        new_arr = arr + 10
        self.image.load_image(new_arr, image_label="first")

        assert self.image.get_cuts(image_label="first") is first_cuts
        assert self.image.get_stretch(image_label="first") is first_stretch
        assert self.image.get_colormap(image_label="first") == "viridis"
        assert_displayed(
            self.image,
            new_arr,
            first_cuts,
            stretch=first_stretch,
            colormap="viridis",
        )

    def test_load_image_keeps_settings_without_labels(self):
        # The carry-forward of cuts, stretch and colormap must work in the
        # common interactive case where no image_label is ever passed, so
        # every load targets the shared default label. Loading a second
        # image must display it with the settings currently in effect, not
        # fall back to the widget defaults.
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        arr[25, 30] = 65535

        self.image.load_image(arr)
        cuts = apviz.AsymmetricPercentileInterval(5, 90)
        stretch = apviz.LogStretch()
        self.image.set_cuts(cuts)
        self.image.set_stretch(stretch)
        self.image.set_colormap("viridis")

        # A differently shaped second image, still with no label.
        arr2 = rng.integers(1100, 1300, size=(40, 30)).astype(np.uint16)
        arr2[10, 15] = 65535
        self.image.load_image(arr2)

        # The second load replaced the first under the shared default
        # label, keeping the settings attached to that label.
        displayed_label = self.image._displayed_image_labels[0]
        assert self.image.get_cuts(image_label=displayed_label) is cuts
        assert self.image.get_stretch(image_label=displayed_label) is stretch
        assert (
            self.image.get_colormap(image_label=displayed_label) == "viridis"
        )
        assert_displayed(
            self.image, arr2, cuts, stretch=stretch, colormap="viridis"
        )

    def test_load_image_without_label_targets_default_label(self):
        # An unlabeled load resolves to the shared default label, so it
        # never silently replaces an explicitly labeled image: the labeled
        # image keeps its data and settings, while the new image takes
        # over the display with the widget's default settings. Repeated
        # unlabeled loads, though, replace each other under that one
        # default label.
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        arr[25, 30] = 65535

        labeled_cuts = apviz.ManualInterval(1100, 1300)
        self.image.load_image(arr, image_label="labeled")
        self.image.set_cuts(labeled_cuts, image_label="labeled")

        self.image.load_image(arr + 2)

        # The labeled image is untouched...
        np.testing.assert_array_equal(
            np.asarray(self.image.get_image(image_label="labeled")), arr
        )
        assert self.image.get_cuts(image_label="labeled") is labeled_cuts

        # ...and the new image is displayed, under the default label, with
        # the widget's default cuts rather than the labeled image's.
        new_label = self.image._displayed_image_labels[0]
        assert new_label != "labeled"
        np.testing.assert_array_equal(
            np.asarray(self.image.get_image(image_label=new_label)), arr + 2
        )
        new_cuts = self.image.get_cuts(image_label=new_label)
        assert new_cuts is not labeled_cuts
        assert isinstance(new_cuts, apviz.AsymmetricPercentileInterval)
        assert new_cuts.lower_percentile == 30
        assert new_cuts.upper_percentile == 96

        # A further unlabeled load replaces the previous unlabeled image
        # in place: same label, new data, no third image.
        self.image.load_image(arr + 5)
        assert self.image._displayed_image_labels[0] == new_label
        np.testing.assert_array_equal(
            np.asarray(self.image.get_image(image_label=new_label)), arr + 5
        )
        assert sorted(self.image.image_labels) == sorted(
            ("labeled", new_label)
        )

    def test_first_load_stores_widget_default_cuts(self):
        # With nothing loaded yet there are no current settings to carry
        # forward, so the first image should be displayed with the widget's
        # default cuts, and those cuts should be stored so that get_cuts
        # reports what is displayed.
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        arr[25, 30] = 65535

        self.image.load_image(arr)

        cuts = self.image.get_cuts()
        assert isinstance(cuts, apviz.AsymmetricPercentileInterval)
        assert cuts.lower_percentile == 30
        assert cuts.upper_percentile == 96

        assert_displayed(self.image, arr, cuts)

    def test_set_stretch_keeps_stored_cuts(self):
        # Changing the stretch must leave the display using the cuts stored
        # for the image, not fall back to the widget's default cuts.
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        arr[25, 30] = 65535

        self.image.load_image(arr)
        # Cuts that differ from the widget default, so that a refresh
        # falling back to the default cuts gives different color limits.
        cuts = apviz.AsymmetricPercentileInterval(5, 90)
        self.image.set_cuts(cuts)
        stretch = apviz.LogStretch()
        self.image.set_stretch(stretch)

        assert_displayed(self.image, arr, cuts, stretch=stretch)

    def test_set_cuts_keeps_stored_stretch(self):
        # Changing the cuts must leave the display using the stretch stored
        # for the image, not fall back to the widget's default stretch.
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        arr[25, 30] = 65535

        self.image.load_image(arr)
        stretch = apviz.LogStretch()
        self.image.set_stretch(stretch)
        cuts = apviz.AsymmetricPercentileInterval(5, 90)
        self.image.set_cuts(cuts)

        assert_displayed(self.image, arr, cuts, stretch=stretch)

    def test_load_image_batches_frontend_updates(self, data, mocker):
        # Every traitlet assignment is normally synced to the browser as
        # its own message, each triggering a redraw, so loading an image
        # produced a series of visible intermediate states (flicker).
        # Loading should batch the updates so the image mark and each
        # scale send at most one state message.
        self.image.load_image(data, image_label="first")

        astro_im = self.image._astro_im
        image_mark = astro_im._image
        scale_x = astro_im._scales["x"]
        scale_y = astro_im._scales["y"]

        # Use a different shape so the image extent and scales all change.
        arr = np.arange(30 * 40, dtype=float).reshape(30, 40)

        spy_image = mocker.spy(image_mark, "send_state")
        spy_x = mocker.spy(scale_x, "send_state")
        spy_y = mocker.spy(scale_y, "send_state")

        self.image.load_image(arr, image_label="second")

        assert spy_image.call_count <= 1
        assert spy_x.call_count <= 1
        assert spy_y.call_count <= 1

        # Batching must not change the end state: the new label is displayed
        # with the widget's default cuts.
        cuts = self.image.get_cuts(image_label="second")
        assert isinstance(cuts, apviz.AsymmetricPercentileInterval)
        assert_displayed(self.image, arr, cuts)
        np.testing.assert_allclose(image_mark.x, [-0.5, arr.shape[1] - 0.5])
        np.testing.assert_allclose(image_mark.y, [-0.5, arr.shape[0] - 0.5])

    def test_load_image_flushes_image_before_scales(self, data, mocker):
        # The image mark and the two scales are separate widgets, each
        # syncing its own state message that the front end redraws on.
        # If a scale syncs before the image mark, the front end briefly
        # draws the OLD image against the NEW scales (a visible refit).
        # The new image data must reach the front end first.
        self.image.load_image(data, image_label="first")

        astro_im = self.image._astro_im
        image_mark = astro_im._image
        scale_x = astro_im._scales["x"]
        scale_y = astro_im._scales["y"]

        # A different shape so the image extent and both scales change.
        arr = np.arange(30 * 40, dtype=float).reshape(30, 40)

        order = []

        def record(name, widget):
            real = widget.send_state

            def wrapper(*args, **kwargs):
                order.append(name)
                return real(*args, **kwargs)

            mocker.patch.object(widget, "send_state", side_effect=wrapper)

        record("image", image_mark)
        record("scale_x", scale_x)
        record("scale_y", scale_y)

        self.image.load_image(arr, image_label="second")

        assert "image" in order
        assert order.index("image") < order.index("scale_x")
        assert order.index("image") < order.index("scale_y")

    @pytest.mark.parametrize(
        "change",
        [
            lambda image: image.set_cuts((1150, 1250)),
            lambda image: image.set_cuts(
                apviz.AsymmetricPercentileInterval(5, 90)
            ),
            lambda image: image.set_stretch(apviz.AsinhStretch()),
            lambda image: image.set_colormap("viridis"),
            lambda image: image.remove_catalog(catalog_label="*"),
        ],
        ids=[
            "manual cuts",
            "percentile cuts",
            "stretch",
            "colormap",
            "remove catalogs",
        ],
    )
    def test_changing_the_display_does_not_resend_the_image(self, change):
        """
        The pixels go to the front end when an image is loaded and at no
        other time. Sending them again for each change of cuts or stretch
        is tens of megabytes a time for a camera frame, which makes a
        slider unusable over a network.
        """
        rng = np.random.default_rng(seed=42)
        arr = rng.integers(1100, 1300, size=(50, 60)).astype(np.uint16)
        self.image.load_image(arr)
        self.image.load_catalog(Table({"x": [1.0], "y": [2.0]}))

        image_mark = self.image._astro_im._image
        sent_before = image_mark.image
        sends = []
        image_mark.observe(sends.append, names="image")

        change(self.image)

        assert sends == []
        assert image_mark.image is sent_before

    @pytest.mark.parametrize(
        "stretch",
        [
            apviz.LinearStretch(),
            apviz.AsinhStretch(),
            apviz.SqrtStretch(),
            apviz.LogStretch(),
        ],
        ids=["linear", "asinh", "sqrt", "log"],
    )
    def test_screen_matches_astropy_scaling(self, stretch):
        """
        What the front end draws, from the pixels, the color limits and
        the colors it is sent, is what astropy's interval and stretch make
        of the image, to within the step between neighboring colors.
        """
        rng = np.random.default_rng(seed=42)
        arr = rng.uniform(1100, 1300, size=(50, 60)).astype(np.float32)
        cuts = apviz.ManualInterval(1120, 1280)

        self.image.load_image(arr)
        self.image.set_cuts(cuts)
        self.image.set_stretch(stretch)
        self.image.set_colormap("gray")

        scaled = cuts(arr)
        expected = stretch(scaled)
        if _stretch_fits_in_colors(stretch):
            # A pixel is drawn in the color of the texel it falls in, so
            # it can be off by as much as the stretch changes across that
            # texel.
            texel = 1 / 255
            tolerance = (
                stretch(np.clip(scaled + texel, 0, 1))
                - stretch(np.clip(scaled - texel, 0, 1))
                # The colors themselves are 8 bit.
                + 1 / 255
            )
        else:
            # The stretch is applied to the pixels themselves, so only
            # the rounding to one of 256 colors is left.
            tolerance = 1 / 255
        assert np.all(
            np.abs(screen_levels(self.image) - expected) <= tolerance
        )

    @pytest.mark.parametrize(
        "dtype", [np.uint8, np.uint16, np.int32, np.float32, np.float64]
    )
    def test_image_is_sent_as_float32(self, dtype):
        """
        The front end draws only float32 by value: it reads uint8 as a
        fraction of 255 and refuses the other integer types, so every
        image has to be sent as float32, with its values unchanged.
        """
        arr = np.arange(30 * 40).reshape(30, 40).astype(dtype)

        self.image.load_image(arr)

        sent = self.image._astro_im._image.image
        assert sent.dtype == np.float32
        np.testing.assert_array_equal(sent, arr)

    def test_steep_stretch_is_applied_to_the_pixels(self):
        """
        A log stretch is too steep at the faint end to be built into 256
        colors: everything in the faintest 1/256 of the cuts would be one
        shade, where the stretch spreads it over a quarter of the way from
        black to white. So the cuts and stretch are applied to the pixels,
        which are sent again, as 8 bit, when either changes, and at no
        other time.
        """
        rng = np.random.default_rng(seed=42)
        arr = rng.uniform(1100, 1300, size=(50, 60)).astype(np.float32)
        stretch = apviz.LogStretch()
        self.image.load_image(arr)
        image_mark = self.image._astro_im._image
        sends = []
        image_mark.observe(sends.append, names="image")

        self.image.set_stretch(stretch)

        assert len(sends) == 1
        assert image_mark.image.dtype == np.uint8
        assert_displayed(self.image, arr, self.image.get_cuts(), stretch)

        cuts = apviz.ManualInterval(1150, 1250)
        self.image.set_cuts(cuts)

        assert len(sends) == 2
        assert_displayed(self.image, arr, cuts, stretch)

        # A colormap is only a list of colors, and catalogs are drawn
        # apart from the image: neither scales or sends it again.
        sent_before = image_mark.image
        self.image.set_colormap("viridis")
        self.image.load_catalog(Table({"x": [1.0], "y": [2.0]}))
        self.image.remove_catalog(catalog_label="*")

        assert image_mark.image is sent_before
        assert_displayed(self.image, arr, cuts, stretch, colormap="viridis")

        # The front end holds scaled pixels, so going back to a stretch
        # that is built into the colors sends the pixels as they are.
        self.image.set_stretch(apviz.LinearStretch())

        assert len(sends) == 3
        assert_displayed(self.image, arr, cuts, colormap="viridis")

    def test_reloading_an_array_edited_in_place_sends_it(self):
        """
        The pixels are sent when an image is loaded and at no other time,
        so loading is how edited data gets to the screen, including data
        edited in the very array that was loaded before.
        """
        arr = np.arange(30 * 40, dtype=np.float32).reshape(30, 40)
        self.image.load_image(arr)
        image_mark = self.image._astro_im._image
        sends = []
        image_mark.observe(sends.append, names="image")

        arr += 5000
        self.image.load_image(arr)

        assert len(sends) == 1
        np.testing.assert_array_equal(image_mark.image, arr)

    def test_reversed_cuts_invert_the_image(self):
        """
        Cuts with the high level first draw a negative, as astropy's
        interval does with them.
        """
        rng = np.random.default_rng(seed=42)
        arr = rng.uniform(1100, 1300, size=(50, 60)).astype(np.float32)
        self.image.load_image(arr)
        self.image.set_colormap("gray")

        self.image.set_cuts((1300, 1100))

        expected = apviz.ManualInterval(1300, 1100)(arr)
        # Only the rounding to one of 256 colors is left.
        assert np.all(np.abs(screen_levels(self.image) - expected) <= 1 / 255)

    def test_cuts_too_close_for_32_bit_floats_are_still_drawn(self):
        """
        The front end holds pixels and limits as 32 bit floats, which
        cannot tell apart values a few counts from each other on top of a
        large offset. Each of the ten values here still gets its own shade.
        """
        row = 2**25 + np.arange(10, dtype=np.int32)
        arr = np.tile(row, (4, 1))
        self.image.load_image(arr)
        self.image.set_colormap("gray")

        self.image.set_cuts((2**25, 2**25 + 9))

        assert len(np.unique(screen_levels(self.image)[0])) == 10

    def test_single_valued_image_gets_usable_color_limits(self):
        """
        The front end divides by the difference of the color limits, so
        an image that is one value everywhere must not make them equal.
        It is drawn in the first color, as astropy's intervals scale it
        to zero.
        """
        self.image.load_image(np.full((20, 30), 7.0))
        self.image.set_colormap("gray")

        color_scale = self.image._astro_im._image.scales["image"]
        assert color_scale.max > color_scale.min
        np.testing.assert_array_equal(screen_levels(self.image), 0)

    def test_cuts_that_are_not_numbers_give_finite_color_limits(self, data):
        """
        The color limits are sent to the front end as JSON, which has no
        NaN, so cuts that come out as NaN must not be sent as they are.
        """
        self.image.load_image(data)

        self.image.set_cuts(apviz.ManualInterval(np.nan, np.nan))

        color_scale = self.image._astro_im._image.scales["image"]
        assert (color_scale.min, color_scale.max) == (0, 1)

    def test_infinite_cut_is_drawn_as_astropy_scales_it(self):
        """
        With an infinite high cut astropy scales every pixel to zero, so
        the whole image is drawn in the first color.
        """
        rng = np.random.default_rng(seed=42)
        self.image.load_image(rng.uniform(0, 1, size=(20, 30)))
        self.image.set_colormap("gray")

        self.image.set_cuts(apviz.ManualInterval(0, np.inf))

        np.testing.assert_array_equal(screen_levels(self.image), 0)

    def test_get_viewport_reflects_interactive_pan(self, data):
        # Panning in the browser shifts the bqplot scales directly. Simulate
        # that here and check that get_viewport reports the new center.
        self.image.load_image(data)
        self.image.set_viewport(center=(75, 50), fov=100)

        scales = self.image._astro_im._scales

        # Horizontal pan: shift the x scale. Set min before max so that the
        # center is already correct when the 'max' observer fires.
        dx = 20
        scales["x"].min += dx
        scales["x"].max += dx

        vp = self.image.get_viewport(sky_or_pixel="pixel")
        assert vp["center"][0] == pytest.approx(75 + dx)
        assert vp["center"][1] == pytest.approx(50)

        # Vertical pan: shift the y scale.
        dy = -15
        scales["y"].min += dy
        scales["y"].max += dy

        vp = self.image.get_viewport(sky_or_pixel="pixel")
        assert vp["center"][0] == pytest.approx(75 + dx)
        assert vp["center"][1] == pytest.approx(50 + dy)


@pytest.mark.parametrize(
    "stretch", [apviz.SqrtStretch(), apviz.LogStretch(), apviz.AsinhStretch()]
)
def test_bqcolors_builds_in_a_stretch(stretch):
    """
    With a stretch, color number i of 256 is the color the colormap has at
    the stretch of i / 255: the stretch is applied to how far a pixel is
    between the color limits, which is what the front end looks a color
    up by.
    """
    levels = np.linspace(0, 1, 256)
    greys = [to_rgb(color)[0] for color in bqcolors("gray", stretch=stretch)]

    # The gray colormap rises evenly from black to white, and the colors
    # are 8 bit.
    np.testing.assert_allclose(greys, stretch(levels), atol=1 / 255)
    assert greys[0] == 0
    assert greys[-1] == 1


@pytest.mark.parametrize(
    "stretch, fits",
    [
        (apviz.LinearStretch(), True),
        (apviz.AsinhStretch(), True),
        (apviz.LogStretch(a=10), True),
        # Either side of the limit: steps of 0.048 and 0.063.
        (apviz.PowerStretch(0.55), True),
        (apviz.SqrtStretch(), False),
        (apviz.LogStretch(), False),
        (apviz.PowerStretch(0.2), False),
    ],
)
def test_stretch_fits_in_colors(stretch, fits):
    """
    Gentle stretches can be built into 256 colors; one that is steep
    somewhere, like the square root or the default log stretch near
    black, cannot be without showing bands.
    """
    assert _stretch_fits_in_colors(stretch) is fits


def test_scale_to_levels_keeps_nans():
    """
    The front end leaves NaN pixels undrawn, and 8 bit integers cannot
    hold a NaN, so an image with any is scaled to float32 instead, which
    the front end draws the same way.
    """
    arr = np.linspace(1000, 1400, 10 * 4, dtype=np.float32).reshape(10, 4)
    arr[5, 2] = np.nan
    stretch = apviz.LogStretch()

    levels = _scale_to_levels(arr, 1000, 1400, stretch)

    assert levels.dtype == np.float32
    assert np.isnan(levels[5, 2])
    np.testing.assert_allclose(
        levels, stretch(apviz.ManualInterval(1000, 1400)(arr))
    )


# ----------------------------------------------------------------------
# Sending an image at the resolution the screen needs
#
# A viewer 50 screen pixels across is used with a 400 x 400 image, so that
# one screen pixel covers a block of 8 x 8 image pixels when the whole
# image is on view.
# ----------------------------------------------------------------------
VIEWER_WIDTH = 50
WHOLE_IMAGE_BLOCK = 8


def camera_frame(shape=(400, 400)):
    """
    Make an image several times bigger than the viewer the tests use.
    """
    rng = np.random.default_rng(seed=42)
    return rng.uniform(1100, 1300, size=shape).astype(np.float32)


def averaged(arr, block):
    """
    Average an image over squares of block x block pixels, one square at
    a time, leaving out what is left over at the top and right edges.
    """
    n_y, n_x = (size // block for size in arr.shape)
    return np.array(
        [
            [
                arr[
                    row * block : (row + 1) * block,
                    column * block : (column + 1) * block,
                ].mean(dtype=np.float64)
                for column in range(n_x)
            ]
            for row in range(n_y)
        ]
    )


def pixels_covered(mark):
    """
    Work out which pixels of the image a mark's picture is drawn over.

    Returns
    -------
    x_start, x_stop, y_start, y_stop, block : int
        The picture is drawn over ``image[y_start:y_stop, x_start:x_stop]``
        and each of its pixels over ``block`` x ``block`` of those.
    """
    n_y, n_x = mark.image.shape
    # A pixel is drawn from half a pixel below its index to half above.
    x_start, x_stop = (round(float(edge) + 0.5) for edge in mark.x)
    y_start, y_stop = (round(float(edge) + 0.5) for edge in mark.y)
    block = (x_stop - x_start) // n_x
    assert (x_stop - x_start) == n_x * block
    assert (y_stop - y_start) == n_y * block
    return x_start, x_stop, y_start, y_stop, block


def watch_image_sends(mark):
    """
    Keep a record of the pictures a mark sends to the front end.

    Returns
    -------
    list
        A list that gains an entry each time the mark is given a picture,
        which is when it sends one.
    """
    sends = []
    mark.observe(sends.append, names="image")
    return sends


def zoomed_viewer(arr=None, center=(117, 203), fov=40, **kwargs):
    """
    Make a small viewer showing a big image, zoomed in.

    With the default field of view a screen pixel covers less than one
    image pixel, so the part on view is wanted as it is.
    """
    if arr is None:
        arr = camera_frame()
    image = ImageWidget(display_width=VIEWER_WIDTH, **kwargs)
    image.load_image(arr)
    image.set_viewport(center=center, fov=fov)
    return image, arr


@pytest.mark.parametrize("dtype", [np.uint16, np.float32, np.float64])
def test_block_mean_averages_squares_of_pixels(dtype):
    """
    Each pixel of the smaller image is the mean of a square of pixels of
    the image, including in an image with more rows than are averaged at
    a time.
    """
    import astrowidgets.bqplot as bq

    arr = camera_frame((1200, 36)).astype(dtype)

    small = bq.block_mean(arr, 4)

    assert small.dtype == np.float64
    assert small.shape == (300, 9)
    np.testing.assert_allclose(small, averaged(arr, 4), rtol=1e-6)


def test_block_mean_leaves_out_part_blocks():
    """
    Pixels at the top and right that do not fill a block are left out:
    averaged in, they would be drawn as a full block, past the edge of
    the image.
    """
    import astrowidgets.bqplot as bq

    arr = camera_frame((43, 37))

    small = bq.block_mean(arr, 8)

    assert small.shape == (5, 4)
    np.testing.assert_allclose(small, averaged(arr, 8), rtol=1e-6)


def test_block_mean_leaves_out_nans():
    """
    A missing pixel does not blank the whole block it is in: the block is
    the mean of the pixels that are there, and is missing only if all of
    them are.
    """
    import astrowidgets.bqplot as bq

    arr = np.ones((8, 8), dtype=np.float32)
    arr[0, 0] = np.nan
    arr[0, 1] = 5
    arr[4:, 4:] = np.nan

    small = bq.block_mean(arr, 4)

    assert small[0, 0] == pytest.approx((14 + 5) / 15)
    assert small[0, 1] == 1
    assert small[1, 0] == 1
    assert np.isnan(small[1, 1])


def test_big_image_is_sent_at_screen_resolution():
    """
    A camera frame is 67 MB and takes many seconds to reach a browser
    over a network, where the viewer has room to draw a few hundred
    pixels across. Only that many are sent: the mean of each block of
    pixels that lands on one screen pixel.
    """
    arr = camera_frame()
    image = ImageWidget(display_width=VIEWER_WIDTH)

    image.load_image(arr)

    whole = image._astro_im._image
    assert whole.image.dtype == np.float32
    assert whole.image.shape == (VIEWER_WIDTH, VIEWER_WIDTH)
    np.testing.assert_allclose(
        whole.image, averaged(arr, WHOLE_IMAGE_BLOCK), rtol=1e-6
    )
    # It is drawn over the whole image, so pixel coordinates, and with
    # them markers and the cursor, are as they were.
    np.testing.assert_allclose(whole.x, [-0.5, 399.5])
    np.testing.assert_allclose(whole.y, [-0.5, 399.5])
    scales = image._astro_im._scales
    assert (scales["x"].min, scales["x"].max) == (-0.5, 399.5)
    assert (scales["y"].min, scales["y"].max) == (-0.5, 399.5)
    # The cuts are those of the image, not of the averages.
    color_scale = whole.scales["image"]
    np.testing.assert_allclose(
        (color_scale.min, color_scale.max), image.get_cuts().get_limits(arr)
    )
    # Nothing sharper is needed while the whole image is on view.
    assert not image._astro_im._detail.visible
    # The viewer still has every pixel.
    assert image.get_image() is arr


def test_pixel_density_sets_how_many_pixels_are_sent():
    """
    A high-density screen draws two device pixels to each pixel the viewer
    is sized in. Python cannot ask, so it is an argument.
    """
    arr = camera_frame()
    image = ImageWidget(display_width=VIEWER_WIDTH, pixel_density=2)

    image.load_image(arr)

    whole = image._astro_im._image
    assert whole.image.shape == (2 * VIEWER_WIDTH, 2 * VIEWER_WIDTH)
    np.testing.assert_allclose(whole.image, averaged(arr, 4), rtol=1e-6)


def test_image_that_is_not_whole_blocks_is_not_drawn_past_its_edge():
    arr = camera_frame((403, 405))
    image = ImageWidget(display_width=VIEWER_WIDTH)

    image.load_image(arr)

    whole = image._astro_im._image
    assert pixels_covered(whole) == (0, 400, 0, 400, WHOLE_IMAGE_BLOCK)
    np.testing.assert_allclose(
        whole.image, averaged(arr, WHOLE_IMAGE_BLOCK), rtol=1e-6
    )
    # The view still fits the image itself.
    assert image.get_viewport(sky_or_pixel="pixel")["fov"] == 405


def test_averaged_image_lines_up_with_the_pixels():
    """
    A star must be drawn where its marker is: the one bright pixel of an
    image is in the block that is drawn over its coordinates.
    """
    arr = np.zeros((400, 400), dtype=np.float32)
    arr[203, 117] = 6400
    image = ImageWidget(display_width=VIEWER_WIDTH)

    image.load_image(arr)
    # The default cuts are both zero for this image, and cuts that are
    # equal are applied to the pixels before they are sent.
    image.set_cuts((0, 6400))

    whole = image._astro_im._image
    row, column = np.argwhere(whole.image > 0)[0]
    assert whole.image[row, column] == 100
    x_start, _, y_start, _, block = pixels_covered(whole)
    assert x_start + column * block <= 117 < x_start + (column + 1) * block
    assert y_start + row * block <= 203 < y_start + (row + 1) * block


def test_zooming_in_sends_the_part_on_view_as_it_is():
    """
    Zoomed in until a screen pixel covers no more than an image pixel,
    the part of the image on view is sent pixel for pixel, and drawn over
    the coarse picture of the whole image, which stays as it is.
    """
    arr = camera_frame()
    arr[203, 117] = 5000
    image = ImageWidget(display_width=VIEWER_WIDTH)
    image.load_image(arr)
    whole = image._astro_im._image
    whole_before = whole.image

    image.set_viewport(center=(117, 203), fov=40)

    detail = image._astro_im._detail
    assert detail.visible
    assert detail.image.dtype == np.float32
    x_start, x_stop, y_start, y_stop, block = pixels_covered(detail)
    assert block == 1
    np.testing.assert_array_equal(
        detail.image, arr[y_start:y_stop, x_start:x_stop]
    )
    # All of the view, and no more than the pixels at its edges.
    assert (x_start, x_stop) == (97, 138)
    assert (y_start, y_stop) == (183, 224)
    # The bright pixel is drawn centered on its own coordinates.
    assert detail.image[203 - y_start, 117 - x_start] == 5000
    # The picture of the whole image is not sent again, and is drawn
    # underneath, with the markers on top of both.
    assert whole.image is whole_before
    image.load_catalog(Table({"x": [117.0], "y": [203.0]}))
    marks = image._astro_im._figure.marks
    assert marks[0] is whole
    assert marks[1] is detail
    assert isinstance(marks[2], bqplot.Scatter)


def test_part_way_in_sends_the_part_on_view_in_smaller_blocks():
    """
    At a zoom where a screen pixel still covers several image pixels the
    part on view is averaged over blocks of that many, lined up with the
    pixels as the whole image is.
    """
    arr = camera_frame()
    image = ImageWidget(display_width=VIEWER_WIDTH)
    image.load_image(arr)

    # 200 image pixels across 50 screen pixels: blocks of 4.
    image.set_viewport(center=(151, 203), fov=200)

    detail = image._astro_im._detail
    assert detail.visible
    x_start, x_stop, y_start, y_stop, block = pixels_covered(detail)
    assert block == 4
    assert x_start <= 51 and x_stop >= 251
    assert y_start <= 103 and y_stop >= 303
    assert (x_start % 4, x_stop % 4, y_start % 4, y_stop % 4) == (0, 0, 0, 0)
    np.testing.assert_allclose(
        detail.image,
        averaged(arr[y_start:y_stop, x_start:x_stop], 4),
        rtol=1e-6,
    )


def test_zooming_back_out_takes_the_sharp_part_away():
    image, _ = zoomed_viewer()
    assert image._astro_im._detail.visible

    image.set_viewport(center=(199.5, 199.5), fov=400)

    assert not image._astro_im._detail.visible


def test_view_over_the_edge_sends_only_what_is_image():
    image, arr = zoomed_viewer(center=(5, 395), fov=40)

    detail = image._astro_im._detail
    assert detail.visible
    x_start, x_stop, y_start, y_stop, block = pixels_covered(detail)
    assert (x_start, x_stop, y_start, y_stop, block) == (0, 26, 375, 400, 1)
    np.testing.assert_array_equal(detail.image, arr[375:400, 0:26])


def test_view_off_the_image_sends_nothing():
    image, _ = zoomed_viewer(center=(-200, -200), fov=40)

    assert not image._astro_im._detail.visible


def test_same_view_is_not_sent_twice():
    image, _ = zoomed_viewer()
    detail = image._astro_im._detail
    sent_before = detail.image
    sends = watch_image_sends(detail)

    image.set_viewport(center=(117, 203), fov=40)

    assert sends == []
    assert detail.image is sent_before


@pytest.mark.parametrize(
    "change",
    [
        lambda image: image.set_cuts((1150, 1250)),
        lambda image: image.set_stretch(apviz.AsinhStretch()),
        lambda image: image.set_colormap("viridis"),
    ],
    ids=["cuts", "stretch", "colormap"],
)
def test_changing_the_display_resends_neither_picture(change):
    """
    The cuts and a gentle stretch are still applied by the front end, to
    the coarse picture and the sharp part alike.
    """
    image, _ = zoomed_viewer()
    whole = image._astro_im._image
    detail = image._astro_im._detail
    assert whole.scales["image"] is detail.scales["image"]
    whole_before = whole.image
    detail_before = detail.image
    sends = watch_image_sends(whole)
    detail.observe(sends.append, names="image")

    change(image)

    assert sends == []
    assert whole.image is whole_before
    assert detail.image is detail_before


def test_steep_stretch_is_applied_to_both_pictures():
    """
    A stretch too steep to build into the colors is applied to the pixels
    that are sent: the averages for the whole image and the part on view.
    """
    image, arr = zoomed_viewer()
    stretch = apviz.LogStretch()
    whole = image._astro_im._image
    detail = image._astro_im._detail

    image.set_stretch(stretch)

    low, high = image.get_cuts().get_limits(arr)
    assert whole.image.dtype == np.uint8
    np.testing.assert_array_equal(
        whole.image,
        _scale_to_levels(averaged(arr, WHOLE_IMAGE_BLOCK), low, high, stretch),
    )
    assert detail.visible
    assert detail.image.dtype == np.uint8
    np.testing.assert_array_equal(
        detail.image,
        _scale_to_levels(arr[183:224, 97:138], low, high, stretch),
    )
    color_scale = whole.scales["image"]
    assert (color_scale.min, color_scale.max) == (0, 1)

    # A new view is scaled the same way...
    image.set_viewport(center=(217, 103), fov=40)

    assert detail.image.dtype == np.uint8
    np.testing.assert_array_equal(
        detail.image,
        _scale_to_levels(arr[83:124, 197:238], low, high, stretch),
    )

    # ...and going back to a gentle stretch sends the pixels as they are.
    image.set_stretch(apviz.LinearStretch())

    assert whole.image.dtype == np.float32
    np.testing.assert_array_equal(detail.image, arr[83:124, 197:238])
    np.testing.assert_allclose((color_scale.min, color_scale.max), (low, high))


def test_new_image_replaces_the_sharp_part():
    """
    The sharp part of one image must not be left drawn over the next.
    """
    image, arr = zoomed_viewer()
    other = arr[::-1].copy()

    # A new image comes with a view of the whole of it.
    image.load_image(other)

    detail = image._astro_im._detail
    assert not detail.visible

    image.set_viewport(center=(117, 203), fov=40)

    assert detail.visible
    np.testing.assert_array_equal(detail.image, other[183:224, 97:138])


def test_small_image_is_sent_whole_with_no_sharp_part():
    arr = camera_frame((40, 30))
    image = ImageWidget(display_width=VIEWER_WIDTH)

    image.load_image(arr)
    image.set_viewport(center=(15, 20), fov=10)

    np.testing.assert_array_equal(image._astro_im._image.image, arr)
    assert not image._astro_im._detail.visible


def test_missing_pixels_stay_undrawn_when_zoomed_in():
    """
    The front end leaves NaN pixels undrawn. The coarse picture underneath
    averages around them, so it would show through one in the sharp part
    as if the pixel had a value; it is hidden while the sharp part has
    any.
    """
    arr = camera_frame()
    arr[203, 117] = np.nan
    image = ImageWidget(display_width=VIEWER_WIDTH)
    image.load_image(arr)
    whole = image._astro_im._image
    detail = image._astro_im._detail
    assert whole.visible
    assert not np.isnan(whole.image).any()

    image.set_viewport(center=(117, 203), fov=40)

    assert np.isnan(detail.image[203 - 183, 117 - 97])
    assert not whole.visible

    # A view with every pixel present has the coarse picture under it.
    image.set_viewport(center=(300, 100), fov=40)

    assert not np.isnan(detail.image).any()
    assert whole.visible

    image.set_viewport(center=(117, 203), fov=40)
    assert not whole.visible
    image.set_viewport(center=(199.5, 199.5), fov=400)
    assert whole.visible


def pan_in_browser(image, dx):
    """
    Shift the view as a pan in the browser does, which changes the scales
    of the figure directly.
    """
    scale = image._astro_im._scales["x"]
    # Minimum first, so that the center is right when the observer of the
    # maximum is told.
    scale.min += dx
    scale.max += dx


def test_pan_in_browser_sharpens_once_after_it_stops():
    """
    A pan or a zoom in the browser arrives as a stream of changes. The
    part on view is sent once, a moment after the last of them, not for
    each: until then the browser stretches what it has.
    """
    import asyncio

    import astrowidgets.bqplot as bq

    image, arr = zoomed_viewer()
    detail = image._astro_im._detail
    sent_before = detail.image
    sends = watch_image_sends(detail)

    async def pan_then_wait():
        for _ in range(5):
            pan_in_browser(image, 20)
            await asyncio.sleep(0)
        assert sends == []
        assert detail.image is sent_before
        await asyncio.sleep(2 * bq.SHARPEN_DELAY)

    asyncio.run(pan_then_wait())

    assert len(sends) == 1
    # The view is where the pans left it, 100 pixels along.
    assert pixels_covered(detail) == (197, 238, 183, 224, 1)
    np.testing.assert_array_equal(detail.image, arr[183:224, 197:238])


def test_pan_with_no_event_loop_sharpens_at_once():
    """
    Waiting for a pan to stop needs the event loop a Jupyter kernel runs.
    Without one, the part on view is sent straight away.
    """
    image, arr = zoomed_viewer()
    detail = image._astro_im._detail

    pan_in_browser(image, 100)

    np.testing.assert_array_equal(detail.image, arr[183:224, 197:238])
