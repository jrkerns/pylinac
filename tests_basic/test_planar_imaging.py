import io
import json
import os
import os.path as osp
import tempfile
from collections.abc import Callable, Generator
from pathlib import Path
from unittest import TestCase, skip
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure
from matplotlib.markers import MarkerStyle
from parameterized import parameterized
from plotly import graph_objects as go
from scipy.ndimage import rotate

from pylinac import (
    ACRDigitalMammography,
    DoselabMC2kV,
    DoselabMC2MV,
    DoselabRLf,
    ElektaLasVegas,
    IBAPrimusA,
    LasVegas,
    LeedsTOR,
    StandardImagingQC3,
)
from pylinac.core import image
from pylinac.core.geometry import Point
from pylinac.planar_imaging import (
    PTWEPIDQC,
    SNCFSQA,
    SNCMV,
    SNCMV12510,
    IMTLRad,
    IsoAlign,
    LeedsTORBlue,
    PlanarResult,
    SNCkV,
    StandardImagingFC2,
    StandardImagingQCkV,
    percent_integral_uniformity,
)
from tests_basic.core.test_utilities import QuaacTestBase, ResultsDataBase
from tests_basic.utils import (
    CloudFileMixin,
    PlotlyTestMixin,
    get_file_from_cloud_test_repo,
    save_file,
)

TEST_DIR = "planar_imaging"


class TestPercentIntegralUniformity(TestCase):
    def test_normal(self):
        self.assertAlmostEqual(
            percent_integral_uniformity(max=1000, min=900), 94.73, delta=0.1
        )

    def test_perfect(self):
        self.assertAlmostEqual(
            percent_integral_uniformity(max=1000, min=1000), 100, delta=0.1
        )

    def test_min_0(self):
        self.assertAlmostEqual(
            percent_integral_uniformity(max=1000, min=0), 0, delta=0.1
        )


class GeneralTests(TestCase):
    def test_from_file_object(self):
        path = get_file_from_cloud_test_repo([TEST_DIR, "Leeds", "Leeds_ccw.dcm"])
        with open(path, "rb") as f:
            phan = LeedsTOR(f)
            phan.analyze()
        self.assertIsInstance(phan, LeedsTOR)

    def test_from_stream(self):
        path = get_file_from_cloud_test_repo([TEST_DIR, "Leeds", "Leeds_ccw.dcm"])
        with open(path, "rb") as f:
            s = io.BytesIO(f.read())
            phan = LeedsTOR(s)
            phan.analyze()
        self.assertIsInstance(phan, LeedsTOR)

    def test_overrides(self):
        phan = DoselabMC2kV.from_demo_image()
        phan.analyze()

    def test_results(self):
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        data = phan.results()
        self.assertIsInstance(data, str)

        data_list = phan.results(as_list=True)
        self.assertIsInstance(data_list, list)
        self.assertEqual(len(data_list), 9)

    def test_results_data(self):
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        data = phan.results_data()
        self.assertIsInstance(data, PlanarResult)
        self.assertEqual(
            data.median_contrast,
            np.median([roi.contrast for roi in phan.low_contrast_rois]),
        )

        data_dict = phan.results_data(as_dict=True)
        self.assertIsInstance(data_dict, dict)
        self.assertEqual(len(data_dict), 12)
        self.assertIn("pylinac_version", data_dict)

        data_dict = phan.results_data(as_dict=True)
        self.assertIsInstance(data_dict, dict)

        data_json = phan.results_data(as_json=True)
        self.assertIsInstance(data_json, str)
        # shouldn't raise
        json.loads(data_json)

    def test_results_warnings(self):
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        data = phan.results_data()
        self.assertIsInstance(data.warnings, list)
        for w in data.warnings:
            self.assertIn("message", w)
            self.assertIn("category", w)

    def test_results_data_no_mtf(self):
        phan = LasVegas.from_demo_image()
        phan.analyze()

        data_dict = phan.results_data(as_dict=True)
        self.assertEqual(len(data_dict), 12)

    def test_num_mtf_keys(self):
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        data = phan.results_data()
        # RAM-4181; 10-90% reported
        self.assertEqual(len(data.mtf_lp_mm), 9)

    def test_set_figure_size(self):
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        phan.plot_analyzed_image(figsize=(7, 11))
        fig = plt.gcf()
        self.assertEqual(fig.bbox_inches.height, 11)
        self.assertEqual(fig.bbox_inches.width, 7)

    def test_set_figure_size_splot_plots(self):
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        figs, _ = phan.plot_analyzed_image(figsize=(7, 11), split_plots=True)
        self.assertEqual(figs[0].bbox_inches.height, 11)
        self.assertEqual(figs[0].bbox_inches.width, 7)

    def test_multiple_plots(self):
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        figs, names = phan.plot_analyzed_image(split_plots=True)
        self.assertEqual(len(figs), 3)
        files = phan.save_analyzed_image(filename="a.png", split_plots=True)
        names = ("a_image.png", "a_low_contrast.png", "a_high_contrast.png")
        for name in names:
            self.assertIn(name, files)

        # regular single plot produces one image/file
        figs, names = phan.plot_analyzed_image()
        self.assertEqual(len(figs), 0)
        name = "b.png"
        phan.save_analyzed_image("b.png")
        self.assertTrue(osp.isfile(name))

        # stream buffer shouldn't fail
        with io.BytesIO() as tmp:
            phan.save_analyzed_image(tmp)

        # to streams should return streams
        streams = phan.save_analyzed_image(split_plots=True, to_streams=True)
        self.assertEqual(len(streams.keys()), 3)
        with self.assertRaises(ValueError):
            phan.save_analyzed_image()  # no filename and no streams is an error

    def test_passing_image_kwargs(self):
        path = get_file_from_cloud_test_repo([TEST_DIR, "Leeds", "Leeds_ccw.dcm"])

        # do normal analysis
        phan = LeedsTOR(path)
        phan.analyze()
        x = phan.results_data().phantom_center_x_y[0]

        # pass kwarg; use same dpi as image; results should be the same.
        img = image.load(path)
        phan = LeedsTOR(path, image_kwargs={"dpi": img.dpi})
        phan.analyze()
        x_manual_dpi = phan.results_data().phantom_center_x_y[0]

        self.assertEqual(x, x_manual_dpi)

    def test_ssd_values(self):
        """Test various SSD values"""
        phan = LeedsTOR.from_demo_image()
        phan.analyze(ssd="auto")  # shouldn't raise
        phan = LeedsTOR.from_demo_image()
        phan.analyze(ssd=1000)  # shouldn't raise
        with self.assertRaises(ValueError):
            phan = LeedsTOR.from_demo_image()
            phan.analyze(ssd=1500)  # really at 1000

    def test_scaling_area(self):
        """Test various scaling area values"""
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        self.assertAlmostEqual(phan.results_data().phantom_area, 17760.9, delta=0.3)

    def test_mpl_labels_shown(self):
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        phan.plot_analyzed_image(
            show=False,
            show_roi_labels=True,
            roi_label_font_size=9,
        )
        plt.close("all")

    def test_save_analyzed_image_with_roi_labels(self):
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        image_stream = io.BytesIO()
        # shouldn't error
        phan.save_analyzed_image(
            filename=image_stream,
            show_roi_labels=True,
            roi_label_font_size=9,
        )
        plt.close("all")

    def test_plotly_labels_default_off(self):
        """Without show_roi_labels=True, no annotations should be added."""
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        figs = phan.plotly_analyzed_images(show=False)
        image_fig = figs["Image"]
        annotations = image_fig.layout.annotations
        self.assertEqual(len(annotations), 0)

    def test_plotly_labels_present_when_enabled(self):
        """With show_roi_labels=True, annotations should appear."""
        phan = LeedsTOR.from_demo_image()
        phan.analyze()
        figs = phan.plotly_analyzed_images(show=False, show_roi_labels=True)
        image_fig = figs["Image"]
        annotations = image_fig.layout.annotations
        self.assertGreater(len(annotations), 0)
        texts = {a.text for a in annotations}
        self.assertTrue(any(t.startswith("LC") for t in texts))
        self.assertTrue(any(t.startswith("HC") for t in texts))


class TestPlotlyContrastContent(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.phantoms = {}
        for klass in (LeedsTOR, LasVegas, ElektaLasVegas):
            phantom = klass.from_demo_image()
            phantom.analyze(
                low_contrast_threshold=0.07,
                high_contrast_threshold=0.4,
                visibility_threshold=150,
            )
            cls.phantoms[klass] = phantom

    @parameterized.expand(
        [("leeds", LeedsTOR), ("las_vegas", LasVegas), ("elekta", ElektaLasVegas)]
    )
    def test_low_contrast_threshold_and_values(self, name, klass):
        phantom = self.phantoms[klass]
        fig = phantom.plotly_analyzed_images(show=False)["Low Contrast"]
        threshold = next(shape for shape in fig.layout.shapes if shape.yref == "y")
        self.assertEqual(threshold.y0, 0.07)
        self.assertEqual(threshold.y1, 0.07)
        self.assertEqual(threshold.xref, "x domain")
        self.assertTrue(
            any(a.text == "Contrast threshold: 0.07" for a in fig.layout.annotations)
        )
        np.testing.assert_allclose(
            fig.data[0].y, [roi.contrast for roi in phantom.low_contrast_rois]
        )
        np.testing.assert_allclose(
            fig.data[1].y, [roi.contrast_to_noise for roi in phantom.low_contrast_rois]
        )
        self.assertEqual(fig.data[1].yaxis, "y2")

    def test_high_contrast_threshold_and_values(self):
        phantom = self.phantoms[LeedsTOR]
        fig = phantom.plotly_analyzed_images(show=False)["High Contrast"]
        self.assertEqual(len(fig.layout.shapes), 1)
        threshold = fig.layout.shapes[0]
        self.assertEqual(threshold.y0, 0.4)
        self.assertEqual(threshold.y1, 0.4)
        self.assertEqual(threshold.yref, "y")
        self.assertTrue(
            any(a.text == "rMTF threshold: 0.4" for a in fig.layout.annotations)
        )
        np.testing.assert_allclose(fig.data[0].y, list(phantom.mtf.norm_mtfs.values()))

    @parameterized.expand([("las_vegas", LasVegas), ("elekta", ElektaLasVegas)])
    def test_visibility_has_its_own_axis_and_threshold(self, name, klass):
        phantom = self.phantoms[klass]
        figs = phantom.plotly_analyzed_images(show=False)
        self.assertEqual(set(figs), {"Image", "Low Contrast"})
        fig = figs["Low Contrast"]
        visibility = next(trace for trace in fig.data if trace.name == "Visibility")
        np.testing.assert_allclose(
            visibility.y, [roi.visibility for roi in phantom.low_contrast_rois]
        )
        self.assertEqual(visibility.yaxis, "y3")
        self.assertEqual(fig.layout.yaxis3.title.text, "Visibility")
        self.assertEqual(fig.layout.yaxis3.overlaying, "y")
        self.assertGreater(fig.layout.yaxis3.position, fig.layout.xaxis.domain[1])
        threshold = next(shape for shape in fig.layout.shapes if shape.yref == "y3")
        self.assertEqual(threshold.y0, 150)
        self.assertEqual(threshold.y1, 150)
        self.assertTrue(
            any(
                a.yref == "y3" and a.text == "Visibility threshold: 150"
                for a in fig.layout.annotations
            )
        )

    @parameterized.expand(
        [("leeds", LeedsTOR), ("las_vegas", LasVegas), ("elekta", ElektaLasVegas)]
    )
    def test_all_figures_returned_without_display_or_legends(self, name, klass):
        with patch.object(go.Figure, "show") as show:
            figs = self.phantoms[klass].plotly_analyzed_images(
                show=False, show_legend=False, show_colorbar=False
            )
        show.assert_not_called()
        expected = {"Image", "Low Contrast"}
        if klass is LeedsTOR:
            expected.add("High Contrast")
        self.assertEqual(set(figs), expected)
        for fig in figs.values():
            self.assertFalse(fig.layout.showlegend)
            for trace in fig.data:
                if trace.type == "heatmap":
                    self.assertFalse(trace.showscale)


class PlanarPhantomMixin(QuaacTestBase, CloudFileMixin, PlotlyTestMixin):
    klass: Callable
    dir_path = ["planar_imaging"]
    mtf_values = {}
    invert = False
    ssd = "auto"
    median_contrast = None
    median_cnr = None
    file_name = None
    rois_seen = None
    piu = None
    num_figs = 3
    angle_adjustment: float = 0
    visibility_threshold: float = 100

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.instance = cls.create_instance()
        cls.preprocess(cls.instance)
        cls.instance.analyze(
            ssd=cls.ssd,
            invert=cls.invert,
            angle_adjustment=cls.angle_adjustment,
            visibility_threshold=cls.visibility_threshold,
        )

    @classmethod
    def create_instance(cls):
        if not cls.file_name:
            return cls.klass.from_demo_image()
        else:
            return cls.klass(cls.get_filename())

    def quaac_instance(self):
        return self.instance

    @classmethod
    def preprocess(cls, instance):
        pass

    @classmethod
    def tearDownClass(cls):
        plt.close("all")
        del cls.instance
        super().tearDownClass()

    def test_bad_inversion_recovers(self):
        if not self.mtf_values:
            self.skipTest("mtf_values not available")
        instance = self.create_instance()
        instance.image.invert()
        instance.analyze(ssd=self.ssd, invert=self.invert)
        # check that the MTF is the expected value. This is a surrogate for the angle being wrong
        for percent, expected in self.mtf_values.items():
            self.assertAlmostEqual(
                expected, instance.mtf.relative_resolution(percent), delta=0.3
            )

    def test_plotting(self):
        self.instance.plot_analyzed_image()
        self.instance.plot_analyzed_image(low_contrast=False, high_contrast=False)
        self.instance.plot_analyzed_image(
            image=False, low_contrast=False, high_contrast=False
        )

    def test_saving(self):
        self.instance.plot_analyzed_image()
        save_file(self.instance.save_analyzed_image)

    def test_pdf(self):
        save_file(self.instance.publish_pdf)

    def test_mtf(self):
        if not self.mtf_values:
            self.skipTest("mtf_values not available")
        for percent, expected in self.mtf_values.items():
            self.assertAlmostEqual(
                expected, self.instance.mtf.relative_resolution(percent), delta=0.3
            )

    def test_rois_seen(self):
        if self.rois_seen is None:
            self.skipTest("rois_seen not available")
        self.assertEqual(
            self.rois_seen, self.instance.results_data().num_contrast_rois_seen
        )

    def test_median_contrast(self):
        if self.median_contrast is None:
            self.skipTest("median_contrast not available")
        self.assertAlmostEqual(
            self.median_contrast,
            self.instance.results_data().median_contrast,
            delta=0.03,
        )

    def test_median_cnr(self):
        if self.median_cnr is None:
            self.skipTest("median_cnr not available")
        self.assertAlmostEqual(
            self.median_cnr,
            self.instance.results_data().median_cnr,
            delta=0.01 * self.median_cnr,
        )

    def test_percent_integral_uniformity(self):
        if self.piu is None:
            self.skipTest("piu not available")
        self.assertAlmostEqual(
            self.piu,
            self.instance.results_data().percent_integral_uniformity,
            delta=0.1,
        )

    def test_results(self):
        self.assertIsInstance(self.instance.results(), str)

    def test_results_data_as_json(self):
        data_json = self.instance.results_data(as_json=True)
        self.assertIsInstance(data_json, str)


class LeedsMixin(PlanarPhantomMixin):
    klass = LeedsTOR
    dir_path = ["planar_imaging", "Leeds"]
    num_figs = 3
    fig_data = {0: {"title": "Leeds Phantom Analysis", "num_traces": 36}}


class LeedsDemo(LeedsMixin, TestCase):
    mtf_values = {50: 1.5}
    piu = 91.8

    def test_demo(self):
        LeedsTOR.run_demo()  # shouldn't raise


class LeedsCCW(LeedsMixin, TestCase):
    mtf_values = {50: 1.5}
    file_name = "Leeds_ccw.dcm"
    piu = 93.5


class Leeds45Deg(LeedsMixin, TestCase):
    mtf_values = {50: 1.9}
    ssd = "auto"
    file_name = "Leeds-45deg.dcm"
    piu = 95.5


class LeedsDirtyEdges(LeedsMixin, TestCase):
    mtf_values = {50: 1.53}
    ssd = "auto"
    file_name = "Leeds-dirty-edges.dcm"
    piu = 96.8


class LeedsOffsetHighRes(LeedsMixin, TestCase):
    mtf_values = {50: 1.85}
    ssd = "auto"
    file_name = "Leeds_offset_high_res_rois.dcm"
    piu = 89.3


class LeedsBlue(LeedsMixin, TestCase):
    klass = LeedsTORBlue
    mtf_values = {50: 1.5}
    ssd = "auto"
    file_name = "Leeds_Blue.dcm"
    piu = 97
    fig_data = {0: {"title": "Leeds (Blue) Phantom Analysis", "num_traces": 36}}


class LeedsBlueRotated(LeedsMixin, TestCase):
    klass = LeedsTORBlue
    mtf_values = {50: 1.5}
    ssd = "auto"
    file_name = "Leeds_Blue.dcm"
    piu = 97
    fig_data = {0: {"title": "Leeds (Blue) Phantom Analysis", "num_traces": 36}}

    @classmethod
    def preprocess(cls, instance):
        instance.image.array = rotate(
            instance.image.array, angle=180, mode="mirror", order=0
        )


@skip("Phantom appears distorted. MTF locations are different than other phantoms")
class LeedsClosedBlades(LeedsMixin, TestCase):
    mtf_values = {50: 1.3}
    ssd = "auto"
    file_name = "Leeds-closed-blades.dcm"


class LeedsACB1(LeedsMixin, TestCase):
    dir_path = ["planar_imaging", "Leeds", "ACB 1"]
    file_name = "1.dcm"
    mtf_values = {50: 1.42}
    piu = 98.80


class LeedsBadInversion(LeedsMixin, TestCase):
    """Radmachine image where inversion was bad. pylinac should be able to correct"""

    file_name = "Leeds bad inversion.dcm"
    mtf_values = {50: 1.21}
    piu = 97.86


class SIQC3Demo(PlanarPhantomMixin, TestCase):
    klass = StandardImagingQC3
    mtf_values = {50: 0.53}
    rois_seen = 5
    piu = 98

    def test_demo(self):
        StandardImagingQC3.run_demo()  # shouldn't raise


class SIQC3_1(PlanarPhantomMixin, TestCase):
    klass = StandardImagingQC3
    file_name = "QC3-2.5MV.dcm"
    mtf_values = {70: 0.571}
    rois_seen = 5
    piu = 91.8


class SIQC3_2(PlanarPhantomMixin, TestCase):
    klass = StandardImagingQC3
    file_name = "QC3-2.5MV-2.dcm"
    mtf_values = {70: 0.576}
    ssd = 1000
    rois_seen = 5
    piu = 91.8

    def test_wrong_ssd_fails(self):
        self.instance = self.klass(self.get_filename())
        with self.assertRaises(ValueError):
            self.instance.analyze(ssd=1500)  # really at 1000


class LasVegasTestMixin(PlanarPhantomMixin):
    klass = LasVegas
    phantom_angle = 0
    num_figs = 2
    fig_data = {
        0: {
            "title": "Las Vegas Phantom Analysis",
            "num_traces": 26,
        }
    }

    def test_plotting(self):
        self.instance.plot_analyzed_image()
        self.instance.plot_analyzed_image(low_contrast=False)
        self.instance.plot_analyzed_image(image=False, low_contrast=False)

    def test_angle(self):
        self.assertAlmostEqual(self.instance.phantom_angle, self.phantom_angle, delta=1)


class FineTuneAdjustments(TestCase):
    def test_x_y_adjustments(self):
        instance = LasVegas.from_demo_image()
        # test before change
        instance.analyze()
        self.assertAlmostEqual(
            instance.results_data().phantom_center_x_y[0], 636.5, delta=0.1
        )
        self.assertAlmostEqual(
            instance.results_data().phantom_center_x_y[1], 637, delta=0.1
        )
        # test after change
        instance.analyze(x_adjustment=20, y_adjustment=-15)
        expected_shift_x = 20 * instance.image.dpmm
        expected_shift_y = -15 * instance.image.dpmm
        self.assertAlmostEqual(
            instance.results_data().phantom_center_x_y[0],
            636.5 + expected_shift_x,
            delta=0.1,
        )
        self.assertAlmostEqual(
            instance.results_data().phantom_center_x_y[1],
            637 + expected_shift_y,
            delta=0.1,
        )

    def test_angle_adjustment(self):
        instance = LasVegas.from_demo_image()
        # test before change
        instance.analyze()
        self.assertAlmostEqual(instance.phantom_angle, 0, delta=1)
        # test after change
        instance.analyze(angle_adjustment=10)
        self.assertAlmostEqual(instance.phantom_angle, 10, delta=1)
        # negative angle
        instance.analyze(angle_adjustment=-10)
        self.assertAlmostEqual(instance.phantom_angle, -10, delta=1)

    def test_roi_size_factor(self):
        instance = LasVegas.from_demo_image()
        # test before change
        instance.analyze()
        roi1 = instance.results_data().low_contrast_rois[0]["visibility"]
        self.assertAlmostEqual(roi1, 512, delta=10)
        # when the ROI is smaller the only thing that **should** change (assuming everything else is the same)
        # is the visibility; the contrast changes for this exact test a bit, but the fact that
        # the visibility is *almost* half gives us confidence that the scaling is working
        instance.analyze(roi_size_factor=0.5)
        scaled_roi = instance.results_data().low_contrast_rois[0]["visibility"]
        self.assertAlmostEqual(scaled_roi, 275, delta=10)

    def test_scaling_factor(self):
        instance = LasVegas.from_demo_image()
        # test before change
        instance.analyze()
        self.assertAlmostEqual(instance.phantom_radius, 1009, delta=3)
        self.assertAlmostEqual(instance.results_data().phantom_area, 19633, delta=10)
        # test after change
        instance.analyze(scaling_factor=0.5)
        self.assertAlmostEqual(instance.phantom_radius, 504, delta=2)
        # will be a 1/4 the size (1/2 in each dimension)
        self.assertAlmostEqual(
            instance.results_data().phantom_area, 19633 / 2**2, delta=10
        )

    def test_negative_zoom_fails(self):
        instance = LasVegas.from_demo_image()
        with self.assertRaises(ValueError):
            instance.analyze(scaling_factor=-1)

    def test_negative_scaling_fails(self):
        instance = LasVegas.from_demo_image()
        with self.assertRaises(ValueError):
            instance.analyze(roi_size_factor=-1)

    def test_size_and_adjustment_okay(self):
        instance = LasVegas.from_demo_image()
        instance.analyze(size_override=2000, x_adjustment=1, y_adjustment=1)

    def test_center_and_adjustment_not_okay(self):
        instance = LasVegas.from_demo_image()
        with self.assertRaises(ValueError):
            instance.analyze(
                x_adjustment=1, y_adjustment=1, center_override=(100, 1000)
            )

    def test_angle_adjustment_and_override_not_okay(self):
        instance = LasVegas.from_demo_image()
        with self.assertRaises(ValueError):
            instance.analyze(angle_override=22, angle_adjustment=1)

    def test_size_override_and_scaling_factor_not_okay(self):
        instance = LasVegas.from_demo_image()
        with self.assertRaises(ValueError):
            instance.analyze(size_override=2000, scaling_factor=2)

    def test_size_and_angle_adjustment_okay(self):
        instance = LasVegas.from_demo_image()
        instance.analyze(size_override=2000, angle_adjustment=1)


class LasVegasDemo(LasVegasTestMixin, TestCase):
    rois_seen = 12
    piu = 98.4

    def test_demo(self):
        LasVegas.run_demo()  # shouldn't raise


@skip(
    "Non-cardinal angles no longer supported. If support is re-added these can be reactivated"
)
class LasVegas10deg(LasVegasTestMixin, TestCase):
    # The path is passed incorrectly. Need to be fixed when this test is unskipped
    file_path = [
        "TrueBeam 1 - 2364",
        "2.5MV LV HQ 10deg - ImageRT_2016-10-6 20-12-58.dcm",
    ]
    phantom_angle = 290


@skip(
    "Non-cardinal angles no longer supported. If support is re-added these can be reactivated"
)
class LasVegasrotated(LasVegasTestMixin, TestCase):
    # The path is passed incorrectly. Need to be fixed when this test is unskipped
    file_path = [
        "TrueBeam 1 - 2364",
        "2.5MV LV HQ side2 - ImageRT_2016-10-6 20-43-3.dcm",
    ]
    phantom_angle = 284


@skip(
    "Non-cardinal angles no longer supported. If support is re-added these can be reactivated"
)
class LasVegasTB1(LasVegasTestMixin, TestCase):
    # The path is passed incorrectly. Need to be fixed when this test is unskipped
    file_path = [
        "TrueBeam 1 - 2364",
        "6MV LasVegas HQ 0deg - ImageRT_2016-10-6 20-10-17.dcm",
    ]
    phantom_angle = 284.5


class ElektaLasVegasMixin(LasVegasTestMixin):
    dir_path = ["planar_imaging", "Elekta Las Vegas"]
    klass = ElektaLasVegas
    fig_data = {
        0: {
            "title": "Elekta Las Vegas Phantom Analysis",
            "num_traces": 28,
        }
    }

    @classmethod
    def setUpClass(cls):
        cls.instance = cls.create_instance()
        cls.preprocess(cls.instance)
        cls.instance.image.rot90(n=3)
        cls.instance.analyze(ssd=cls.ssd, invert=cls.invert)


class ElektaDemo(ElektaLasVegasMixin, TestCase):
    rois_seen = 17
    piu = 99.5

    def test_demo(self):
        ElektaLasVegas.run_demo()  # shouldn't raise


class Elekta2MU(ElektaLasVegasMixin, TestCase):
    file_name = "LasVegas_2MU.dcm"
    rois_seen = 12
    piu = 99.11


class Elekta10MU(ElektaLasVegasMixin, TestCase):
    file_name = "LasVegas_10MU.dcm"
    rois_seen = 17
    piu = 99.4


class DoselabMVDemo(PlanarPhantomMixin, TestCase):
    klass = DoselabMC2MV
    mtf_values = {50: 0.54}
    piu = 48.7

    def test_demo(self):
        DoselabMC2MV.run_demo()


class DoseLabMVRotated(PlanarPhantomMixin, TestCase):
    klass = DoselabMC2MV
    dir_path = ["planar_imaging", "Doselab MC2"]
    file_name = "rotated_MV.dcm"
    phantom_angle = 44.6
    piu = 97

    def test_angle(self):
        self.assertAlmostEqual(self.instance.phantom_angle, self.phantom_angle, delta=1)


class DoselabkVDemo(PlanarPhantomMixin, TestCase):
    klass = DoselabMC2kV
    mtf_values = {50: 2.0}
    piu = 4.2

    def test_demo(self):
        DoselabMC2kV.run_demo()

    def test_plot_with_labels(self):
        self.instance.plot_analyzed_image(
            low_contrast=False,
            high_contrast=False,
            show=False,
            show_roi_labels=True,
        )
        plt.close("all")

    def test_plotly_with_labels(self):
        figs = self.instance.plotly_analyzed_images(show=False, show_roi_labels=True)
        self.assertIsInstance(figs["Image"], go.Figure)


class DoselabkV70kVp(PlanarPhantomMixin, TestCase):
    klass = DoselabMC2kV
    dir_path = ["planar_imaging", "Doselab MC2"]
    file_name = "DL kV 70kVp.dcm"
    mtf_values = {50: 1.14}
    piu = 0

    def test_window_ceiling(self):
        self.assertAlmostEqual(self.instance.window_ceiling(), 0.208, delta=0.01)

    def test_window_floor(self):
        self.assertAlmostEqual(self.instance.window_floor(), -0.104, delta=0.01)


class DoseLabkVRotated(PlanarPhantomMixin, TestCase):
    klass = DoselabMC2kV
    dir_path = ["planar_imaging", "Doselab MC2"]
    file_name = "rotated_kV.dcm"
    phantom_angle = 44.6
    piu = 90.4

    def test_angle(self):
        self.assertAlmostEqual(self.instance.phantom_angle, self.phantom_angle, delta=1)


class SNCkVDemo(PlanarPhantomMixin, TestCase):
    klass = SNCkV
    mtf_values = {50: 1.76}
    median_contrast = 0.17
    median_cnr = 69.4
    piu = 98.7

    def test_demo(self):
        SNCkV.run_demo()


class SNCMVDemo(PlanarPhantomMixin, TestCase):
    klass = SNCMV
    median_cnr = 81
    median_contrast = 0.21
    mtf_values = {50: 0.43}
    piu = 98.4

    def test_demo(self):
        SNCMV.run_demo()


class SNCMV12510_6MV1(PlanarPhantomMixin, TestCase):
    klass = SNCMV12510
    mtf_values = {50: 0.91}
    median_contrast = 0.254
    median_cnr = 65.34
    dir_path = ["planar_imaging", "SNC MV Old"]
    file_name = "SNC_MV_Old1.dcm"
    piu = 96.3

    def test_demo(self):
        SNCMV12510.run_demo()


class SNCMV12510_6MV2(PlanarPhantomMixin, TestCase):
    klass = SNCMV12510
    mtf_values = {50: 0.85}
    median_contrast = 0.255
    median_cnr = 66.43
    dir_path = ["planar_imaging", "SNC MV Old"]
    file_name = "SNC_MV_Old2.dcm"
    piu = 96.4


class SNCMV12510_Jig(PlanarPhantomMixin, TestCase):
    """Phantom where the jig is touching and gets in the way of analysis"""

    klass = SNCMV12510
    mtf_values = {50: 0.92}
    median_contrast = 0.23
    median_cnr = 58.6
    dir_path = ["planar_imaging", "SNC MV Old"]
    file_name = "SNC_MV_jig.dcm"
    piu = 96.7


class SNCMV12510_HighRes(PlanarPhantomMixin, TestCase):
    """The HighRes and LowRes tests use the same phantom but different imaging resolution"""

    klass = SNCMV12510
    mtf_values = {50: 0.92}
    median_contrast = 0.23
    median_cnr = 63.5
    dir_path = ["planar_imaging", "SNC MV Old"]
    file_name = "SNC_MV_Old3_HighRes.dcm"
    piu = 97.3


class SNCMV12510_LowRes(PlanarPhantomMixin, TestCase):
    """The HighRes and LowRes tests use the same phantom but different imaging resolution"""

    klass = SNCMV12510
    mtf_values = {50: 0.71}
    median_contrast = 0.23
    median_cnr = 61.8
    dir_path = ["planar_imaging", "SNC MV Old"]
    file_name = "SNC_MV_Old3_LowRes.dcm"
    piu = 97.3


class IBAPrimusDemo(PlanarPhantomMixin, TestCase):
    klass = IBAPrimusA
    dir_path = ["planar_imaging", "PrimusL"]
    file_name = "Demo.dcm"
    mtf_values = {50: 1.33}
    ssd = 1395
    median_cnr = 1084.4
    median_contrast = 0.62
    piu = 90.1

    def test_demo(self):
        IBAPrimusA.run_demo()


class IBAPrimusBasic(IBAPrimusDemo):
    # same as demo but no test_demo method; this is inherited so no need to call test_demo a lot

    def test_demo(self):
        pass


class IBAPrimusDemo0(IBAPrimusBasic):
    """Rotate image to 0 (pointing towards gun) to ensure it still analyzes and results are similar"""

    @classmethod
    def preprocess(cls, instance):
        instance.image.rot90()


class IBAPrimusShifted(IBAPrimusBasic):
    """Shift the image slightly to ensure we can handle slightly offset phantom placements"""

    @classmethod
    def preprocess(cls, instance):
        instance.image.array = np.roll(instance.image.array, shift=50)


class IBAPrimusDemoMinus90(IBAPrimusBasic):
    """Rotate image to -90 (pointing left in BEV) to ensure it still analyzes and results are similar"""

    @classmethod
    def preprocess(cls, instance):
        instance.image.rot90(2)


class IBAPrimusDemoBadInversion(IBAPrimusBasic):
    """Force a bad inversion and ensure recovery"""

    @classmethod
    def preprocess(cls, instance):
        instance.image.invert()


class IBAPrimusFarSSD(PlanarPhantomMixin, TestCase):
    klass = IBAPrimusA
    dir_path = ["planar_imaging", "PrimusL"]
    file_name = "Primus_farSSD.dcm"
    mtf_values = {50: 1.95}
    ssd = 2790
    median_cnr = 3990
    median_contrast = 0.6
    piu = 89.8


class SIQCkVDemo(PlanarPhantomMixin, TestCase):
    klass = StandardImagingQCkV
    mtf_values = {50: 1.81}
    rois_seen = 5
    piu = 96.7

    def test_demo(self):
        StandardImagingQCkV.run_demo()


class PTWEPIDDemo(PlanarPhantomMixin, TestCase):
    klass = PTWEPIDQC
    mtf_values = {50: 0.79}
    piu = 95.4

    def test_demo(self):
        PTWEPIDQC.run_demo()


class PTWEPIDQC1(PlanarPhantomMixin, TestCase):
    klass = PTWEPIDQC
    mtf_values = {50: 0.79}
    rois_seen = 9
    median_contrast = 0.26
    median_cnr = 40.9
    dir_path = ["planar_imaging", "PTW-EPID"]
    file_name = "PTW EPID QC Phantom.dcm"
    piu = 94.7


class PTWEPID15MV(PlanarPhantomMixin, TestCase):
    klass = PTWEPIDQC
    mtf_values = {50: 0.5}
    rois_seen = 9
    median_contrast = 0.17
    median_cnr = 26.7
    dir_path = ["planar_imaging", "PTW-EPID"]
    file_name = "PTW-EPID-15MV.dcm"
    piu = 96.3


class PTWEPID6xHigh(PlanarPhantomMixin, TestCase):
    klass = PTWEPIDQC
    mtf_values = {50: 0.79}
    rois_seen = 9
    median_contrast = 0.28
    median_cnr = 72.1
    dir_path = ["planar_imaging", "PTW-EPID"]
    file_name = "QA EPI 6x High.dcm"
    piu = 94.3


class PTWEPID6xHighQuality(PlanarPhantomMixin, TestCase):
    klass = PTWEPIDQC
    mtf_values = {50: 0.79}
    rois_seen = 9
    median_contrast = 0.254
    median_cnr = 37.9
    dir_path = ["planar_imaging", "PTW-EPID"]
    file_name = "TB1_PTW_EPID_Phan 6x_HighQuality.dcm"
    piu = 94.6


class PTWEPIDTB3(PlanarPhantomMixin, TestCase):
    klass = PTWEPIDQC
    mtf_values = {50: 0.79}
    rois_seen = 9
    median_contrast = 0.31
    median_cnr = 43.2
    dir_path = ["planar_imaging", "PTW-EPID"]
    file_name = "TB3_PTW_EPID_Phan.dcm"
    piu = 92.3


class PTWEPIDTB4(PlanarPhantomMixin, TestCase):
    klass = PTWEPIDQC
    mtf_values = {50: 0.79}
    rois_seen = 9
    median_contrast = 0.30
    median_cnr = 39.1
    dir_path = ["planar_imaging", "PTW-EPID"]
    file_name = "TB4 PTW_EPID_phan.dcm"
    piu = 92.2


class FC2Mixin(PlanarPhantomMixin):
    klass = StandardImagingFC2
    dir_path = ["planar_imaging", "SI FC2"]
    field_size_x_mm = 150
    field_size_y_mm = 150
    field_epid_offset_x_mm = 0
    field_epid_offset_y_mm = 0
    field_bb_offset_x_mm = 0
    field_bb_offset_y_mm = 0
    fwxm = 50
    kernel_size_multiplier = 2.0
    num_figs = 1

    @classmethod
    def setUpClass(cls):
        cls.instance = cls.create_instance()
        cls.instance.analyze(
            invert=cls.invert,
            fwxm=cls.fwxm,
            kernel_size_multiplier=cls.kernel_size_multiplier,
        )

    def test_bad_inversion_recovers(self):
        # no inversion issues w/ this phantom
        pass

    def test_plotting(self):
        self.instance.plot_analyzed_image()

    def test_save_analyzed_image_with_roi_labels(self):
        image_stream = io.BytesIO()
        self.instance.save_analyzed_image(
            filename=image_stream,
            show_roi_labels=True,
            roi_label_font_size=9,
        )

    def test_plotly_center_crosshairs(self):
        fig = self.instance.plotly_analyzed_images(show=False)["Image"]
        centers = {
            "BB Centroid": (self.instance.bb_center, "green"),
            "EPID Center": (self.instance.epid_center, "blue"),
            "Field Center": (self.instance.field_center, "red"),
        }
        for name, (center, color) in centers.items():
            with self.subTest(center=name):
                trace = next(trace for trace in fig.data if trace.name == name)
                np.testing.assert_allclose(trace.x[3:], [center.x, center.x])
                np.testing.assert_allclose(trace.y[:2], [center.y, center.y])
                self.assertIsNone(trace.x[2])
                self.assertIsNone(trace.y[2])
                self.assertEqual(trace.line.color, color)

    def test_plotly_bb_legend_labels(self):
        fig = self.instance.plotly_analyzed_images(show=False)["Image"]
        bb_labels = [
            f"BB {label}"
            for label in self.instance.bb_centers
            if label != "Virtual Center"
        ]
        legend_names = [trace.name for trace in fig.data if trace.showlegend]
        self.assertCountEqual(
            legend_names, [*bb_labels, "BB Centroid", "EPID Center", "Field Center"]
        )
        for label in bb_labels:
            with self.subTest(bb=label):
                traces = [trace for trace in fig.data if trace.legendgroup == label]
                self.assertEqual(len(traces), 2)
                self.assertEqual(sum(bool(trace.showlegend) for trace in traces), 1)

    def test_plotly_hide_metrics(self):
        fig = self.instance.plotly_analyzed_images(show=False, show_metrics=False)[
            "Image"
        ]
        self.assertEqual(len(fig.data), 4)
        self.assertCountEqual(
            [trace.name for trace in fig.data[1:]],
            ["BB Centroid", "EPID Center", "Field Center"],
        )

    def test_field_size(self):
        results_data = self.instance.results_data()
        self.assertAlmostEqual(
            results_data.field_size_x_mm, self.field_size_x_mm, delta=0.3
        )
        self.assertAlmostEqual(
            results_data.field_size_y_mm, self.field_size_y_mm, delta=0.3
        )

    def test_epid_offset(self):
        results_data = self.instance.results_data()
        self.assertAlmostEqual(
            results_data.field_epid_offset_x_mm, self.field_epid_offset_x_mm, delta=0.2
        )
        self.assertAlmostEqual(
            results_data.field_epid_offset_y_mm, self.field_epid_offset_y_mm, delta=0.2
        )

    def test_bb_offset(self):
        results_data = self.instance.results_data()
        self.assertAlmostEqual(
            results_data.field_bb_offset_x_mm, self.field_bb_offset_x_mm, delta=0.2
        )
        self.assertAlmostEqual(
            results_data.field_bb_offset_y_mm, self.field_bb_offset_y_mm, delta=0.2
        )


LIGHT_RAD_CLASSES = [StandardImagingFC2, DoselabRLf, IsoAlign, IMTLRad, SNCFSQA]


class TestManualLightRadBBs(TestCase):
    @parameterized.expand(LIGHT_RAD_CLASSES)
    def test_plotly_marks_manual_bbs(self, klass):
        automatic = klass.from_demo_image()
        automatic.analyze()
        selected = [
            point
            for label, point in automatic.bb_centers.items()
            if label != "Virtual Center"
        ]
        manual = klass.from_demo_image()
        manual.analyze(bb_points=list(reversed(selected)))
        fig = manual.plotly_analyzed_images(
            show=False, show_roi_labels=True, roi_label_font_size=12
        )["Image"]
        markers = next(
            trace for trace in fig.data if trace.name == "Manual BB Locations"
        )
        np.testing.assert_allclose(
            np.column_stack([markers.x, markers.y]),
            [(point.x, point.y) for point in selected],
        )
        self.assertEqual(markers.marker.symbol, "x")
        self.assertEqual(len(markers.text), klass.expected_bb_count)
        self.assertNotIn("Virtual Center", markers.text)
        self.assertEqual(markers.textfont.size, 12)
        self.assertEqual(len(fig.data), 5)

    @parameterized.expand(LIGHT_RAD_CLASSES)
    def test_matplotlib_preserves_automatic_outlines_and_marks_manual_bbs(self, klass):
        automatic = klass.from_demo_image()
        automatic.analyze()
        measured = {
            label: point
            for label, point in automatic.bb_centers.items()
            if label != "Virtual Center"
        }
        manual = klass.from_demo_image()
        manual.analyze(bb_points=list(reversed(list(measured.values()))))

        automatic_figures, _ = automatic.plot_analyzed_image(show=False)
        automatic_axes = automatic_figures[0].axes[0]
        self.assertGreater(len(automatic_axes.collections), 0)
        self.assertFalse(
            any(
                collection.get_label() == "Manual BB Locations"
                for collection in automatic_axes.collections
            )
        )
        plt.close(automatic_figures[0])

        manual_figures, _ = manual.plot_analyzed_image(show=False)
        manual_axes = manual_figures[0].axes[0]
        manual_markers = next(
            collection
            for collection in manual_axes.collections
            if collection.get_label() == "Manual BB Locations"
        )
        np.testing.assert_allclose(
            manual_markers.get_offsets(),
            [(point.x, point.y) for point in measured.values()],
        )
        x_marker = MarkerStyle("x")
        np.testing.assert_array_equal(
            manual_markers.get_paths()[0].vertices,
            x_marker.get_path().transformed(x_marker.get_transform()).vertices,
        )
        plt.close(manual_figures[0])

    @parameterized.expand(LIGHT_RAD_CLASSES)
    def test_manual_points_match_automatic_results_in_any_order(self, klass):
        automatic = klass.from_demo_image()
        automatic.analyze()
        self.assertEqual(automatic.results_data().bb_detection_method, "automatic")
        selected = [
            point
            for label, point in automatic.bb_centers.items()
            if label != "Virtual Center"
        ]
        self.assertEqual(len(selected), klass.expected_bb_count)
        manual = klass.from_demo_image()
        manual.analyze(bb_points=[(point.x, point.y) for point in reversed(selected)])
        self.assertEqual(manual.results_data().bb_detection_method, "manual")
        self.assertIn("BB detection method: manual", manual.results())
        for label, point in automatic.bb_centers.items():
            self.assertAlmostEqual(manual.bb_centers[label].x, point.x)
            self.assertAlmostEqual(manual.bb_centers[label].y, point.y)

    @parameterized.expand(LIGHT_RAD_CLASSES)
    def test_incorrect_count_is_rejected_for_each_phantom(self, klass):
        phantom = klass.from_demo_image()
        with self.assertRaisesRegex(ValueError, "Expected"):
            phantom.analyze(bb_points=[])

    @parameterized.expand(
        ["duplicate", "nan", "negative", "right_edge", "one_coordinate"]
    )
    def test_invalid_coordinates_are_rejected(self, invalid_case):
        phantom = StandardImagingFC2.from_demo_image()
        valid = [(100, 100), (200, 100), (100, 200), (200, 200)]
        invalid_points = {
            "duplicate": valid[0],
            "nan": (float("nan"), 200),
            "negative": (-1, 200),
            "right_edge": (phantom.image.array.shape[1], 200),
            "one_coordinate": (10,),
        }
        with self.assertRaises(ValueError):
            phantom.analyze(bb_points=[*valid[:3], invalid_points[invalid_case]])

    def test_reanalysis_updates_detection_method(self):
        phantom = IMTLRad.from_demo_image()
        phantom.analyze(bb_points=[Point(phantom.image.center)])
        self.assertEqual(phantom.results_data().bb_detection_method, "manual")
        phantom.analyze()
        self.assertEqual(phantom.results_data().bb_detection_method, "automatic")


class FC2Demo(FC2Mixin, TestCase):
    field_size_y_mm = 148.5
    field_size_x_mm = 149.1
    field_epid_offset_y_mm = -0.7
    field_epid_offset_x_mm = 0.3
    field_bb_offset_x_mm = 0.1
    field_bb_offset_y_mm = -0.2

    def test_demo(self):
        StandardImagingFC2.run_demo()


class FC210x10_10FFF(FC2Mixin, TestCase):
    file_name = "FC-2-10x10-10fff.dcm"
    field_size_y_mm = 98.7
    field_size_x_mm = 99.3
    field_epid_offset_x_mm = 0
    field_epid_offset_y_mm = 0.3
    field_bb_offset_y_mm = 1
    field_bb_offset_x_mm = -0.3


class FC210x10_10X(FC2Mixin, TestCase):
    file_name = "FC-2-10x10-10x.dcm"
    field_size_y_mm = 99.3
    field_size_x_mm = 99.6
    field_epid_offset_x_mm = 0.2
    field_epid_offset_y_mm = -0.5
    field_bb_offset_y_mm = 0.4
    field_bb_offset_x_mm = -0.1


class FC210x10_15X(FC2Mixin, TestCase):
    file_name = "FC-2-10x10-15x.dcm"
    field_size_y_mm = 99.3
    field_size_x_mm = 99.6
    field_epid_offset_x_mm = 0.1
    field_epid_offset_y_mm = -0.5
    field_bb_offset_y_mm = 0.5
    field_bb_offset_x_mm = -0.2


class FC215x15_10X(FC2Mixin, TestCase):
    file_name = "FC-2-15x15-10X.dcm"
    field_size_x_mm = 149.2
    field_size_y_mm = 149.2
    field_epid_offset_x_mm = 0.1
    field_epid_offset_y_mm = -0.5
    field_bb_offset_y_mm = 0.25
    field_bb_offset_x_mm = 0


class FC215x15_10FFF(FC2Mixin, TestCase):
    file_name = "FC-2-15x15-10XFFF.dcm"
    fwxm = 30
    field_size_x_mm = 149.5
    field_size_y_mm = 149.6
    field_epid_offset_x_mm = -0.1
    field_epid_offset_y_mm = 0.2
    field_bb_offset_y_mm = 1.0
    field_bb_offset_x_mm = -0.3


class FC2Yoda(FC2Mixin, TestCase):
    file_name = "FC-2-Yoda.dcm"
    field_size_y_mm = 148.2
    field_size_x_mm = 149.2
    field_epid_offset_y_mm = -1
    field_epid_offset_x_mm = 0.2
    field_bb_offset_y_mm = -1
    field_bb_offset_x_mm = 0.5


class FC2Perfect(FC2Mixin, TestCase):
    file_name = "fc2-perfect.dcm"
    field_size_y_mm = 120.3
    field_size_x_mm = 120.3
    field_epid_offset_y_mm = 0
    field_epid_offset_x_mm = 0
    field_bb_offset_y_mm = 0
    field_bb_offset_x_mm = 0


class FC2FieldDown1mm(FC2Mixin, TestCase):
    file_name = "fc2-down1mm.dcm"
    field_size_y_mm = 120.3
    field_size_x_mm = 120.3
    field_epid_offset_y_mm = -1.0
    field_epid_offset_x_mm = 0
    field_bb_offset_y_mm = -1.0
    field_bb_offset_x_mm = 0


class FC2BBDownRight1mm(FC2Mixin, TestCase):
    file_name = "fc2-bbdownright1mm.dcm"
    field_size_y_mm = 120.3
    field_size_x_mm = 120.3
    field_epid_offset_y_mm = 0
    field_epid_offset_x_mm = 0
    field_bb_offset_y_mm = 1
    field_bb_offset_x_mm = 1


class DoselabRLfMixin(FC2Mixin):
    klass = DoselabRLf
    dir_path = ["planar_imaging", "Doselab RLf"]
    fig_data = {0: {"title": "Doselab RLf Phantom Analysis", "num_traces": 12}}


class DoselabRLfDemo(DoselabRLfMixin, TestCase):
    field_size_y_mm = 148.2
    field_size_x_mm = 149.3
    field_epid_offset_x_mm = 0.1
    field_epid_offset_y_mm = 0.6
    field_bb_offset_y_mm = 0.8
    field_bb_offset_x_mm = 0.2

    def test_demo(self):
        DoselabRLf.run_demo()


class DoselabRLf10x10(DoselabRLfMixin, TestCase):
    file_name = "FS 10x10.dcm"
    field_size_y_mm = 98.2
    field_size_x_mm = 99.2
    field_epid_offset_x_mm = 0.2
    field_epid_offset_y_mm = 0.8
    field_bb_offset_y_mm = 1.1
    field_bb_offset_x_mm = 0.2


class DoselabRLfKB(DoselabRLfMixin, TestCase):
    """A failed dataset from KB."""

    file_name = "KB_RLf.dcm"
    field_size_y_mm = 98.9
    field_size_x_mm = 100.8
    field_epid_offset_x_mm = -0.2
    field_epid_offset_y_mm = 0.8
    field_bb_offset_y_mm = -0.1
    field_bb_offset_x_mm = -0.3


class DoselabRLfKB2(DoselabRLfMixin, TestCase):
    """A failed dataset from KB."""

    file_name = "KB2_RLf.dcm"
    field_size_y_mm = 98.2
    field_size_x_mm = 99.2
    field_epid_offset_x_mm = 0.2
    field_epid_offset_y_mm = 0.8
    field_bb_offset_y_mm = 1
    field_bb_offset_x_mm = 0.2


class DoselabRLfBBNearEdge(DoselabRLfMixin, TestCase):
    # see RAM-5266

    file_name = "BBNearEdge.dcm"
    kernel_size_multiplier = 1.0
    field_size_y_mm = 99.29
    field_size_x_mm = 98.79
    field_epid_offset_x_mm = 0.33
    field_epid_offset_y_mm = 0.46
    field_bb_offset_y_mm = 1.29
    field_bb_offset_x_mm = 1.41


class IsoAlignMixin(FC2Mixin):
    klass = IsoAlign
    dir_path = ["planar_imaging", "Doselab RLf"]


class IsoAlignDemo(IsoAlignMixin, TestCase):
    field_size_y_mm = 149.6
    field_size_x_mm = 150.2
    field_epid_offset_y_mm = 0.4
    field_epid_offset_x_mm = -0.1
    field_bb_offset_y_mm = 0.0
    field_bb_offset_x_mm = 0.2

    def test_demo(self):
        IsoAlign.run_demo()


class IMTLRadMixin(FC2Mixin):
    klass = IMTLRad
    dir_path = ["planar_imaging", "IMT_L-Rad"]


class IMTLRadDemo(IMTLRadMixin, TestCase):
    field_size_y_mm = 210.8
    field_size_x_mm = 210.5
    field_epid_offset_x_mm = 1.3
    field_epid_offset_y_mm = 0
    field_bb_offset_y_mm = 0.8
    field_bb_offset_x_mm = -0.6

    def test_demo(self):
        IMTLRad.run_demo()


class IMTLRad21x21(IMTLRadMixin, TestCase):
    file_name = "RTIMAGE_11_1.dcm"
    field_size_y_mm = 210.8
    field_size_x_mm = 210.5
    field_epid_offset_x_mm = 1.3
    field_epid_offset_y_mm = 0
    field_bb_offset_y_mm = 0.8
    field_bb_offset_x_mm = -0.6


class IMTLRad21x21_2(IMTLRadMixin, TestCase):
    file_name = "RTIMAGE_11_2.dcm"
    field_size_y_mm = 210.9
    field_size_x_mm = 210.7
    field_epid_offset_x_mm = 1.4
    field_epid_offset_y_mm = -0.3
    field_bb_offset_y_mm = 0.4
    field_bb_offset_x_mm = -0.7


class IMTLRadPerfect(IMTLRadMixin, TestCase):
    file_name = "perfect_imt.dcm"
    field_size_y_mm = 150
    field_size_x_mm = 150
    field_epid_offset_x_mm = 0
    field_epid_offset_y_mm = 0
    field_bb_offset_y_mm = 0
    field_bb_offset_x_mm = 0


class IMTLRadOffset(IMTLRadMixin, TestCase):
    file_name = "offset_imt.dcm"
    field_size_y_mm = 150
    field_size_x_mm = 150
    field_epid_offset_x_mm = 0
    field_epid_offset_y_mm = 0
    field_bb_offset_y_mm = 2
    field_bb_offset_x_mm = 0


class SNCFSQAMixin(FC2Mixin):
    klass = SNCFSQA
    dir_path = ["planar_imaging", "SNC FSQA"]


class SNCFSQADemo(SNCFSQAMixin, TestCase):
    # The 6x 15x15 file in the test repo is the same as the demo
    field_size_y_mm = 149
    field_size_x_mm = 150.4
    field_epid_offset_x_mm = 0.7
    field_epid_offset_y_mm = 0.3
    field_bb_offset_y_mm = -0.1
    field_bb_offset_x_mm = -0.4

    def test_demo(self):
        SNCFSQA.run_demo()


class SNCFSQA10x10(SNCFSQAMixin, TestCase):
    file_name = "6x_FSQA_10x10.dcm"
    field_size_y_mm = 99.6
    field_size_x_mm = 100.2
    field_epid_offset_x_mm = 0.7
    field_epid_offset_y_mm = -0.1
    field_bb_offset_y_mm = -0.5
    field_bb_offset_x_mm = -0.5


class ACRDigitalMammographyTestMixin(PlanarPhantomMixin):
    klass = ACRDigitalMammography
    dir_path = ["planar_imaging", "ACRMammography"]
    low_contrast_visibility_threshold = 20
    num_figs = 4
    speck_group_score: float | None = None
    fiber_score: float | None = None
    instance: ACRDigitalMammography

    @classmethod
    def setUpClass(cls):
        cls.instance = cls.create_instance()
        cls.instance.analyze(
            ssd=cls.ssd,
            angle_adjustment=cls.angle_adjustment,
            low_contrast_visibility_threshold=cls.low_contrast_visibility_threshold,
        )

    def tearDown(self):
        plt.close("all")

    def test_speck_group_score(self):
        if self.speck_group_score is None:
            self.skipTest("speck_group_score not available")
        results = self.instance.results_data()
        self.assertEqual(self.speck_group_score, results.speck_group_score)

    def test_fiber_score(self):
        if self.fiber_score is None:
            self.skipTest("fiber_score not available")
        results = self.instance.results_data()
        self.assertEqual(self.fiber_score, results.fiber_score)

    def test_rois_seen(self):
        """Alias for the # of masses seen; uses the parent test method"""
        if self.rois_seen is None:
            self.skipTest("rois_seen not available")
        self.assertEqual(self.rois_seen, self.instance.results_data().mass_score)

    def test_plotting(self):
        """Overridden because we pass independent figures and do not have the `split_plots` parameter"""
        figs, names = self.instance.plot_analyzed_image()
        self.assertEqual(len(figs), 22)
        self.assertIsInstance(figs[0], Figure)
        self.assertIsInstance(names[0], str)

    def _outline_bounds(self) -> tuple[float, float, float, float]:
        self.assertIsNotNone(self.instance.phantom_outline_object)
        outline = self.instance._create_phantom_outline_object()
        xs = [float(v.x) for v in outline.vertices]
        ys = [float(v.y) for v in outline.vertices]
        return min(xs), min(ys), max(xs), max(ys)

    def test_plotly_image_is_display_cropped(self):
        figs = self.instance.plotly_analyzed_images(show=False)
        self.assertEqual(len(figs), self.num_figs)
        image_fig = figs["Image"]
        heatmaps = [trace for trace in image_fig.data if trace.type == "heatmap"]
        self.assertEqual(len(heatmaps), 1)
        heatmap = heatmaps[0]

        z = np.asarray(heatmap.z)
        self.assertLess(z.shape[0], self.instance.image.shape[0])
        self.assertLess(z.shape[1], self.instance.image.shape[1])

        x = np.asarray(heatmap.x, dtype=float)
        y = np.asarray(heatmap.y, dtype=float)
        min_x, min_y, max_x, max_y = self._outline_bounds()
        # One pixel tolerance accounts for integer window indexing and inclusive ROI edges.
        self.assertLessEqual(x[0], min_x + 1)
        self.assertGreaterEqual(x[-1], max_x - 1)
        self.assertLessEqual(y[0], min_y + 1)
        self.assertGreaterEqual(y[-1], max_y - 1)

    def test_plotly_image_ignores_user_crop_arrays(self):
        figs = self.instance.plotly_analyzed_images(
            show=False,
            x=np.arange(0, 2, 1),
            y=np.arange(0, 2, 1),
            z=np.zeros((2, 2)),
        )
        heatmap = [trace for trace in figs["Image"].data if trace.type == "heatmap"][0]
        z = np.asarray(heatmap.z)
        self.assertGreater(z.shape[0], 2)
        self.assertGreater(z.shape[1], 2)
        self.assertLess(z.shape[0], self.instance.image.shape[0])
        self.assertLess(z.shape[1], self.instance.image.shape[1])

    def test_plotly_keys(self):
        figs = self.instance.plotly_analyzed_images(show=False)
        self.assertEqual(
            set(figs.keys()), {"Image", "Low Contrast", "Speck Group", "Fiber"}
        )

    def test_plotly_image_has_expected_overlays(self):
        figs = self.instance.plotly_analyzed_images(show=False)
        names = [trace.name for trace in figs["Image"].data]
        self.assertIn("Mass Background ROI", names)
        self.assertTrue(
            any(name in ("Mass ROI (Pass)", "Mass ROI (Fail)") for name in names)
        )
        self.assertIn("Speck Group ROI", names)
        self.assertIn("Visible Speck", names)
        self.assertIn("Fiber ROI", names)
        self.assertIn("Fiber Boundary", names)

    def test_plotly_speck_group_graph(self):
        figs = self.instance.plotly_analyzed_images(show=False)
        fig = figs["Speck Group"]
        names = {trace.name for trace in fig.data}
        self.assertIn("Specks Visible", names)
        self.assertIn("Half Score Threshold", names)
        self.assertIn("Full Score Threshold", names)
        self.assertIn("Group Score", names)
        group_trace = next(trace for trace in fig.data if trace.name == "Group Score")
        self.assertEqual(group_trace.yaxis, "y2")

    def test_plotly_fiber_graph_scores(self):
        figs = self.instance.plotly_analyzed_images(show=False)
        trace = figs["Fiber"].data[0]
        scores = list(trace.y)
        self.assertEqual(len(scores), 6)
        self.assertTrue(set(scores).issubset({0, 0.5, 1}))

    def test_plotly_show_legend_false(self):
        figs = self.instance.plotly_analyzed_images(
            show=False,
            show_legend=False,
            show_colorbar=False,
        )
        self.assertTrue(all(isinstance(fig, go.Figure) for fig in figs.values()))
        for fig in figs.values():
            self.assertNotEqual(fig.layout.showlegend, True)
            for trace in fig.data:
                if trace.showlegend is not None:
                    self.assertFalse(trace.showlegend)

    def test_saving_to_stream(self):
        # save as stream
        streams = self.instance.save_analyzed_image(to_stream=True)
        self.assertIsInstance(streams, Generator)
        name, fig = next(streams)
        self.assertIsInstance(name, str)
        self.assertIsInstance(fig, io.BytesIO)

    def test_saving_to_disk(self):
        tmpdir = tempfile.mkdtemp()
        os.chdir(tmpdir)
        self.instance.save_analyzed_image(to_stream=False)
        files = list(Path(tmpdir).glob(pattern="ACR_mammography_*.png"))
        self.assertEqual(len(files), 22)


class ACRDigitalMammographyDemo(ACRDigitalMammographyTestMixin, TestCase):
    @staticmethod
    def test_demo():
        ACRDigitalMammography.run_demo()


class ACRDigitalMammographyStandard(ACRDigitalMammographyTestMixin, TestCase):
    file_name = "ACRMammography.dcm"
    rois_seen = 3
    speck_group_score = 4.5
    fiber_score = 2.5

    def test_validation_center(self):
        center = (2435, 2047)  # from imageJ
        self.assertAlmostEqual(center[0], self.instance.phantom_center.x, delta=2)
        self.assertAlmostEqual(center[1], self.instance.phantom_center.y, delta=2)

    def test_validation_mass_positions(self):
        masses = [(2776, 2803), (2776, 2494), (2776, 2179), (2776, 1875)]  # from imageJ
        num_masses = len(masses)
        lcrs = self.instance.low_contrast_rois[0:num_masses]
        actual_centers = [lcr.center for lcr in lcrs]
        for mass, lcr in zip(masses, actual_centers):
            self.assertAlmostEqual(mass[0], lcr.x, delta=6)
            self.assertAlmostEqual(mass[1], lcr.y, delta=6)


class ACRDigitalMammographySlightlyRotated(ACRDigitalMammographyTestMixin, TestCase):
    file_name = "ACRMammography_slightly_rotated.dcm"
    angle_adjustment = -0.5
    rois_seen = 3
    speck_group_score = 4.0
    fiber_score = 4.0


class ACRDigitalMammographySlightlyRotatedLowExposure(
    ACRDigitalMammographyTestMixin, TestCase
):
    file_name = "ACRMammography_slightly_rotated_low_exposure.dcm"
    angle_adjustment = -0.5
    rois_seen = 3
    speck_group_score = 3.0
    fiber_score = 3.0


class TestLasVegasResultsData(ResultsDataBase, TestCase):
    model = LasVegas


class TestSNCMVResultsData(ResultsDataBase, TestCase):
    model = SNCMV


class TestIMTLRadResultsData(ResultsDataBase, TestCase):
    model = IMTLRad


def test_acr_digital_mammography_is_exported_from_the_package():
    """The class is part of the public API, so the package imports it: before
    this, only ``pylinac.planar_imaging`` had it."""
    from pylinac import planar_imaging

    assert ACRDigitalMammography is planar_imaging.ACRDigitalMammography
