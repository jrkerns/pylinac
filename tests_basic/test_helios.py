import io
import os
import tempfile
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from matplotlib import pyplot as plt

from pylinac import GEHeliosCTDaily
from pylinac.core.io import TemporaryZipDirectory
from pylinac.helios import GEHeliosResult
from tests_basic.core.test_utilities import QuaacTestBase
from tests_basic.utils import (
    CloudFileMixin,
    FromZipTesterMixin,
    InitTesterMixin,
    PlotlyTestMixin,
    get_file_from_cloud_test_repo,
    get_folder_from_cloud_repo,
    save_file,
)

TEST_DIR = ["Helios"]

# get_folder_from_cloud_repo(TEST_DIR)


class TestLoading(TestCase, FromZipTesterMixin, InitTesterMixin):
    klass = GEHeliosCTDaily
    zip = [*TEST_DIR, "GEHeliosCTDaily1.zip"]
    init_file = [*TEST_DIR, "GEHeliosCTDaily1"]
    is_folder = True

    def test_load_from_list_of_paths(self):
        with TemporaryZipDirectory(get_file_from_cloud_test_repo(self.zip)) as zfolder:
            paths = [Path(zfolder) / f for f in os.listdir(zfolder)]
            GEHeliosCTDaily(paths)

    def test_load_from_list_of_streams(self):
        with TemporaryZipDirectory(get_file_from_cloud_test_repo(self.zip)) as zfolder:
            paths = [Path(zfolder, f) for f in os.listdir(zfolder)]
            paths = [io.BytesIO(open(p, "rb").read()) for p in paths]
            GEHeliosCTDaily(paths)


class TestGeneral(TestCase):
    def setUp(self):
        self.path = get_file_from_cloud_test_repo([*TEST_DIR, "GEHeliosCTDaily1.zip"])
        self.ct = GEHeliosCTDaily.from_zip(self.path)

    def test_results_data(self):
        self.ct.analyze()
        data = self.ct.results_data()
        self.assertIsInstance(data, GEHeliosResult)
        self.assertEqual(data.num_images, self.ct.num_images)
        self.assertEqual(
            data.contrast_scale.model_fields["mean_hu_water"].title, "Mean HU Water"
        )
        self.assertEqual(
            data.high_contrast.model_fields["std_dev_1_6mm"].title, "1.6mm Std Dev"
        )
        self.assertEqual(
            data.low_contrast.model_fields["low_contrast_mean"].title,
            "Low Contrast Mean (HU)",
        )
        self.assertEqual(
            data.noise_uniformity.model_fields["center_mean_hu"].title, "Center Mean HU"
        )
        self.assertAlmostEqual(
            data.contrast_scale.mean_hu_water,
            data.contrast_scale.rois["data"]["mean_hu"]["Water"],
        )
        self.assertAlmostEqual(
            data.contrast_scale.mean_hu_plastic,
            data.contrast_scale.rois["data"]["mean_hu"]["Plexiglass"],
        )
        self.assertAlmostEqual(
            data.low_contrast.low_contrast_mean,
            data.low_contrast.mean,
        )
        self.assertAlmostEqual(
            data.noise_uniformity.center_noise_std_dev,
            data.noise_uniformity.noise_center_std,
        )

    def test_results_warnings(self):
        self.ct.analyze()
        data = self.ct.results_data()
        self.assertIsInstance(data.warnings, list)
        for w in data.warnings:
            self.assertIn("message", w)
            self.assertIn("category", w)

    def test_publish_pdf(self):
        self.ct.analyze()
        with tempfile.NamedTemporaryFile(delete=False) as t:
            self.ct.publish_pdf(t.name, notes="stuff", metadata={"Unit": "TB1"})
        os.remove(t.name)


class TestPlottingSaving(TestCase):
    @classmethod
    def setUpClass(cls):
        path = get_file_from_cloud_test_repo([*TEST_DIR, "GEHeliosCTDaily1.zip"])
        cls.ct = GEHeliosCTDaily.from_zip(path)
        cls.ct.analyze()

    @classmethod
    def tearDownClass(cls):
        plt.close("all")
        del cls.ct

    def test_plot_images(self):
        """Test that saving an image does something."""
        save_file(self.ct.plot_images)

    def test_save_images(self):
        """Test that saving an image does something."""
        save_file(self.ct.save_images, to_single_file=False)

    def test_subimages_errors(self):
        """We don't use subimages here. easier to pass as a list of figs"""
        with self.assertRaises(NotImplementedError):
            self.ct.plot_analyzed_subimage("sr")
        with self.assertRaises(NotImplementedError):
            self.ct.save_analyzed_subimage("sr")

    def test_set_figure_size(self):
        self.ct.plot_analyzed_image(figsize=(8, 13))
        fig = plt.gcf()
        self.assertEqual(fig.bbox_inches.height, 13)
        self.assertEqual(fig.bbox_inches.width, 8)

    def test_plot_analyzed_image_side_view_kwargs_override_defaults(self):
        fig = self.ct.plot_analyzed_image(
            show=False, side_view_kwargs={"vmin": -50, "vmax": 250}
        )
        side_view_image = fig.axes[6].images[0]
        self.assertEqual(side_view_image.get_clim(), (-50, 250))

    def test_plot_images_side_view_kwargs_override_defaults(self):
        figs = self.ct.plot_images(
            show=False, side_view_kwargs={"vmin": -10, "vmax": 100}
        )
        side_view_image = figs["side"].axes[0].images[0]
        self.assertEqual(side_view_image.get_clim(), (-10, 100))

    def test_save_images_directory_none_uses_cwd(self):
        original_cwd = Path.cwd()
        with TemporaryDirectory() as tmpdir:
            try:
                os.chdir(tmpdir)
                paths = self.ct.save_images(directory=None)
            finally:
                os.chdir(original_cwd)
            self.assertEqual(len(paths), len(self.ct.plot_images(show=False)))
            for path in paths:
                self.assertIsInstance(path, Path)
                self.assertTrue(path.exists())


class TestQuaac(QuaacTestBase, CloudFileMixin, TestCase):
    dir_path = TEST_DIR
    file_name = "GEHeliosCTDaily1.zip"

    def quaac_instance(self):
        filename = self.get_filename()
        ct = GEHeliosCTDaily.from_zip(filename)
        ct.analyze()
        return ct


class HeliosMixin(CloudFileMixin):
    """Mixin that loads a dataset, analyzes it, and validates expected values."""

    dir_path = TEST_DIR
    origin_slice: int
    phantom_roll: float = 0
    contrast_difference: float
    noise_stdev: float
    uniformity_difference: float
    high_contrast_mtf_50: float
    low_contrast_multi_slice_mean: float
    low_contrast_std: float
    x_adjustment: float = 0
    y_adjustment: float = 0
    angle_adjustment: float = 0
    roi_size_factor: float = 1
    scaling_factor: float = 1

    @classmethod
    def setUpClass(cls):
        filename = cls.get_filename()
        cls.ct = GEHeliosCTDaily.from_zip(filename)
        cls.ct.analyze(
            x_adjustment=cls.x_adjustment,
            y_adjustment=cls.y_adjustment,
            angle_adjustment=cls.angle_adjustment,
            roi_size_factor=cls.roi_size_factor,
            scaling_factor=cls.scaling_factor,
        )

    @classmethod
    def tearDownClass(cls):
        plt.close("all")
        del cls.ct
        super().tearDownClass()

    def test_roll(self):
        self.assertAlmostEqual(self.ct.catphan_roll, self.phantom_roll, delta=0.3)

    def test_origin_slice(self):
        self.assertEqual(self.ct.origin_slice, self.origin_slice)

    def test_contrast_difference(self):
        self.assertAlmostEqual(
            self.ct.contrast_scale_module.contrast_difference,
            self.contrast_difference,
            delta=2,
        )

    def test_noise_stdev(self):
        self.assertAlmostEqual(
            self.ct.noise_uniformity_module.noise_center_std,
            self.noise_stdev,
            delta=0.3,
        )

    def test_uniformity_difference(self):
        self.assertAlmostEqual(
            self.ct.noise_uniformity_module.uniformity_difference,
            self.uniformity_difference,
            delta=3,
        )

    def test_high_contrast_mtf(self):
        self.assertAlmostEqual(
            self.ct.high_contrast_module.mtf.relative_resolution(50),
            self.high_contrast_mtf_50,
            delta=0.1,
        )

    def test_low_contrast_mean(self):
        self.assertAlmostEqual(
            self.ct.low_contrast_multi_slice.mean,
            self.low_contrast_multi_slice_mean,
            delta=0.1,
        )

    def test_low_contrast_std(self):
        self.assertAlmostEqual(
            self.ct.low_contrast_multi_slice.std,
            self.low_contrast_std,
            delta=0.1,
        )


class Helios_1(HeliosMixin, PlotlyTestMixin, TestCase):
    file_name = "GEHeliosCTDaily1.zip"
    origin_slice = 5
    contrast_difference = 124.66
    noise_stdev = 4.40
    uniformity_difference = -0.01
    high_contrast_mtf_50 = 0.54
    low_contrast_multi_slice_mean = 0.73
    low_contrast_std = 0.74
    num_figs = 8

    def setUp(self) -> None:
        self.instance = self.ct

    def test_plotly_side_view_kwargs_override_defaults(self):
        figs = self.instance.plotly_analyzed_images(
            show=False, side_view_kwargs={"zmin": -100, "zmax": 300}
        )
        side_view = figs["Side View"]
        self.assertEqual(side_view.data[0].zmin, -100)
        self.assertEqual(side_view.data[0].zmax, 300)


class Helios_2(HeliosMixin, TestCase):
    file_name = "GEHeliosCTDaily2.zip"
    origin_slice = 5
    contrast_difference = 126.15
    noise_stdev = 4.06
    uniformity_difference = -0.18
    high_contrast_mtf_50 = 0.55
    low_contrast_multi_slice_mean = 0.29
    low_contrast_std = 0.71
