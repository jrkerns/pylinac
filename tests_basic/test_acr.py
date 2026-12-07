import io
import os
import zipfile
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, skip
from unittest.mock import PropertyMock, patch

import numpy as np
from matplotlib import pyplot as plt
from scipy import ndimage

from pylinac import ACRMRILarge, ACRMRIMedium
from pylinac.acr import (
    ACRCT,
    ACRCTResult,
    ACRMRIResult,
    MRMediumUniformityModule,
    UniformityModule,
)
from pylinac.core.geometry import Point
from pylinac.core.image import ArrayImage
from pylinac.core.io import TemporaryZipDirectory
from pylinac.core.roi import DiskROI
from tests_basic.core.test_utilities import QuaacTestBase, ResultsDataBase
from tests_basic.utils import (
    CloudFileMixin,
    FromZipTesterMixin,
    InitTesterMixin,
    PlotlyTestMixin,
    get_file_from_cloud_test_repo,
    get_folder_from_cloud_repo,
    save_file,
)

TEST_DIR_CT = ["ACR", "CT"]
TEST_DIR_MR = ["ACR", "MRI"]

# get_folder_from_cloud_repo(TEST_DIR_CT)
# get_folder_from_cloud_repo(TEST_DIR_MR)


class TestACRCT(TestCase, FromZipTesterMixin, InitTesterMixin):
    klass = ACRCT
    zip = [*TEST_DIR_CT, "Philips.zip"]
    init_file = [*TEST_DIR_CT, "Philips_CT"]
    is_folder = True0

    def test_load_from_list_of_paths(self):
        # shouldn't raise
        with TemporaryZipDirectory(get_file_from_cloud_test_repo(self.zip)) as zfolder:
            paths = [Path(zfolder) / f for f in os.listdir(zfolder)]
            ACRCT(paths)

    def test_load_from_list_of_streams(self):
        # shouldn't raise
        with TemporaryZipDirectory(get_file_from_cloud_test_repo(self.zip)) as zfolder:
            paths = [Path(zfolder, f) for f in os.listdir(zfolder)]
            paths = [io.BytesIO(open(p, "rb").read()) for p in paths]
            ACRCT(paths)


class TestCTGeneral(TestCase):
    def setUp(self):
        self.path = get_file_from_cloud_test_repo([*TEST_DIR_CT, "Philips.zip"])
        self.ct = ACRCT.from_zip(self.path)

    def test_phan_center(self):
        """Test locations of the phantom center."""
        known_phan_center = Point(258, 253)
        self.ct.analyze()
        self.assertAlmostEqual(
            self.ct.ct_calibration_module.phan_center.x, known_phan_center.x, delta=0.7
        )
        self.assertAlmostEqual(
            self.ct.ct_calibration_module.phan_center.y, known_phan_center.y, delta=0.7
        )

    def test_results_data(self):
        self.ct.analyze()
        data = self.ct.results_data()
        self.assertIsInstance(data, ACRCTResult)
        self.assertEqual(data.num_images, self.ct.num_images)

        # check the additional modules got added
        self.assertIsInstance(data.ct_module.rois, dict)

    def test_results_warnings(self):
        self.ct.analyze()
        data = self.ct.results_data()
        self.assertIsInstance(data.warnings, list)
        for w in data.warnings:
            self.assertIn("message", w)
            self.assertIn("category", w)

    def test_lazy_is_same_as_default(self):
        self.ct.analyze()
        lazy_ct = ACRCT.from_zip(self.path, memory_efficient_mode=True)
        lazy_ct.analyze()
        self.assertEqual(self.ct.results(), lazy_ct.results())

    def test_passing_origin_slice(self):
        ct = ACRCT.from_zip(self.path)
        ct.analyze(origin_slice=3)  # automatic is 2
        self.assertEqual(ct.origin_slice, 3)

    def test_error_if_from_demo(self):
        with self.assertRaises(NotImplementedError):
            ACRMRILarge.from_demo_image()


class TestUniformityBBDetection(TestCase):
    def setUp(self):
        self.module = object.__new__(UniformityModule)

    def find_centroid(
        self,
        array: np.ndarray,
        center: Point = Point(25, 25),
        radius: float = 20,
    ) -> Point:
        self.module.image = ArrayImage(array)
        roi = DiskROI(array=array, radius=radius, center=center)
        return self.module._find_bb_centroid(roi=roi)

    def test_clear_bb_weighted_centroid(self):
        array = np.zeros((50, 50), dtype=float)
        array[25, 25] = 20
        array[25, 26] = 15
        point = self.find_centroid(array)
        self.assertAlmostEqual(point.x, 25 + 1 / 3)
        self.assertAlmostEqual(point.y, 25)

    def test_strongest_component_is_selected(self):
        array = np.zeros((50, 50), dtype=float)
        array[18:20, 18:20] = 6
        array[30:32, 30:32] = 20
        point = self.find_centroid(array)
        self.assertAlmostEqual(point.x, 30.5)
        self.assertAlmostEqual(point.y, 30.5)

    def test_local_baseline_does_not_change_centroid(self):
        array = np.full((50, 50), 100, dtype=float)
        array[25, 25] = 120
        array[25, 26] = 115
        point = self.find_centroid(array)
        self.assertAlmostEqual(point.x, 25 + 1 / 3)
        self.assertAlmostEqual(point.y, 25)


class TestPlottingSaving(TestCase):
    @classmethod
    def setUpClass(cls):
        path = get_file_from_cloud_test_repo([*TEST_DIR_CT, "Philips.zip"])
        cls.ct = ACRCT.from_zip(path)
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
                self.assertEqual(path.parent, Path(tmpdir).absolute())


class TestACRCTQuaac(QuaacTestBase, CloudFileMixin, TestCase):
    dir_path = ["ACR", "CT"]
    file_name = "Philips.zip"

    def quaac_instance(self):
        filename = self.get_filename()
        ct = ACRCT.from_zip(filename)
        ct.analyze()
        return ct


class ACRCTMixin(CloudFileMixin):
    dir_path = ["ACR", "CT"]
    origin_slice: int
    phantom_roll: float = 0
    mtf_values: dict[int, float]
    slice_thickness: float
    hu_values: dict
    unif_values: dict
    x_adjustment: float = 0
    y_adjustment: float = 0
    angle_adjustment: float = 0
    roi_size_factor: float = 1
    scaling_factor: float = 1

    @classmethod
    def setUpClass(cls):
        filename = cls.get_filename()
        cls.ct = ACRCT.from_zip(filename)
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

    def test_mtf(self):
        for percent, expected in self.mtf_values.items():
            self.assertAlmostEqual(
                self.ct.spatial_resolution_module.mtf.relative_resolution(percent),
                expected,
                delta=0.1,
            )

    def test_HU_values(self):
        """Test HU values."""
        measurements = self.ct.results_data().ct_module.rois
        for key, meas_val in measurements.items():
            exp_val = self.hu_values[key]
            self.assertAlmostEqual(
                exp_val, meas_val, delta=0.2, msg=f"ROI {key} failed"
            )

    def test_uniformity_values(self):
        """Test Uniformity HU values."""
        measurements = self.ct.results_data().uniformity_module.rois
        for key, meas_val in measurements.items():
            exp_val = self.unif_values[key]
            self.assertAlmostEqual(
                exp_val, meas_val, delta=0.2, msg=f"ROI {key} failed"
            )

    def test_bb_distance_measurements(self):
        module = self.ct.uniformity_module
        self.assertAlmostEqual(module.bb_distance_mm, 100, delta=1)
        self.assertAlmostEqual(
            module.scaling_error_percent,
            abs(module.bb_distance_mm - module.bb_nominal_distance_mm),
        )
        distance_pixels = module.bb_distance_mm / float(module.mm_per_pixel)
        self.assertAlmostEqual(
            module.measured_pixel_size,
            module.bb_nominal_distance_mm / distance_pixels,
        )
        data = self.ct.results_data().uniformity_module
        self.assertEqual(data.bb_distance_mm, module.bb_distance_mm)
        self.assertEqual(data.scaling_error_percent, module.scaling_error_percent)
        self.assertEqual(data.measured_pixel_size, module.measured_pixel_size)
        self.assertIn("BB distance (mm)", self.ct.results())


class ACRPhilips(ACRCTMixin, PlotlyTestMixin, TestCase):
    file_name = "Philips.zip"
    mtf_values = {50: 0.54}
    phantom_roll = -0.3
    hu_values = {
        "Poly": -87,
        "Acrylic": 126.3,
        "Bone": 904.5,
        "Air": -986.6,
        "Water": 4,
    }
    unif_values = {"Center": 0.08, "Left": 1.47, "Right": 1, "Top": 0.51, "Bottom": 1}
    num_figs = 6
    fig_data = {
        0: {
            "title": "HU Linearity",
            "num_traces": 6,
        },
        1: {
            "title": "HU Uniformity",
            "num_traces": 10,
        },
        2: {
            "title": "Spatial Resolution",
            "num_traces": 9,
        },
        3: {
            "title": "Low Contrast",
            "num_traces": 3,
        },
        4: {
            "title": "Relative MTF",
            "num_traces": 2,
            "x_label": "Line pairs / mm",
            "y_label": "Relative MTF",
        },
        5: {
            "title": "Side View",
            "num_traces": 5,
        },
    }

    def setUp(self) -> None:
        self.instance = self.ct


class ACRCTApplyROIOffset(ACRPhilips):
    # crazy shifts to create a unique set of results that's sensitive to changes
    x_adjustment = 1
    y_adjustment = -2
    angle_adjustment = 5
    roi_size_factor = 1.5
    scaling_factor = 1.02
    mtf_values = {99: 0.439}
    phantom_roll = 4.75
    hu_values = {"Poly": -48.1, "Acrylic": 77.7, "Bone": 549, "Air": -629, "Water": 3.7}
    unif_values = {
        "Center": 0.21,
        "Left": 1.25,
        "Right": 1.0,
        "Top": 0.56,
        "Bottom": 1.0,
    }


class ACRPhilipsOffset(ACRCTMixin, TestCase):
    """Shift the phantom over by several pixels to ensure no row/col algorithm issues

    Unfortunately, I can't move them that far because the FOV is very tight
    """

    file_name = "Philips.zip"
    mtf_values = {50: 0.54}
    phantom_roll = -0.3
    hu_values = {
        "Poly": -87,
        "Acrylic": 126.3,
        "Bone": 904.5,
        "Air": -986.6,
        "Water": 4,
    }
    unif_values = {"Center": 0.08, "Left": 1.47, "Right": 1, "Top": 0.51, "Bottom": 1}

    @classmethod
    def setUpClass(cls):
        filename = cls.get_filename()
        cls.ct = ACRCT.from_zip(filename)
        for img in cls.ct.dicom_stack:
            img.roll(direction="x", amount=5)
        cls.ct.analyze()


class ACRPhilipsRotated(ACRCTMixin, TestCase):
    """Rotate the phantom over by several pixels to ensure no row/col algorithm issues

    Unfortunately, I can't move them that far because the FOV is very tight
    """

    file_name = "Philips.zip"
    mtf_values = {50: 0.54}
    phantom_roll = -3.3
    hu_values = {
        "Poly": -87,
        "Acrylic": 126.3,
        "Bone": 904.5,
        "Air": -986.6,
        "Water": 4,
    }
    unif_values = {"Center": 0.08, "Left": 1.47, "Right": 1, "Top": 0.51, "Bottom": 1}

    @classmethod
    def setUpClass(cls):
        filename = cls.get_filename()
        cls.ct = ACRCT.from_zip(filename)
        for img in cls.ct.dicom_stack:
            img.array = ndimage.rotate(img.array, angle=3, mode="nearest")
        cls.ct.analyze()


class TestACRMRI(TestCase, FromZipTesterMixin, InitTesterMixin):
    klass = ACRMRILarge
    zip = [*TEST_DIR_MR, "GE 3T.zip"]
    init_file = [*TEST_DIR_MR, "GE - 3T"]
    is_folder = True

    def test_load_from_list_of_paths(self):
        # shouldn't raise
        with TemporaryZipDirectory(get_file_from_cloud_test_repo(self.zip)) as zfolder:
            paths = [Path(zfolder) / f for f in os.listdir(zfolder)]
            ACRMRILarge(paths)

    def test_load_from_list_of_streams(self):
        # shouldn't raise
        with TemporaryZipDirectory(get_file_from_cloud_test_repo(self.zip)) as zfolder:
            paths = [Path(zfolder, f) for f in os.listdir(zfolder)]
            paths = [io.BytesIO(open(p, "rb").read()) for p in paths]
            ACRMRILarge(paths)

    def test_geometric_distortion_profile_lengths(self):
        path = get_file_from_cloud_test_repo([*TEST_DIR_MR, "GE 3T.zip"])
        mri = ACRMRILarge.from_zip(path)
        mri.analyze()
        data = mri.results_data()
        self.assertAlmostEqual(
            data.geometric_distortion_module.profiles["negative diagonal"][
                "width (mm)"
            ],
            190.63,
            delta=0.05,
        )
        self.assertAlmostEqual(
            data.geometric_distortion_module.profiles["positive diagonal"][
                "width (mm)"
            ],
            190.59,
            delta=0.05,
        )
        self.assertAlmostEqual(
            data.geometric_distortion_module.profiles["vertical"]["width (mm)"],
            190.44,
            delta=0.05,
        )
        self.assertAlmostEqual(
            data.geometric_distortion_module.profiles["horizontal"]["width (mm)"],
            189.46,
            delta=0.05,
        )


class TestACRMRIResultData(TestCase, ResultsDataBase):
    def construct_analyzed_instance(self):
        path = get_file_from_cloud_test_repo([*TEST_DIR_MR, "GE 3T.zip"])
        mri = ACRMRILarge.from_zip(path)
        mri.analyze()
        return mri

    def test_row_mtf_keys(self):
        phantom = self.construct_analyzed_instance()
        data = phantom.results_data()
        for key, value in {20: 1.104, 80: 0.564}.items():
            self.assertAlmostEqual(data.slice1.row_mtf_lp_mm[key], value, delta=0.01)

    def test_col_mtf_keys(self):
        phantom = self.construct_analyzed_instance()
        data = phantom.results_data()
        for key, value in {10: 1.11, 80: 0.826}.items():
            self.assertAlmostEqual(data.slice1.col_mtf_lp_mm[key], value, delta=0.01)


class TestMRGeneral(TestCase):
    def setUp(self):
        path = get_file_from_cloud_test_repo([*TEST_DIR_MR, "GE 3T.zip"])
        self.mri = ACRMRILarge.from_zip(path)

    def test_phan_center(self):
        """Test locations of the phantom center."""
        known_phan_center = Point(129, 127)
        self.mri.analyze()
        self.assertAlmostEqual(
            self.mri.slice1.phan_center.x, known_phan_center.x, delta=0.7
        )
        self.assertAlmostEqual(
            self.mri.slice1.phan_center.y, known_phan_center.y, delta=0.7
        )

    def test_results_data(self):
        self.mri.analyze()
        data = self.mri.results_data()
        self.assertIsInstance(data, ACRMRIResult)
        self.assertEqual(data.num_images, self.mri.num_images)

        # check the additional modules got added
        self.assertIsInstance(data.slice11.rois, dict)

    def test_results_warnings(self):
        self.mri.analyze()
        data = self.mri.results_data()
        self.assertIsInstance(data.warnings, list)
        for w in data.warnings:
            self.assertIn("message", w)
            self.assertIn("category", w)

    def test_echo_number(self):
        """Test analyzing a specific echo number works"""
        path = get_file_from_cloud_test_repo([*TEST_DIR_MR, "AXIAL_DUAL_ECHO.zip"])
        mri1 = ACRMRILarge.from_zip(path)
        mri1.analyze(echo_number=1)
        echo_number_1 = mri1.dicom_stack[0].metadata.EchoNumbers
        path = get_file_from_cloud_test_repo([*TEST_DIR_MR, "AXIAL_DUAL_ECHO.zip"])
        mri2 = ACRMRILarge.from_zip(path)
        mri2.analyze(echo_number=2)
        echo_number_2 = mri2.dicom_stack[0].metadata.EchoNumbers
        self.assertNotEqual(echo_number_1, echo_number_2)

    def test_echo_number_invalid(self):
        path = get_file_from_cloud_test_repo([*TEST_DIR_MR, "AXIAL_DUAL_ECHO.zip"])
        mri = ACRMRILarge.from_zip(path)
        with self.assertRaises(ValueError):
            mri.analyze(echo_number=3)  # only 2 echoes

    def test_echo_number_defaults_to_first(self):
        path = get_file_from_cloud_test_repo([*TEST_DIR_MR, "AXIAL_DUAL_ECHO.zip"])
        mri = ACRMRILarge.from_zip(path)
        self.assertEqual(len({s.metadata.EchoNumbers for s in mri.dicom_stack}), 2)
        mri.analyze(echo_number=None)
        self.assertEqual(mri.dicom_stack[0].metadata.EchoNumbers, "1")

    def test_config_extent_tolerance(self):
        """Small endpoint discrepancies are accepted (RAM-2897)."""
        path = get_file_from_cloud_test_repo([*TEST_DIR_MR, "Config rounding.zip"])
        mri = ACRMRILarge.from_zip(path)
        self.assertTrue(mri._ensure_physical_scan_extent())

    def test_error_if_from_demo(self):
        with self.assertRaises(NotImplementedError):
            ACRMRILarge.from_demo_image()


class TestACRMRMediumScanExtent(CloudFileMixin, TestCase):
    dir_path = TEST_DIR_MR
    file_name = "ACR-MRI-orientation-tilt.zip"
    memory_efficient_mode = False

    def setUp(self):
        self.mri = ACRMRIMedium.from_zip(
            self.get_filename(), memory_efficient_mode=self.memory_efficient_mode
        )

    def test_analyze(self):
        """The original tilted stack analyzes without an extent error (RAM-6365)."""
        self.mri.analyze()
        self.assertEqual(len(self.mri.dicom_stack), 11)

    def test_results_data(self):
        self.mri.analyze()
        data = self.mri.results_data()
        self.assertIsInstance(data, ACRMRIResult)
        self.assertEqual(data.num_images, 11)

    def test_module_slices(self):
        self.mri.analyze()
        self.assertEqual(self.mri.slice1.slice_num, 0)
        self.assertEqual(self.mri.slice11.slice_num, 10)

    def test_orientation_unchanged(self):
        orientations = [
            tuple(metadata.ImageOrientationPatient)
            for metadata in self.mri.dicom_stack.metadatas
        ]
        np.testing.assert_allclose(orientations, [[1, 0, 0, 0, 0.99998, -0.00623]] * 11)
        self.mri.analyze()
        self.assertEqual(
            orientations,
            [
                tuple(metadata.ImageOrientationPatient)
                for metadata in self.mri.dicom_stack.metadatas
            ],
        )

    def test_missing_terminal_slice(self):
        del self.mri.dicom_stack[-1]
        del self.mri.dicom_stack.metadatas[-1]
        with self.assertRaisesRegex(ValueError, "physical scan extent"):
            self.mri.analyze()


class TestACRMRMediumScanExtentLazy(TestACRMRMediumScanExtent):
    memory_efficient_mode = True


class TestMRMediumUniformityModule(TestCase):
    @staticmethod
    def piu_passed(tesla: float, piu: float) -> bool:
        module = object.__new__(MRMediumUniformityModule)
        module.tesla = tesla
        with patch.object(
            MRMediumUniformityModule,
            "percent_image_uniformity",
            new_callable=PropertyMock,
            return_value=piu,
        ):
            return module.piu_passed

    def test_piu_threshold_below_3_tesla(self):
        self.assertFalse(self.piu_passed(tesla=1.5, piu=90))
        self.assertTrue(self.piu_passed(tesla=1.5, piu=90.01))

    def test_piu_threshold_at_or_above_3_tesla(self):
        for tesla in (3, 7):
            with self.subTest(tesla=tesla):
                self.assertFalse(self.piu_passed(tesla=tesla, piu=85))
                self.assertTrue(self.piu_passed(tesla=tesla, piu=85.01))


class TestMRPlottingSaving(TestCase):
    @classmethod
    def setUpClass(cls):
        path = get_file_from_cloud_test_repo([*TEST_DIR_MR, "GE 3T.zip"])
        cls.mri = ACRMRILarge.from_zip(path)
        cls.mri.analyze()

    @classmethod
    def tearDownClass(cls):
        plt.close("all")
        del cls.mri

    def test_plot_images(self):
        """Test that saving an image does something."""
        save_file(self.mri.plot_images)

    def test_save_images(self):
        """Test that saving an image does something."""
        save_file(self.mri.save_images, to_single_file=False)

    def test_subimages_errors(self):
        """We don't use subimages here. easier to pass as a list of figs"""
        with self.assertRaises(NotImplementedError):
            self.mri.plot_analyzed_subimage("sr")
        with self.assertRaises(NotImplementedError):
            self.mri.save_analyzed_subimage("sr")

    def test_set_figure_size(self):
        self.mri.plot_analyzed_image(figsize=(8, 13))
        fig = plt.gcf()
        self.assertEqual(fig.bbox_inches.height, 13)
        self.assertEqual(fig.bbox_inches.width, 8)

    def test_save_images_directory_none_uses_cwd(self):
        original_cwd = Path.cwd()
        with TemporaryDirectory() as tmpdir:
            try:
                os.chdir(tmpdir)
                paths = self.mri.save_images(directory=None)
            finally:
                os.chdir(original_cwd)
            self.assertEqual(len(paths), len(self.mri.plot_images(show=False)))
            for path in paths:
                self.assertIsInstance(path, Path)
                self.assertTrue(path.exists())
                self.assertEqual(path.parent, Path(tmpdir).absolute())


class TestACRMRIQuaac(QuaacTestBase, CloudFileMixin, TestCase):
    dir_path = ["ACR", "MRI"]
    file_name = "T1-Single.zip"

    def quaac_instance(self):
        filename = self.get_filename()
        ct = ACRMRILarge.from_zip(filename)
        ct.analyze()
        return ct


class ACRMRMixin(CloudFileMixin):
    klass = ACRMRILarge
    dir_path = ["ACR", "MRI"]
    check_uid: bool = True
    phantom_roll: float = 0
    row_mtf_50: float
    col_mtf_50: float
    slice_thickness: float
    slice1_shift: float
    slice11_shift: float
    psg: float
    geometric_profile_lengths: None | dict = None
    localizer_profile_lengths: None | dict = None
    low_contrast_score: None | int = None
    low_contrast_score_per_slice: None | dict = None
    results: list[str] = []
    x_adjustment: float = 0
    y_adjustment: float = 0
    angle_adjustment: float = 0
    roi_size_factor: float = 1
    scaling_factor: float = 1

    @classmethod
    def setUpClass(cls):
        filename = cls.get_filename()
        cls.mri = cls.klass.from_zip(
            filename, memory_efficient_mode=True, check_uid=cls.check_uid
        )
        cls.mri.analyze(
            x_adjustment=cls.x_adjustment,
            y_adjustment=cls.y_adjustment,
            angle_adjustment=cls.angle_adjustment,
            roi_size_factor=cls.roi_size_factor,
            scaling_factor=cls.scaling_factor,
        )

    @classmethod
    def tearDownClass(cls):
        plt.close("all")
        del cls.mri
        super().tearDownClass()

    def test_roll(self):
        self.assertAlmostEqual(self.mri.catphan_roll, self.phantom_roll, delta=0.3)

    def test_mtf(self):
        self.assertAlmostEqual(
            self.mri.slice1.row_mtf.relative_resolution(50), self.row_mtf_50, delta=0.1
        )
        self.assertAlmostEqual(
            self.mri.slice1.col_mtf.relative_resolution(50), self.col_mtf_50, delta=0.1
        )

    def test_slice_thickness(self):
        print(self.mri.slice1.measured_slice_thickness_mm)
        print(self.mri.slice1.thickness_rois["Top"].wire_fwhm)
        print(self.mri.slice1.thickness_rois["Bottom"].wire_fwhm)
        print(self.mri.slice1.mm_per_pixel)
        self.assertAlmostEqual(
            self.mri.slice1.measured_slice_thickness_mm, self.slice_thickness, delta=0.5
        )

    def test_slice1_shift(self):
        self.assertAlmostEqual(
            self.mri.slice1.slice_shift_mm, self.slice1_shift, delta=0.2
        )

    def test_slice11_shift(self):
        self.assertAlmostEqual(
            self.mri.slice11.slice_shift_mm, self.slice11_shift, delta=0.2
        )

    def test_psg(self):
        self.assertAlmostEqual(self.mri.uniformity_module.psg, self.psg, delta=0.3)

    def test_geometric_profile_lengths(self):
        if self.geometric_profile_lengths is None:
            self.skipTest("geometric_profile_lengths not available")
        results = self.mri.results_data()
        for name, length in self.geometric_profile_lengths.items():
            self.assertAlmostEqual(
                results.geometric_distortion_module.profiles[name]["width (mm)"],
                length,
                delta=0.05,
            )

    def test_localizer_profile_lengths(self):
        if self.localizer_profile_lengths is None:
            self.skipTest("localizer_profile_lengths not available")
        results = self.mri.results_data()
        for name, length in self.localizer_profile_lengths.items():
            self.assertAlmostEqual(
                results.sagittal_localizer_module.profiles[name]["width (mm)"],
                length,
                delta=0.05,
            )

    def test_low_contrast(self):
        if self.low_contrast_score is None:
            self.skipTest("low_contrast_score not available")
        results = self.mri.results_data()
        score = results.low_contrast_multi_slice_module.score
        self.assertEqual(score, self.low_contrast_score)

    def test_low_contrast_scores(self):
        if self.low_contrast_score_per_slice is None:
            self.skipTest("low_contrast_score_per_slice not available")

        low_contrast_multi_slice_module = (
            self.mri.results_data().low_contrast_multi_slice_module
        )
        low_contrast_rois = low_contrast_multi_slice_module.low_contrast_rois

        for key, value in self.low_contrast_score_per_slice.items():
            if key not in low_contrast_rois:
                continue

            expected_score = value
            actual_score = low_contrast_rois[key].score
            self.assertEqual(expected_score, actual_score)

    def test_results(self):
        results = self.mri.results()
        txt = "ACR MRI "
        txt += "Large" if self.klass == ACRMRILarge else "Medium"
        txt += " Results"
        self.assertIn(txt, results)

    @skip("For debugging purposes")
    def test_plotly_analyzed_images(self):
        self.mri.plotly_analyzed_images()

    @skip("For debugging purposes")
    def test_visibility(self):
        visibility = list()
        contrast = list()
        std = list()
        for sl in self.mri.low_contrast_multi_slice.slices.values():
            visibility.append(
                np.array([[r.visibility for r in v] for k, v in sl.rois.items()])
            )
            contrast.append(
                np.array([[r.contrast for r in v] for k, v in sl.rois.items()])
            )
            std.append(np.array([[r.std for r in v] for k, v in sl.rois.items()]))

        fig, axs = plt.subplots(2, 2)
        axs = axs.ravel()
        x = np.arange(10)  # the label locations
        width = 0.25  # the width of the bars
        for idx, (ax, d) in enumerate(zip(axs, visibility)):
            multiplier = 0
            for roi in np.transpose(d):
                offset = width * multiplier
                ax.bar(x + offset, roi, width)
                multiplier += 1
            # ax.set_ylim([0, 1.1 * np.max(visibility)])
            ax.set_title(list(self.mri.low_contrast_multi_slice.slices.keys())[idx])
        fig.suptitle("visibility")
        plt.show()

        fig, axs = plt.subplots(2, 2)
        axs = axs.ravel()
        x = np.arange(10)  # the label locations
        width = 0.25  # the width of the bars
        for idx, (ax, d) in enumerate(zip(axs, contrast)):
            multiplier = 0
            for roi in np.transpose(d):
                offset = width * multiplier
                ax.bar(x + offset, roi, width)
                multiplier += 1
            ax.set_ylim([0, 1.1 * np.max(contrast)])
            ax.set_title(list(self.mri.low_contrast_multi_slice.slices.keys())[idx])
        fig.suptitle("contrast")
        plt.show()

        fig, axs = plt.subplots(2, 2)
        axs = axs.ravel()
        x = np.arange(10)  # the label locations
        width = 0.25  # the width of the bars
        for idx, (ax, d) in enumerate(zip(axs, std)):
            multiplier = 0
            for roi in np.transpose(d):
                offset = width * multiplier
                ax.bar(x + offset, roi, width)
                multiplier += 1
            ax.set_ylim([0, 1.1 * np.max(std)])
            ax.set_title(list(self.mri.low_contrast_multi_slice.slices.keys())[idx])
        fig.suptitle("std")
        plt.show()


class ACRT1Single(ACRMRMixin, PlotlyTestMixin, TestCase):
    file_name = "T1-Single.zip"
    row_mtf_50 = 1.061
    col_mtf_50 = 0.96
    phantom_roll = -0.5
    slice_thickness = 5
    slice1_shift = -1
    slice11_shift = 0
    psg = 0.3
    low_contrast_score = 25
    low_contrast_score_per_slice = {
        "slice_8": 2,
        "slice_9": 8,
        "slice_10": 8,
        "slice_11": 7,
    }
    num_figs = 10
    fig_data = {
        0: {"title": "Slice 1 (Thickness, Offset, Resolution)", "num_traces": 13},
        1: {"title": "Geometric Distortion", "num_traces": 5},
        9: {
            "title": "Relative MTF",
            "num_traces": 4,
            "x_label": "Line pairs / mm",
            "y_label": "Relative MTF",
        },
    }

    def setUp(self) -> None:
        self.instance = self.mri


class ACRDualEcho(ACRMRMixin, TestCase):
    file_name = "AXIAL_DUAL_ECHO.zip"
    row_mtf_50 = 0.96
    col_mtf_50 = 0.96
    phantom_roll = -0.2
    slice_thickness = 5
    slice1_shift = -1
    slice11_shift = 0
    psg = 0.3


class ACRDualEcho2(ACRMRMixin, TestCase):
    file_name = "AXIAL_DUAL_ECHO.zip"
    row_mtf_50 = 0.96
    col_mtf_50 = 0.96
    phantom_roll = -0.3
    slice_thickness = 4.4
    slice1_shift = -1
    slice11_shift = 0
    psg = 0.3

    @classmethod
    def setUpClass(cls):
        filename = cls.get_filename()
        cls.mri = ACRMRILarge.from_zip(filename)
        cls.mri.analyze(echo_number=2)


class ACRUVMSliceLocation(ACRMRMixin, TestCase):
    """Test that the image patient position is the primary measurement of slice location."""

    file_name = "UVM_slice_location_mismatch.zip"
    row_mtf_50 = 0.96
    col_mtf_50 = 0.96
    phantom_roll = 0
    slice_thickness = 4.5
    slice1_shift = 0.5
    slice11_shift = 2
    psg = 0.3


class ACRGE3T(ACRMRMixin, TestCase):
    file_name = "GE 3T.zip"
    row_mtf_50 = 1.065
    col_mtf_50 = 0.96
    phantom_roll = -0.3
    slice_thickness = 5
    slice1_shift = 0
    slice11_shift = 1.5
    psg = 0.3
    low_contrast_score = 7


@skip("The ROI's need to be corrected, see RAM-4869")
class ACRGEROIOffsetsApplied(ACRGE3T):
    # crazy shifts to create a unique set of results that's sensitive to changes
    x_adjustment = 1
    y_adjustment = -2
    angle_adjustment = 5
    roi_size_factor = 1.2
    scaling_factor = 1.02
    slice1_shift = 3.9
    slice11_shift = 5.86
    col_mtf_50 = 1.06
    phantom_roll = 2.83


class ACRGE3TOffset(ACRGE3T):
    """Shift the phantom over by several pixels to ensure no row/col algorithm issues

    Unfortunately, I can't move them that far because the FOV is very tight
    """

    @classmethod
    def setUpClass(cls):
        filename = cls.get_filename()
        cls.mri = ACRMRILarge.from_zip(filename)
        for img in cls.mri.dicom_stack:
            img.roll(direction="x", amount=5)
        cls.mri.analyze()


class ACRGE3TRotated(ACRGE3T):
    """Rotate the phantom over by a bit. Sadly, this does mess up the algorithm slightly as
    many ROIs are rectangles and cannot be truly rotated by the determined roll.
    Adding this test so for constancy but also so that in the future if the
    ROI analysis is improved this test can be fixed.
    """

    phantom_roll = -0.4
    slice_thickness = 4.8  # induced rotation does change this a bit. See above.
    low_contrast_score = 10
    row_mtf_50 = 0.889  # induced rotation makes the second MTF roi just barely below 50%, making this catch on a different step

    @classmethod
    def setUpClass(cls):
        filename = cls.get_filename()
        cls.mri = ACRMRILarge.from_zip(filename)
        for img in cls.mri.dicom_stack:
            img.array = ndimage.rotate(img.array, angle=0.5, mode="nearest")
        cls.mri.analyze()


class ACRBadProfile(ACRMRMixin, TestCase):
    """This dataset was causing long_profile errors due to the profile not
    being a true profile w/ low values at the edges.

    There are also other issues going on (different geometry module).
    The only point here is to test the long profile error."""

    file_name = "Config rounding.zip"
    row_mtf_50 = 0.96
    col_mtf_50 = 0.96
    phantom_roll = 0
    slice_thickness = 4.2
    slice1_shift = 1.5
    slice11_shift = 1.95
    psg = 0.3


class ACRMRIUnfilled(ACRMRMixin, TestCase):
    # a phantom with significant air bubbles and also a rotation
    # results aren't great, but are provided for benchmarking
    file_name = "Sola.zip"
    row_mtf_50 = 1.04
    col_mtf_50 = 1.02
    slice_thickness = 5.2
    slice1_shift = -0.5
    slice11_shift = 1.5
    psg = 0.1
    y_adjustment = -2


class ACRMRNewHollowPhantom1(ACRMRMixin, TestCase):
    file_name = "Sola-PhantomJune2019_1.zip"
    row_mtf_50 = 1.08
    col_mtf_50 = 1.10
    slice_thickness = 4.90
    slice1_shift = 0.0
    slice11_shift = 0.49
    psg = 0.07
    geometric_profile_lengths = {
        "horizontal": 189.45,
        "vertical": 190.43,
        "negative diagonal": 189.70,
        "positive diagonal": 192.38,
    }


class ACRMRNewHollowPhantom2(ACRMRMixin, TestCase):
    file_name = "Sola-PhantomJune2019_2.zip"
    row_mtf_50 = 1.06
    col_mtf_50 = 1.06
    slice_thickness = 5.33
    slice1_shift = 0.0
    slice11_shift = 0.49
    psg = 0.12
    geometric_profile_lengths = {
        "horizontal": 190.43,
        "vertical": 191.41,
        "negative diagonal": 190.99,
        "positive diagonal": 191.19,
    }


class ACRMRSagittal(ACRMRMixin, TestCase):
    file_name = "ACR MR Sagittal.zip"
    check_uid = False
    row_mtf_50 = 1.04
    col_mtf_50 = 0.984
    slice_thickness = 5.29
    slice1_shift = -0.98
    slice11_shift = 0.98
    psg = 0.11
    phantom_roll = -0.84
    localizer_profile_lengths = {
        "ROI1": 149.41,
        "ROI2": 148.44,
        "ROI3": 148.44,
        "ROI4": 148.44,
    }


#########################
# ACR MR Medium,  see RAM-5603
# Only centered datasets are in scope.


class ACRMRMediumT1(ACRMRMixin, TestCase):
    klass = ACRMRIMedium
    file_name = "ACR_MR_Medium_2_AX_T1.zip"
    slice1_shift = 1.46
    slice11_shift = 1.95
    row_mtf_50 = 0.96
    col_mtf_50 = 0.96
    slice_thickness = 4.74
    psg = 0.055
    phantom_roll = 0.38
    low_contrast_score = 18


class ACRMRMediumT2(ACRMRMixin, TestCase):
    klass = ACRMRIMedium
    file_name = "ACR_MR_Medium_2_AX_T2.zip"
    slice1_shift = 1.46
    slice11_shift = 1.95
    row_mtf_50 = 0.95
    col_mtf_50 = 0.97
    slice_thickness = 4.76
    psg = 0.065
    phantom_roll = 0.41
    low_contrast_score = 20


class TestACRMRMediumSagittal(CloudFileMixin, TestCase):
    dir_path = ["ACR", "MRI"]

    def test_separate_sagittal_series(self):
        axial_file = get_file_from_cloud_test_repo(
            [*self.dir_path, "ACR_MR_Medium_2_AX_T2.zip"]
        )
        sagittal_file = get_file_from_cloud_test_repo(
            [*self.dir_path, "ACR_MR_Medium_2_SAG_T1.zip"]
        )
        with TemporaryDirectory() as tmpdir:
            for zip_file in (axial_file, sagittal_file):
                destination = Path(tmpdir) / Path(zip_file).stem
                with zipfile.ZipFile(zip_file) as zf:
                    zf.extractall(destination)
            mri = ACRMRIMedium(tmpdir, memory_efficient_mode=True, check_uid=False)
            mri.analyze()

        self.assertTrue(mri.has_sagittal_module)
        self.assertIn("ACR MRI Medium Results", mri.results())


class ACRMRSagittal2(ACRMRMixin, TestCase):
    # RAM-5749
    file_name = "RAM-5749 ACR MR Sag.zip"
    check_uid = False
    row_mtf_50 = 0.721
    col_mtf_50 = 0.855
    slice_thickness = 0.98
    slice1_shift = -0.49
    slice11_shift = 0.0
    psg = 0.01
    phantom_roll = 2.08
    localizer_profile_lengths = {
        "ROI1": 148.44,
        "ROI2": 149.42,
        "ROI3": 149.42,
        "ROI4": 149.42,
    }
