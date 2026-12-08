import copy
import io
import json
import math
import os
import shutil
import tempfile
import unittest
import zipfile
from builtins import ValueError
from pathlib import Path
from unittest import TestCase

import matplotlib.pyplot as plt
import numpy as np
import PIL.Image
import pydicom
from numpy.testing import assert_array_almost_equal
from parameterized import parameterized
from pydicom import Dataset
from pydicom.uid import UID

from pylinac import settings
from pylinac.core import image
from pylinac.core.array_utils import create_dicom_files_from_3d_array
from pylinac.core.geometry import Point
from pylinac.core.image import (
    XIM,
    ArrayImage,
    DicomImage,
    DicomImageStack,
    FileImage,
    LazyDicomImageStack,
    LazyZipDicomImageStack,
    LinacDicomImage,
    _render_zoomed_window,
    _rescale_dicom_values,
    _unscale_dicom_values,
    equate_images,
    load,
    tiff_to_dicom,
)
from pylinac.core.io import TemporaryZipDirectory
from pylinac.metrics.image import GlobalSizedFieldLocator
from tests_basic.utils import (
    get_file_from_cloud_test_repo,
    get_folder_from_cloud_repo,
    save_file,
)

bad_tif_path_list = ["Winston-Lutz", "AQA_A_03082023.tif"]
tif_path_list = ["Starshot", "Starshot-1.tif"]
png_path_list = ["Starshot", "Starshot-1.png"]
dcm_path_list = ["VMAT", "DRGSdmlc-105-example.dcm"]
as500_path_list = ["picket_fence", "AS500#5.dcm"]
xim_path_list = ["ximdcmtest.xim"]
xim_dcm_path_list = ["ximdcmtest.dcm"]
dcm_url = "https://storage.googleapis.com/pylinac_demo_files/EPID-PF-LR.dcm"


class TestFromMultiples(TestCase):

    @classmethod
    def setUpClass(cls) -> None:
        cls.dcm_path = get_file_from_cloud_test_repo(dcm_path_list)
        cls.tif_path = get_file_from_cloud_test_repo(tif_path_list)

    def test_from_multiples(self):
        """Test that loading multiple images works"""
        paths = [self.dcm_path, self.dcm_path, self.dcm_path]
        img = image.load_multiples(paths)
        self.assertIsInstance(img, DicomImage)

    def test_different_sizes_fails(self):
        """Different-sized images can't be superimposed"""
        paths = [self.dcm_path, self.tif_path]
        with self.assertRaises(ValueError):
            image.load_multiples(paths)

    def test_round_trip_via_temp_file(self):
        """Test that loading multiple images works"""
        paths = [self.dcm_path, self.dcm_path]
        img = image.load_multiples(paths)
        with tempfile.NamedTemporaryFile(delete=False) as tf:
            img.save(tf.name)
            # shouldn't raise
            img_cropped = image.load(tf.name)
        self.assertEqual(img.shape, img_cropped.shape)

    def test_round_trip_via_stream(self):
        """Test that loading multiple images works"""
        paths = [self.dcm_path, self.dcm_path]
        img = image.load_multiples(paths)
        with io.BytesIO() as stream:
            img.save(stream)
            stream.seek(0)
            # shouldn't raise
            img_cropped = image.load(stream)
        self.assertEqual(img.shape, img_cropped.shape)

    def test_max_stays_same(self):
        """Test the max value of the image stays the same when using max method"""
        paths = [self.dcm_path, self.dcm_path]
        img = image.load_multiples(paths, method="max", stretch_each=False)
        self.assertEqual(np.max(image.load(self.dcm_path).array), np.max(img.array))

    def test_max_goes_to_1_with_stretch(self):
        """Test the max value of the image goes to 1 when using max method and stretch"""
        paths = [self.dcm_path, self.dcm_path]
        img = image.load_multiples(paths, method="max", stretch_each=True)
        self.assertEqual(np.max(img.array), 1)

    def test_rescale_to_int16_max_stretch_true(self):
        """Test that loading multiple images works"""
        paths = [self.dcm_path, self.dcm_path]
        img = image.load_multiples(
            paths, stretch_each=True, method="max"
        )  # will cause a value >1
        with io.BytesIO() as stream:
            img.save(stream)  # converts back to uint16, unscaled
            stream.seek(0)
            img_cropped = image.load(stream, raw_pixels=True)  # load unscaled
        self.assertEqual(np.max(img_cropped.array), 65535)  # max of uint16

    def test_rescale_to_int16_max_stretch_false(self):
        """Test that loading multiple images works"""
        paths = [self.dcm_path, self.dcm_path]
        img = image.load_multiples(
            paths, stretch_each=False, method="max"
        )  # will still be a float array.
        with io.BytesIO() as stream:
            img.save(stream)  # converts back to uint16, unscaled
            stream.seek(0)
            img_cropped = image.load(stream, raw_pixels=True)  # load unscaled
        self.assertEqual(np.max(img_cropped.array), 65535)  # max of uint16


class TestDICOMScaling(TestCase):
    def test_scale_raw_pixels_doesnt_change_array(self):
        """Test that loading a dicom with raw_pixels=True doesn't change the array"""
        ds = pydicom.dcmread(get_file_from_cloud_test_repo(dcm_path_list))
        array = _rescale_dicom_values(
            ds.pixel_array, ds, raw_pixels=True, invert_pixels=None
        )
        assert np.array_equal(ds.pixel_array, array)

    def test_scale_no_tags_do_nothing(self):
        ds = pydicom.Dataset()
        ds.SOPClassUID = UID("1.2.840.122332")  # junk UID; not a real image type
        array = np.zeros((3, 3))
        array[0, 0] = 100
        scaled_array = _rescale_dicom_values(
            array, ds, raw_pixels=False, invert_pixels=None
        )
        assert np.array_equal(array, scaled_array)

    def test_scale_mr_image(self):
        """Test loading a dicom with MR storage without rescale slope or intercept tags"""
        dcm_path = get_file_from_cloud_test_repo(["ACR", "MRI", "GE - 3T", "IM_0001"])
        ds = pydicom.dcmread(dcm_path)
        array = _rescale_dicom_values(
            ds.pixel_array, ds, raw_pixels=False, invert_pixels=None
        )
        assert np.array_equal(ds.pixel_array, array)

    def test_scale_ct_image(self):
        """Test loading a CT Image where we are guaranteed to have rescale slope and intercept tags"""
        dcm_path = get_file_from_cloud_test_repo(
            ["CBCT", "CatPhan_504", "Case3_Philips_1mm", "1mm", "EE035381"]
        )
        ds = pydicom.dcmread(dcm_path)
        scaled_array = _rescale_dicom_values(
            ds.pixel_array, ds, raw_pixels=False, invert_pixels=None
        )
        manually_scaled_array = ds.RescaleSlope * ds.pixel_array + ds.RescaleIntercept
        assert np.array_equal(manually_scaled_array, scaled_array)

    def test_scale_image_inversion_pixel_intensity_relationship_sign_equals_1(self):
        ds = pydicom.Dataset()
        ds.RescaleSlope = 1
        ds.RescaleIntercept = -1000
        ds.PixelIntensityRelationshipSign = 1
        ds.SOPClassUID = UID("1.2.840.122332")  # junk UID; not a real image type
        array = np.ones((3, 3))
        array[0, 0] = 100
        forced_inversion_array = _rescale_dicom_values(
            array, ds, raw_pixels=False, invert_pixels=True
        )
        forced_non_inversion_array = _rescale_dicom_values(
            array, ds, raw_pixels=False, invert_pixels=False
        )
        auto_inversion_array = _rescale_dicom_values(
            array, ds, raw_pixels=False, invert_pixels=None
        )
        assert not np.array_equal(forced_inversion_array, auto_inversion_array)
        assert np.array_equal(forced_non_inversion_array, auto_inversion_array)

    def test_scale_image_inversion_pixel_intensity_relationship_sign_equals_minus_1(
        self,
    ):
        ds = pydicom.Dataset()
        ds.RescaleSlope = 1
        ds.RescaleIntercept = -1000
        ds.PixelIntensityRelationshipSign = -1
        ds.SOPClassUID = UID("1.2.840.122332")  # junk UID; not a real image type
        array = np.ones((3, 3))
        array[0, 0] = 100
        forced_inversion_array = _rescale_dicom_values(
            array, ds, raw_pixels=False, invert_pixels=True
        )
        forced_non_inversion_array = _rescale_dicom_values(
            array, ds, raw_pixels=False, invert_pixels=False
        )
        auto_inversion_array = _rescale_dicom_values(
            array, ds, raw_pixels=False, invert_pixels=None
        )
        assert np.array_equal(forced_inversion_array, auto_inversion_array)
        assert not np.array_equal(forced_non_inversion_array, auto_inversion_array)

    @parameterized.expand(
        [
            # arrays where the min + max go over the dtype max
            (np.array([200, 250], dtype=np.uint8),),
            (np.array([60_000, 60_000], dtype=np.uint16),),
            (np.array([2**31 - 100, 2**31 - 1], dtype=np.int32),),
            (np.array([120, 127], dtype=np.int8),),
        ]
    )
    def test_no_overflow_when_inverting(self, array: np.ndarray):
        """Ensure that when scaling we do not cause an overflow error."""
        ds = Dataset()  # dummy w/o tags so no rescaling done
        old_settings = np.seterr(all="raise")
        # shouldn't raise OverflowError
        inverted_array = _rescale_dicom_values(
            array, ds, invert_pixels=True, raw_pixels=False
        )
        # restore old behavior
        np.seterr(**old_settings)
        self.assertEqual(inverted_array[0], array[1])
        self.assertEqual(inverted_array[1], array[0])


class TestDICOMUnscaling(TestCase):
    def test_unscale_raw_pixels_doesnt_change_array(self):
        """Test when we unscale the image that the values are the same"""
        ds = pydicom.dcmread(get_file_from_cloud_test_repo(dcm_path_list))
        array = _unscale_dicom_values(
            ds.pixel_array, ds, raw_pixels=True, invert_pixels=None
        )
        assert np.array_equal(ds.pixel_array, array)

    def test_unscale_no_tags_do_nothing(self):
        ds = pydicom.Dataset()
        ds.SOPClassUID = UID("1.2.840.122332")  # junk UID; not a real image type
        original_array = np.zeros((3, 3), dtype=np.uint16)
        original_array[0, 0] = 100
        scaled_array = _rescale_dicom_values(
            original_array, ds, raw_pixels=False, invert_pixels=None
        )
        assert np.array_equal(original_array, scaled_array)

    def test_unscale_mr_image(self):
        dcm_path = get_file_from_cloud_test_repo(["ACR", "MRI", "GE - 3T", "IM_0001"])
        ds = pydicom.dcmread(dcm_path)
        array = _unscale_dicom_values(
            ds.pixel_array, ds, raw_pixels=False, invert_pixels=None
        )
        assert np.array_equal(ds.pixel_array, array)

    def test_unscale_ct_image(self):
        """Test an older CT Image where we are guaranteed to have rescale slope and intercept tags"""
        dcm_path = get_file_from_cloud_test_repo(
            ["CBCT", "CatPhan_504", "Case3_Philips_1mm", "1mm", "EE035381"]
        )
        ds = pydicom.dcmread(dcm_path)
        original_array = ds.pixel_array
        scaled_array = _rescale_dicom_values(
            ds.pixel_array, ds, raw_pixels=False, invert_pixels=None
        )
        unscaled_array = _unscale_dicom_values(
            scaled_array, ds, raw_pixels=False, invert_pixels=None
        )
        assert np.array_equal(original_array, unscaled_array)

    def test_unscale_image_inversion_pixel_intensity_relationship_sign_equals_1(self):
        ds = pydicom.Dataset()
        ds.RescaleSlope = 1
        ds.RescaleIntercept = -1000
        ds.PixelIntensityRelationshipSign = 1
        ds.SOPClassUID = UID("1.2.840.122332")  # junk UID; not a real image type
        array = np.ones((3, 3))
        array[0, 0] = 100
        scaled_array = _rescale_dicom_values(
            array, ds, raw_pixels=False, invert_pixels=True
        )
        unscaled_array = _unscale_dicom_values(
            scaled_array, ds, raw_pixels=False, invert_pixels=True
        )
        assert np.array_equal(array, unscaled_array)

    def test_unscale_image_inversion_pixel_intensity_relationship_sign_equals_minus_1(
        self,
    ):
        ds = pydicom.Dataset()
        ds.RescaleSlope = 1
        ds.RescaleIntercept = -1000
        ds.PixelIntensityRelationshipSign = -1
        ds.SOPClassUID = UID("1.2.840.122332")  # junk UID; not a real image type
        array = np.ones((3, 3))
        array[0, 0] = 100
        scaled_array = _rescale_dicom_values(
            array, ds, raw_pixels=False, invert_pixels=None
        )
        unscaled_array = _unscale_dicom_values(
            scaled_array, ds, raw_pixels=False, invert_pixels=None
        )
        assert np.array_equal(array, unscaled_array)


class TestEquateImages(TestCase):
    def test_same_sized_images_work(self):
        """As found here: https://github.com/jrkerns/pylinac/issues/446"""

        gen = np.random.default_rng()
        image1 = load(gen.random((20, 20)), dpi=10)
        image2 = load(gen.random((10, 10)), dpi=5)

        img1, img2 = equate_images(image1, image2)
        self.assertEqual(img1.shape, img2.shape)


class TestLoaders(TestCase):
    """Test the image loading functions."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.dcm_path = get_file_from_cloud_test_repo(dcm_path_list)
        cls.tif_path = get_file_from_cloud_test_repo(tif_path_list)

    def test_load_url(self):
        img = image.load_url(dcm_url)
        self.assertIsInstance(img, DicomImage)

    def test_load_dicom(self):
        img = image.load(self.dcm_path)
        self.assertIsInstance(img, DicomImage)

    def test_load_dicom_from_stream(self):
        img_ref = image.load(self.dcm_path)
        with open(self.dcm_path, "rb") as f:
            p = io.BytesIO(f.read())
            img = image.load(p)
        self.assertIsInstance(img, DicomImage)
        self.assertEqual(img.dpi, img_ref.dpi)

    def test_load_dicom_from_file_object(self):
        img_ref = image.load(self.dcm_path)
        with open(self.dcm_path, "rb") as f:
            img = image.load(f)
        self.assertIsInstance(img, DicomImage)
        self.assertEqual(img.dpi, img_ref.dpi)

    def test_load_file(self):
        img = image.load(self.tif_path)
        self.assertIsInstance(img, FileImage)

    def test_load_file_from_stream(self):
        img_ref = image.load(self.tif_path)
        with open(self.tif_path, "rb") as f:
            p = io.BytesIO(f.read())
            img = image.load(p)
        self.assertIsInstance(img, FileImage)
        self.assertEqual(img.path, "")
        self.assertEqual(img.center, img_ref.center)

    def test_load_file_from_temp_file(self):
        img_ref = image.load(self.tif_path)
        tmp = tempfile.NamedTemporaryFile(delete=False)
        tmp.write(open(self.tif_path, "rb").read())
        img = image.load(tmp)
        self.assertIsInstance(img, FileImage)
        self.assertIsInstance(img.path, str)
        self.assertGreater(len(img.path), 10)  # has temp name
        self.assertEqual(img.center, img_ref.center)

    def test_load_file_from_file_object(self):
        img_ref = image.load(self.tif_path)
        with open(self.tif_path, "rb") as f:
            img = image.load(f)
        self.assertIsInstance(img, FileImage)
        self.assertEqual(img.center, img_ref.center)

    def test_load_array(self):
        arr = np.arange(36).reshape(6, 6)
        img = image.load(arr)
        self.assertIsInstance(img, ArrayImage)

    def test_load_multiples(self):
        paths = [self.dcm_path, self.dcm_path, self.dcm_path]
        img = image.load_multiples(paths)
        self.assertIsInstance(img, DicomImage)

        # test non-superimposable images
        paths = [self.dcm_path, self.tif_path]
        with self.assertRaises(ValueError):
            image.load_multiples(paths)

    def test_load_multiples_custom_loader(self):
        """Use a custom loader to load multiple images"""
        paths = [self.dcm_path, self.dcm_path, self.dcm_path]
        img = image.load_multiples(paths, loader=image.LinacDicomImage)
        self.assertIsInstance(img, image.LinacDicomImage)

    def test_nonsense(self):
        with self.assertRaises(FileNotFoundError):
            image.load("blahblah")

    def test_is_image(self):
        self.assertTrue(image.is_image(self.dcm_path))
        # not an image
        self.assertFalse(
            image.is_image(
                get_file_from_cloud_test_repo(["mlc_logs", "dlogs", "Adlog1.dlg"])
            )
        )


class TestBaseImage(TestCase):
    """Test the basic methods of BaseImage. Since it's a semi-abstract class, its subclasses (DicomImage,
    ArrayImage, and FileImage) are tested."""

    def setUp(self):
        self.img = image.load(get_file_from_cloud_test_repo(tif_path_list))
        self.dcm = image.load(get_file_from_cloud_test_repo(dcm_path_list))
        array = np.arange(42).reshape(6, 7)
        self.arr = image.load(array)

    @parameterized.expand([15, 0])
    def test_crop(self, crop):
        """Remove the edges from a pixel array."""
        orig_shape = self.img.shape
        orig_dpi = self.img.dpi
        self.img.crop(crop)
        new_shape = self.img.shape
        new_dpi = self.img.dpi
        self.assertEqual(new_shape[0] + crop * 2, orig_shape[0])
        # ensure original metadata is still the same
        self.assertEqual(new_dpi, orig_dpi)

    def test_crop_must_be_positive(self):
        """Crop must be manifestly positive"""
        crop = -1
        with self.assertRaises(ValueError):
            self.img.crop(crop)

    def test_crop_too_large(self):
        """Crop must be less than half the image size"""
        crop = 1000
        with self.assertRaises(ValueError):
            self.img.crop(crop)

    def test_filter(self):
        # test integer filter size
        filter_size = 3
        self.arr.filter(filter_size)
        self.assertEqual(self.arr.array[0, 0], 1)
        # test float filter size
        filter_size = 0.03
        self.arr.filter(filter_size)
        # test using invalid float value
        self.assertRaises(ValueError, self.img.filter, 1.1)
        # test using a gaussian filter
        self.arr.filter(kind="gaussian")

    def test_ground(self):
        old_min_val = copy.copy(self.dcm.array.min())
        ground_val = self.dcm.ground()
        self.assertEqual(old_min_val, ground_val)
        # test that array was also changed
        self.assertAlmostEqual(self.dcm.array.min(), 0)

    def test_invert(self):
        self.img.invert()
        self.dcm.invert()
        self.arr.invert()

    def test_dist2edge_min(self):
        dist = self.arr.dist2edge_min(Point(1, 3))
        self.assertEqual(dist, 1)

        dist = self.arr.dist2edge_min((1, 3))
        self.assertEqual(dist, 1)

    def test_center(self):
        self.assertIsInstance(self.img.center, Point)
        img_known_center = Point(511.5, 1702)
        dcm_known_center = Point(511.5, 383.5)
        self.assertEqual(self.img.center.x, img_known_center.x)
        self.assertEqual(self.dcm.center.y, dcm_known_center.y)

    def test_plot(self):
        self.img.plot()  # shouldn't raise

    def test_cmap_from_settings(self):
        # test the DICOM_COLORMAP setting is respected
        orig_cmap = settings.DICOM_COLORMAP
        ax = self.img.plot()
        self.assertEqual(ax.get_images()[0].get_cmap().name, orig_cmap)
        settings.DICOM_COLORMAP = "viridis"
        ax = self.img.plot()
        self.assertEqual(ax.get_images()[0].get_cmap().name, "viridis")

    def test_roll(self):
        orig_val = self.arr[0, 0]
        self.arr.roll()
        shifted_val = self.arr[0, 1]
        self.assertEqual(orig_val, shifted_val)

    def test_rot90(self):
        orig_val = self.dcm[0, 0]
        self.dcm.rot90()
        shifted_val = self.dcm[-1, 0]
        self.assertEqual(orig_val, shifted_val)

    def test_rotate(self):
        # rotate by 90 because it's easy to test
        # we test where the value was relatively high and
        # ensure it's now low
        orig_val = self.dcm[150, 500]
        self.dcm.rotate(angle=90)
        shifted_val = self.dcm[150, 500]
        self.assertNotAlmostEqual(orig_val, shifted_val, delta=0.2)

    def test_threshold(self):
        # apply high-pass threshold
        orig_val = self.arr[0, 4]
        self.arr.threshold(threshold=10)
        zeroed_val = self.arr[0, 4]
        self.assertNotEqual(orig_val, zeroed_val)
        self.assertEqual(zeroed_val, 0)

        # apply low-pass threshold
        orig_val = self.arr[-1, -1]
        self.arr.threshold(threshold=20, kind="low")
        zeroed_val = self.arr[-1, -1]
        self.assertNotEqual(orig_val, zeroed_val)
        self.assertEqual(zeroed_val, 0)

    @unittest.skip("Skip until overhaul of gamma method to true gamma")
    def test_gamma(self):
        array = np.arange(49).reshape((7, 7))
        ref_img = image.load(array, dpi=1)
        comp_img = image.load(array, dpi=1)
        comp_img.roll(amount=1)
        g_map = ref_img.gamma(comp_img)

        num_passing_pixels = np.nansum(g_map < 1)
        num_calced_pixels = np.nansum(g_map >= 0)
        pass_pct = num_passing_pixels / num_calced_pixels * 100
        average_gamma = np.nanmean(g_map)
        expected_pass_pct = 81
        expected_avg_gamma = 0.87
        self.assertAlmostEqual(pass_pct, expected_pass_pct, delta=1)
        self.assertAlmostEqual(average_gamma, expected_avg_gamma, delta=0.02)


class TestImageWindowHelpers(TestCase):
    def test_render_zoomed_window_within_bounds(self):
        array = np.arange(100).reshape((10, 10))
        fig, ax = plt.subplots()
        window = _render_zoomed_window(
            ax=ax,
            array=array,
            center_x=4,
            center_y=3,
            half_width=2,
            half_height=2,
            cmap="gray",
            vmin=0,
            vmax=99,
            interpolation="none",
        )
        self.assertEqual(window, (2, 6, 1, 5))
        img = ax.images[0]
        self.assertEqual(tuple(img.get_extent()), (2, 6, 5, 1))
        self.assertEqual(ax.get_xlim(), (2.0, 6.0))
        self.assertEqual(ax.get_ylim(), (5.0, 1.0))
        plt.close(fig)

    def test_render_zoomed_window_clamps_to_edges_and_is_non_empty(self):
        array = np.arange(100).reshape((10, 10))
        fig, ax = plt.subplots()
        x0, x1, y0, y1 = _render_zoomed_window(
            ax=ax,
            array=array,
            center_x=-5,
            center_y=20,
            half_width=0,
            half_height=0,
            cmap="gray",
            vmin=0,
            vmax=99,
            interpolation="none",
        )
        self.assertGreaterEqual(x0, 0)
        self.assertLessEqual(x1, array.shape[1])
        self.assertGreaterEqual(y0, 0)
        self.assertLessEqual(y1, array.shape[0])
        self.assertGreater(x1, x0)
        self.assertGreater(y1, y0)
        plt.close(fig)


class TestDicomImage(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dcm_path = get_file_from_cloud_test_repo(dcm_path_list)
        cls.dcm: DicomImage = image.load(cls.dcm_path)

    def test_sid(self):
        self.assertEqual(self.dcm.sid, 1050)

    def test_dpi(self):
        self.assertAlmostEqual(self.dcm.dpi, 68, delta=0.1)

    def test_dpmm(self):
        self.assertAlmostEqual(self.dcm.dpmm, 2.68, delta=0.01)

    def test_cax(self):
        # in the image the 3002,000D tag is [-0.05,1.076,-50]
        # meaning the CAX is at (-0.05, 1.076) from the center (mm) at the panel.
        # We also have to back-correct for the magnification.
        self.assertAlmostEqual(
            self.dcm.cax.distance_to(self.dcm.center),
            math.hypot(-0.05, 1.076) * self.dcm.dpmm * self.dcm.sad / self.dcm.sid,
            delta=0.01,
        )

    def test_cax_returns_center_when_sid_is_missing(self):
        # RAM-5787: missing RTImageSID tag causes self.sid to be None,
        # which previously raised TypeError before the try/except could catch it.
        ds = pydicom.dcmread(self.dcm_path)
        del ds.RTImageSID
        img = DicomImage.from_dataset(ds)
        self.assertEqual(img.cax, img.center)

    def test_save(self):
        save_file(self.dcm.save)

    def test_save_round_trip_has_same_pixel_values(self):
        original_dcm = pydicom.dcmread(self.dcm_path)
        dcm_img = DicomImage(self.dcm_path)
        with io.BytesIO() as stream:
            dcm_img.save(stream)
            stream.seek(0)
            reloaded_dcm = pydicom.dcmread(stream)
        # full array comparison fails due to some rounding,
        # but testing min/max and argmax should be sufficient
        self.assertAlmostEqual(
            reloaded_dcm.pixel_array.max(), original_dcm.pixel_array.max(), places=-1
        )
        self.assertAlmostEqual(
            reloaded_dcm.pixel_array.min(), original_dcm.pixel_array.min(), places=-1
        )
        self.assertEqual(
            reloaded_dcm.pixel_array.argmax(), original_dcm.pixel_array.argmax()
        )

    def test_save_out_of_bounds_values_normalizes(self):
        # this occurs if we add multiple images together and the values go out of bounds
        # causing a bit overflow
        original_dcm = pydicom.dcmread(self.dcm_path)
        dcm_img = DicomImage(self.dcm_path)
        dcm_img.array *= 10e6  # values out of normal bounds of uint16
        with io.BytesIO() as stream, self.assertWarns(UserWarning):
            dcm_img.save(stream)
            stream.seek(0)
            reloaded_dcm = pydicom.dcmread(stream)
        # because values are out of bounds, the values will get stretched
        # and equality cannot be assumed
        # max will be uint16 (original datatype) max
        self.assertAlmostEqual(reloaded_dcm.pixel_array.max(), 65535, places=-1)
        # indices should be the same however.
        self.assertEqual(
            reloaded_dcm.pixel_array.argmax(), original_dcm.pixel_array.argmax()
        )

    def test_manipulation_still_saves_correctly(self):
        dcm = image.load(self.dcm_path)
        original_shape = dcm.shape
        dcm.crop(15)
        with tempfile.NamedTemporaryFile(delete=False) as tf:
            dcm.save(tf.name)
            # shouldn't raise
            dcm_cropped = image.load(tf.name)
        self.assertEqual(
            original_shape[0] - 30, dcm_cropped.shape[0]
        )  # 15 from each side = 2 * 15 = 30
        self.assertEqual(
            original_shape[1] - 30, dcm_cropped.shape[1]
        )  # 15 from each side = 2 * 15 = 30

    def test_raw_pixels_via_load(self):
        dcm_ds = pydicom.dcmread(self.dcm_path)
        dcm_raw = image.load(self.dcm_path, raw_pixels=True)
        assert np.array_equal(dcm_raw.array, dcm_ds.pixel_array)
        # test that the pixels are corrected otherwise
        dcm_corr = image.load(self.dcm_path)
        assert not np.array_equal(dcm_corr.array, dcm_ds.pixel_array)

    def test_z_location_mri(self):
        path = get_file_from_cloud_test_repo(["ACR", "MRI", "GE - 3T", "IM_0008"])
        img: DicomImage = image.load(path)
        self.assertAlmostEqual(img.z_position, -20.2, places=1)

    def test_z_location_ct(self):
        path = get_file_from_cloud_test_repo(
            ["CBCT", "CatPhan_504", "Case3_Philips_1mm", "1mm", "EE035381"]
        )
        img: DicomImage = image.load(path)
        self.assertAlmostEqual(img.z_position, -500.5, places=1)

    def test_z_location_none_for_epid(self):
        """EPID has no z location"""
        with self.assertRaises(AttributeError):
            self.dcm.z_position

    def test_slice_spacing_mri(self):
        path = get_file_from_cloud_test_repo(["ACR", "MRI", "GE - 3T", "IM_0008"])
        img: DicomImage = image.load(path)
        self.assertAlmostEqual(img.slice_spacing, 10, places=1)

    def test_slice_spacing_ct(self):
        path = get_file_from_cloud_test_repo(
            ["CBCT", "CatPhan_504", "Case3_Philips_1mm", "1mm", "EE035381"]
        )
        img: DicomImage = image.load(path)
        self.assertAlmostEqual(img.slice_spacing, 0.5, places=1)

    def test_negative_slice_spacing_ct(self):
        path = get_file_from_cloud_test_repo(
            ["CBCT", "CatPhan_604", "negative_spacing.zip"]
        )
        stack = DicomImageStack.from_zip(path)
        self.assertAlmostEqual(stack[1].slice_spacing, 2, places=1)


class TestXIMImage(TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.temp_path = Path(directory.name)
        self.xim_path = get_file_from_cloud_test_repo(xim_path_list)
        self.xim_dcm_path = get_file_from_cloud_test_repo(xim_dcm_path_list)

    def test_normal_load(self):
        xim = XIM(self.xim_path)
        self.assertIsInstance(xim.array, np.ndarray)
        self.assertEqual(xim.array.shape, (1280, 1280))
        self.assertIsInstance(xim.properties, dict)

    def test_high_diff_files(self):
        """RAM-2414; 2-byte 'diff' sizes were causing XIM to choke. See ticket/PR for more"""
        # shouldn't choke; this file has 1-element switches betwen byte sizes
        XIM(get_file_from_cloud_test_repo(["xim_1_element_diff_switch.xim"]))

        XIM(get_file_from_cloud_test_repo(["xim_2byte_diff.xim"]))

    def test_dont_read_pixels(self):
        xim = XIM(self.xim_path, read_pixels=False)
        with self.assertRaises(AttributeError):
            xim.array
        self.assertIsInstance(xim.properties, dict)

    def test_equivalent_to_dcm(self):
        """The pixel info should be the same between dicom and xim"""
        dcm_img = DicomImage(self.xim_dcm_path)
        xim_img = XIM(self.xim_path)
        assert_array_almost_equal(dcm_img.array, xim_img.array)

    def test_save_png_stream(self):
        xim = XIM(self.xim_path)
        s = io.BytesIO()
        xim.save_as(s, format="png")
        s.seek(0)
        pimg = PIL.Image.open(s)
        png_array = np.asarray(pimg)
        assert_array_almost_equal(png_array, xim.array)

    def test_save_png(self):
        xim = XIM(self.xim_path)
        with tempfile.NamedTemporaryFile(delete=False) as tf:
            xim.save_as(tf, format="png")
            pimg = PIL.Image.open(tf.name)
        png_array = np.asarray(pimg)
        assert_array_almost_equal(png_array, xim.array)
        # make sure the properties were saved
        assert (
            xim.properties["AcquisitionSystemVersion"]
            == pimg.info["AcquisitionSystemVersion"]
        )
        mlc_a = json.loads(pimg.info["MLCLeafsA"])
        self.assertIsInstance(mlc_a, list)

    def test_save_tiff(self):
        xim = XIM(self.xim_path)
        with tempfile.NamedTemporaryFile(delete=False) as tf:
            xim.save_as(tf, format="tiff")
            pimg = PIL.Image.open(tf.name)
        png_array = np.asarray(pimg)
        assert_array_almost_equal(png_array, xim.array)

    def test_overflow(self):
        old_settings = np.geterr()
        # set overflow to cause errors
        # shouldn't raise
        np.seterr(all="raise")
        xim_path = get_file_from_cloud_test_repo(["IsoCal-kV-08.xim"])
        XIM(xim_path)
        # reset to old settings
        np.seterr(**old_settings)

    def test_32bit_image(self):
        xim_path = get_file_from_cloud_test_repo(["xim_uint32.xim"])
        xim = XIM(xim_path)
        self.assertEqual(xim.array.dtype, np.int32)
        self.assertEqual(xim.array.max(), 38822)

    def _make_xim(self, values):
        xim = XIM(self.xim_path)
        xim.array = np.array([values], dtype=np.int32)
        xim.properties = {
            "AcquisitionSystemVersion": "test",
            "MLCLeafsA": np.array([1, 2]),
        }
        return xim

    @parameterized.expand([(None,), ("PNG",), ("png",)])
    def test_png_preserves_integer_values_and_metadata(self, explicit_format):
        xim = self._make_xim([0, 255, 256, 65535])
        original = xim.array.copy()
        path = self.temp_path / "image.PNG"
        xim.save_as(path, format=explicit_format)
        with PIL.Image.open(path) as image:
            np.testing.assert_array_equal(np.asarray(image), xim.array)
            assert image.info["AcquisitionSystemVersion"] == "test"
            assert image.info["MLCLeafsA"] == "[1, 2]"
        assert xim.array.dtype == np.int32
        np.testing.assert_array_equal(xim.array, original)

    def test_png_stream_preserves_values(self):
        xim = self._make_xim([0, 256, 65535])
        stream = io.BytesIO()
        xim.save_as(stream, format="png")
        stream.seek(0)
        with PIL.Image.open(stream) as image:
            np.testing.assert_array_equal(np.asarray(image), xim.array)

    @parameterized.expand([([-1, 0],), ([0, 65536],), ([0, 2147483647],)])
    def test_png_rejects_values_that_would_be_clipped(self, values):
        xim = self._make_xim(values)
        stream = io.BytesIO()
        with self.assertRaisesRegex(ValueError, "Save as TIFF"):
            xim.save_as(stream, format="PNG")
        assert stream.getvalue() == b""

    def test_explicit_tiff_overrides_png_extension_without_losing_values(self):
        xim = self._make_xim([-1, 65536, 2147483647])
        path = self.temp_path / "image.png"
        xim.save_as(path, format="TIFF")
        with PIL.Image.open(path) as image:
            assert image.format == "TIFF"
            np.testing.assert_array_equal(np.asarray(image), xim.array)

    @parameterized.expand([(np.int16,), (np.uint16,), (np.int32,)])
    def test_png_preserves_supported_integer_dtypes(self, dtype):
        xim = self._make_xim(
            [0, 255, 256, np.iinfo(dtype).max if dtype == np.int16 else 65535]
        )
        xim.array = xim.array.astype(dtype)
        original = xim.array.copy()
        stream = io.BytesIO()
        xim.save_as(stream, format="PNG")
        stream.seek(0)
        with PIL.Image.open(stream) as image:
            np.testing.assert_array_equal(np.asarray(image), original)
        assert xim.array.dtype == dtype
        np.testing.assert_array_equal(xim.array, original)

    def test_png_inferred_from_named_stream(self):
        xim = self._make_xim([0, 256, 65535])
        path = self.temp_path / "image.PNG"
        with path.open("wb") as stream:
            xim.save_as(stream)
        with PIL.Image.open(path) as image:
            np.testing.assert_array_equal(np.asarray(image), xim.array)

    def test_explicit_png_overrides_tiff_extension(self):
        xim = self._make_xim([0, 256, 65535])
        path = self.temp_path / "image.tiff"
        xim.save_as(path, format="PNG")
        with PIL.Image.open(path) as image:
            assert image.format == "PNG"
            np.testing.assert_array_equal(np.asarray(image), xim.array)

    @parameterized.expand(
        [
            (filename, png_supported, format, destination)
            for filename, png_supported in [
                ("ximdcmtest.xim", True),
                ("IsoCal-kV-08.xim", True),
                ("xim_1_element_diff_switch.xim", True),
                ("xim_2byte_diff.xim", False),
                ("xim_uint32.xim", True),
            ]
            for format in ("PNG", "TIFF")
            for destination in ("path", "stream")
        ]
    )
    def test_existing_xim_round_trip(
        self, filename, png_supported, format, destination
    ):
        xim = XIM(get_file_from_cloud_test_repo([filename]))
        original = xim.array.copy()
        original_dtype = xim.array.dtype
        target = (
            self.temp_path / f"image.{format.lower()}"
            if destination == "path"
            else io.BytesIO()
        )
        if format == "PNG" and not png_supported:
            assert original.min() == -1
            with self.assertRaisesRegex(ValueError, "Save as TIFF"):
                xim.save_as(target, format=format)
            if destination == "path":
                assert not target.exists()
            else:
                assert target.getvalue() == b""
        else:
            xim.save_as(target, format=format)
            if destination == "stream":
                target.seek(0)
            with PIL.Image.open(target) as image:
                assert image.format == format
                np.testing.assert_array_equal(np.asarray(image), original)
                if format == "PNG":
                    for key, value in xim.properties.items():
                        if isinstance(value, str):
                            assert image.info[key] == value
                        else:
                            np.testing.assert_array_equal(
                                json.loads(image.info[key]), value
                            )
        assert xim.array.dtype == original_dtype
        np.testing.assert_array_equal(xim.array, original)


class TestLinacDicomImage(TestCase):

    @classmethod
    def setUpClass(cls) -> None:
        as500_path = get_file_from_cloud_test_repo(as500_path_list)

    def test_normal_image(self):
        img = LinacDicomImage(self.as500_path, use_filenames=False)
        self.assertEqual(img.gantry_angle, 0)

    @parameterized.expand(
        [
            ("gantry", "gantry_angle", "Gantry"),
            ("collimator", "collimator_angle", "Coll"),
            ("couch", "couch_angle", "Couch"),
        ]
    )
    def test_strict_missing_dicom_axis_raises(self, _name, property_name, axis_name):
        img = LinacDicomImage(
            self.as500_path,
            use_filenames=False,
            missing_axis_value="raise",
        )
        with self.assertRaisesRegex(ValueError, axis_name):
            getattr(img, property_name)

    def test_passing_axis_info_through_filename(self):
        new_name = self.as500_path.replace("AS500#5", "AS500Gantry78Coll13Couch44")
        shutil.copy(self.as500_path, new_name)
        img = LinacDicomImage(new_name, use_filenames=True)
        self.assertEqual(img.gantry_angle, 78)
        self.assertEqual(img.collimator_angle, 13)
        self.assertEqual(img.couch_angle, 44)

    def test_strict_missing_filename_axis_raises(self):
        with tempfile.TemporaryDirectory() as tmp:
            new_name = Path(tmp) / "AS500Gantry78Coll13.dcm"
            shutil.copy(self.as500_path, new_name)
            img = LinacDicomImage(
                new_name,
                use_filenames=True,
                missing_axis_value="raise",
            )
            self.assertEqual(img.gantry_angle, 78)
            self.assertEqual(img.collimator_angle, 13)
            with self.assertRaisesRegex(ValueError, "Couch"):
                img.couch_angle

    def test_passing_axis_info_directly(self):
        img = LinacDicomImage(
            self.as500_path, use_filenames=False, gantry=24, coll=60, couch=8
        )
        self.assertEqual(img.gantry_angle, 24)
        self.assertEqual(img.collimator_angle, 60)
        self.assertEqual(img.couch_angle, 8)

    def test_passing_axis_info_directly_with_strict_mode(self):
        img = LinacDicomImage(
            self.as500_path,
            use_filenames=False,
            missing_axis_value="raise",
            gantry=24,
            coll=60,
            couch=8,
        )
        self.assertEqual(img.gantry_angle, 24)
        self.assertEqual(img.collimator_angle, 60)
        self.assertEqual(img.couch_angle, 8)

    @parameterized.expand(
        [
            (
                "gantry",
                {"gantry": None, "coll": 60, "couch": 8},
                "gantry_angle",
                "Gantry",
            ),
            (
                "collimator",
                {"gantry": 24, "coll": None, "couch": 8},
                "collimator_angle",
                "Coll",
            ),
            (
                "couch",
                {"gantry": 24, "coll": 60, "couch": None},
                "couch_angle",
                "Couch",
            ),
        ]
    )
    def test_strict_none_axis_raises(
        self, _axis_name, axes, property_name, axis_keyword
    ):
        img = LinacDicomImage(
            self.as500_path,
            use_filenames=False,
            missing_axis_value="raise",
            **axes,
        )
        with self.assertRaisesRegex(ValueError, axis_keyword):
            getattr(img, property_name)

    def test_missing_dicom_axis_uses_custom_default(self):
        img = LinacDicomImage(
            self.as500_path,
            use_filenames=False,
            missing_axis_value=180,
        )
        self.assertEqual(img.gantry_angle, 180)

    def test_missing_filename_axis_uses_custom_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            new_name = Path(tmp) / "AS500Gantry78Coll13.dcm"
            shutil.copy(self.as500_path, new_name)
            img = LinacDicomImage(
                new_name,
                use_filenames=True,
                missing_axis_value=180,
            )
            self.assertEqual(img.gantry_angle, 78)
            self.assertEqual(img.collimator_angle, 13)
            self.assertEqual(img.couch_angle, 180)

    def test_explicit_none_axis_uses_custom_default(self):
        img = LinacDicomImage(
            self.as500_path,
            use_filenames=False,
            missing_axis_value=180,
            gantry=None,
            coll=60,
            couch=8,
        )
        self.assertEqual(img.gantry_angle, 180)

    def test_explicit_blank_axis_uses_custom_default(self):
        img = LinacDicomImage(
            self.as500_path,
            use_filenames=False,
            missing_axis_value=180,
            gantry="",
            coll=60,
            couch=8,
        )
        self.assertEqual(img.gantry_angle, 180)

    def test_invalid_missing_axis_value_raises(self):
        with self.assertRaisesRegex(ValueError, "missing_axis_value"):
            LinacDicomImage(
                self.as500_path,
                use_filenames=False,
                missing_axis_value="invalid",
            )

    def test_using_axes_no_precision_doesnt_round(self):
        img = LinacDicomImage(
            self.as500_path,
            use_filenames=False,
            axes_precision=None,
            gantry=0.12345,
            coll=89.483,
            couch=359.6145,  # None is default
        )
        self.assertEqual(img.gantry_angle, 0.12345)
        self.assertEqual(img.collimator_angle, 89.483)
        self.assertEqual(img.couch_angle, 359.6145)

    def test_using_axes_2precision(self):
        img = LinacDicomImage(
            self.as500_path,
            use_filenames=False,
            axes_precision=2,
            gantry=0.12345,
            coll=89.483,
            couch=359.6145,
        )
        self.assertEqual(img.gantry_angle, 0.12)
        self.assertEqual(img.collimator_angle, 89.48)
        self.assertEqual(img.couch_angle, 359.61)

    def test_using_axes_0precision(self):
        img = LinacDicomImage(
            self.as500_path,
            use_filenames=False,
            axes_precision=0,
            gantry=0.12345,
            coll=89.48,
            couch=359.6145,
        )
        self.assertEqual(img.gantry_angle, 0)
        self.assertEqual(img.collimator_angle, 89)
        self.assertEqual(img.couch_angle, 0)


class TestFileImage(TestCase):

    @classmethod
    def setUpClass(cls) -> None:
        bad_tif_path = get_file_from_cloud_test_repo(bad_tif_path_list)

    def test_unknown_tiff_tag(self):
        pixels = np.arange(100, dtype=np.uint16).reshape(10, 10)
        stream = io.BytesIO()
        PIL.Image.fromarray(pixels).save(
            stream,
            format="TIFF",
            dpi=(100, 100),
            tiffinfo={52545: "vendor metadata"},
        )
        stream.seek(0)

        loaded = FileImage(stream)

        self.assertEqual(loaded.tags[52545], "vendor metadata")
        self.assertEqual(loaded.tags["ImageWidth"], 10)
        self.assertEqual(loaded.dpi, 100)
        assert_array_almost_equal(loaded.array, pixels)

    def test_sid(self):
        # default sid is None
        fi = FileImage(self.tif_path)
        self.assertIsNone(fi.sid)

        # SID can be set though
        fi2 = FileImage(self.tif_path, sid=1500)
        self.assertEqual(fi2.sid, 1500)

        # SID also affects the dpi
        orig_dpi = fi.dpi
        scaled_dpi = fi2.dpi
        self.assertEqual(orig_dpi, scaled_dpi * 2 / 3)

    def test_dpi_dpmm(self):
        # DPI is usually in TIF files
        fi = FileImage(self.tif_path)
        # shouldn't raise
        fi.dpi
        fi.dpmm

        # not in certain other files
        fi_jpg = FileImage(self.png_path)
        self.assertIsNone(fi_jpg.dpi)

        # but DPI can be set though
        fi_jpg2 = FileImage(self.png_path, dpi=100)
        # shouldn't raise
        fi_jpg2.dpi
        fi_jpg2.dpmm

    def test_dpi_abnormal(self):
        # has DPI of 1. Nonsensical
        fimg = FileImage(self.bad_tif_path)
        with self.assertRaises(ValueError):
            fimg.dpi


class TestTiff(TestCase):
    """A special case of the FileImage"""

    def test_all_tiffs_have_tags_and_are_2d(self):
        """Test all tiffs will load. Just raw ingestion"""
        all_starshot_files = get_folder_from_cloud_repo(["Starshot"])
        for img in Path(all_starshot_files).iterdir():
            if img.suffix in (".tif", ".tiff"):
                fimg = FileImage(img)
                self.assertTrue(fimg, "tags")
                self.assertEqual(len(fimg.array.shape), 2)


class TestArrayImage(TestCase):
    def test_dpmm(self):
        arr = np.arange(42).reshape(6, 7)
        ai = ArrayImage(arr)

        self.assertIsNone(ai.dpi)

        ai2 = ArrayImage(arr, dpi=20)
        self.assertEqual(ai2.dpi, 20)
        self.assertEqual(ai2.dpmm, 20 / 25.4)


class TestDicomStack(TestCase):
    stack_location = get_file_from_cloud_test_repo(["CBCT", "CBCT_4.zip"])

    @staticmethod
    def _create_test_stack(
        stack_type: type[
            DicomImageStack | LazyDicomImageStack | LazyZipDicomImageStack
        ],
        directory: Path,
    ) -> tuple[
        DicomImageStack | LazyDicomImageStack | LazyZipDicomImageStack,
        np.ndarray,
    ]:
        slices = [
            np.arange(6, dtype=np.uint16).reshape(2, 3) + index * 10
            for index in range(5)
        ]
        volume = np.stack(slices, axis=-1)
        dicom_dir = create_dicom_files_from_3d_array(
            volume, out_dir=directory / "dicoms"
        )
        if stack_type is LazyZipDicomImageStack:
            archive = shutil.make_archive(
                str(directory / "dicoms"), "zip", root_dir=dicom_dir
            )
            stack = stack_type.from_zip(archive, min_number=1, check_uid=False)
        else:
            stack = stack_type(dicom_dir, min_number=1, check_uid=False)
        return stack, volume

    @staticmethod
    def _z_flip(
        stack: DicomImageStack | LazyDicomImageStack | LazyZipDicomImageStack,
    ) -> None:
        if type(stack) is LazyDicomImageStack:
            stack.z_flip(allow_overwrite=True)
        else:
            stack.z_flip()

    @parameterized.expand(
        [
            (DicomImageStack,),
            (LazyDicomImageStack,),
            (LazyZipDicomImageStack,),
        ]
    )
    def test_z_flip(
        self,
        stack_type: type[
            DicomImageStack | LazyDicomImageStack | LazyZipDicomImageStack
        ],
    ):
        with tempfile.TemporaryDirectory() as directory:
            stack, volume = self._create_test_stack(stack_type, Path(directory))
            original_paths = stack._image_path_keys.copy()
            original_metadata_uids = [
                metadata.SOPInstanceUID for metadata in stack.metadatas
            ]
            original_image_uids = [
                stack[index].metadata.SOPInstanceUID for index in range(len(stack))
            ]
            original_positions = [
                metadata.ImagePositionPatient[:] for metadata in stack.metadatas
            ]
            original_metadata_uid = stack.metadata.SOPInstanceUID
            original_slice_spacing = stack.slice_spacing

            result = self._z_flip(stack)

            self.assertIsNone(result)
            self.assertEqual(len(stack), volume.shape[-1])
            self.assertEqual(stack._image_path_keys, original_paths)
            self.assertEqual(
                [metadata.SOPInstanceUID for metadata in stack.metadatas],
                original_metadata_uids,
            )
            self.assertEqual(
                [stack[index].metadata.SOPInstanceUID for index in range(len(stack))],
                original_image_uids,
            )
            self.assertEqual(
                [metadata.ImagePositionPatient for metadata in stack.metadatas],
                original_positions,
            )
            self.assertEqual(stack.metadata.SOPInstanceUID, original_metadata_uid)
            self.assertEqual(stack.slice_spacing, original_slice_spacing)
            for index in range(len(stack)):
                assert_array_almost_equal(
                    stack[index].array, np.fliplr(volume[..., -(index + 1)])
                )
            assert_array_almost_equal(stack[2].array, np.fliplr(volume[..., 2]))

            self._z_flip(stack)

            for index in range(len(stack)):
                assert_array_almost_equal(stack[index].array, volume[..., index])

    def test_z_flip_raises_for_filesystem_backed_lazy_stack_without_allow_overwrite(
        self,
    ):
        with tempfile.TemporaryDirectory() as directory:
            stack, _ = self._create_test_stack(LazyDicomImageStack, Path(directory))
            with self.assertRaisesRegex(ValueError, "allow_overwrite=True"):
                stack.z_flip()

    def test_z_flip_allows_filesystem_backed_lazy_stack_with_allow_overwrite(self):
        with tempfile.TemporaryDirectory() as directory:
            stack, volume = self._create_test_stack(
                LazyDicomImageStack, Path(directory)
            )
            stack.z_flip(allow_overwrite=True)
            for index in range(len(stack)):
                assert_array_almost_equal(
                    stack[index].array, np.fliplr(volume[..., -(index + 1)])
                )

    @parameterized.expand(
        [
            (DicomImageStack,),
            (LazyZipDicomImageStack,),
        ]
    )
    def test_z_flip_without_allow_overwrite(
        self,
        stack_type: type[DicomImageStack | LazyZipDicomImageStack],
    ):
        with tempfile.TemporaryDirectory() as directory:
            stack, volume = self._create_test_stack(stack_type, Path(directory))
            stack.z_flip()
            assert_array_almost_equal(stack[0].array, np.fliplr(volume[..., -1]))

    def test_loading(self):
        # test normal construction
        with TemporaryZipDirectory(self.stack_location) as tmpzip:
            dstack = DicomImageStack(tmpzip)
            self.assertEqual(len(dstack), 64)
        # test zip
        dstack = DicomImageStack.from_zip(self.stack_location)

    def test_lazy_and_normal_have_same_length(self):
        dstack = DicomImageStack.from_zip(self.stack_location)
        dstack_lazy = LazyDicomImageStack.from_zip(self.stack_location)
        self.assertEqual(len(dstack), len(dstack_lazy))

    def test_lazy_with_multiple_uids_updates_paths(self):
        # issue 494
        # join two stacks into a temporary dir
        stack1 = get_file_from_cloud_test_repo(["CBCT", "CatPhan_504", "CBCT_5.zip"])
        stack2 = get_file_from_cloud_test_repo(["CBCT", "CatPhan_504", "CBCT_3.zip"])
        new_dir = tempfile.mkdtemp()
        for s in (stack1, stack2):
            zfiles = zipfile.ZipFile(s)
            zfiles.extractall(path=new_dir)
        # we have a lot of images to start
        self.assertEqual(len(os.listdir(new_dir)), 130)
        dstack = LazyDicomImageStack(new_dir, check_uid=True)
        # check we've only kept the most common (64 slices)
        self.assertEqual(len(dstack.metadatas), 64)
        self.assertEqual(len(dstack._image_path_keys), 64)

    def test_images_are_the_same(self):
        dstack = DicomImageStack.from_zip(self.stack_location)
        dstack_lazy = LazyDicomImageStack.from_zip(self.stack_location)
        for img, img_lazy in zip(dstack, dstack_lazy):
            assert_array_almost_equal(img.array, img_lazy.array)

    @unittest.skip("Wait until better error checking is implemented")
    def test_mixed_studies(self):
        mixed_study_zip = get_file_from_cloud_test_repo(["CBCT", "mixed_studies.zip"])
        with self.assertRaises(ValueError):
            DicomImageStack.from_zip(mixed_study_zip)

    def test_writing_back_to_lazy_stack(self):
        dstack_lazy = LazyDicomImageStack.from_zip(self.stack_location)
        original_offset = np.copy(dstack_lazy[0].array) + 50
        for idx, img in enumerate(dstack_lazy):
            img.array += 50
            dstack_lazy[idx] = img
        manipulated_offset = np.copy(dstack_lazy[0].array)
        # assert that writing back to the stack works
        assert_array_almost_equal(manipulated_offset, original_offset)

    def test_writing_back_to_zip_lazy_stack(self):
        dstack_lazy = LazyZipDicomImageStack.from_zip(self.stack_location)
        original_length = len(dstack_lazy)
        original_offset = np.copy(dstack_lazy[0].array) + 50
        first_img = dstack_lazy[0]
        first_img.array += 50
        dstack_lazy[0] = first_img
        manipulated_offset = np.copy(dstack_lazy[0].array)
        # assert that writing back to the stack works
        assert_array_almost_equal(manipulated_offset, original_offset)
        # also check the number of files has not changed
        self.assertEqual(len(dstack_lazy), original_length)

    def test_loading_lazy_zip_from_stream(self):
        # shouldn't raise
        with open(self.stack_location, "rb") as f:
            LazyZipDicomImageStack.from_zip(f)

    def test_deleting_zip_lazy_from_stack(self):
        lazy_stack = LazyZipDicomImageStack.from_zip(self.stack_location)
        original_length = len(lazy_stack)
        del lazy_stack[0]
        self.assertEqual(len(lazy_stack), original_length - 1)

    def test_slice_spacing_ct(self):
        dstack = DicomImageStack.from_zip(self.stack_location)
        self.assertAlmostEqual(dstack.slice_spacing, 2.5, delta=0.001)

    def test_slice_spacing_mri(self):
        path = get_file_from_cloud_test_repo(["ACR", "MRI", "T1-Single.zip"])
        dstack = DicomImageStack.from_zip(path, min_number=5)
        self.assertAlmostEqual(dstack.slice_spacing, 10, delta=0.001)


class TestRawImages(TestCase):
    def test_3d_shape_fails(self):
        """Test that a 3D array fails to load"""
        path = get_file_from_cloud_test_repo(["Misc", "VisionRT_960_600_uint32.raw"])
        with self.assertRaises(ValueError):
            image.load_raw(path, shape=(960, 600, 3), dtype=np.uint32)

    def test_path(self):
        # test a pathlib.Path vs str
        path = get_file_from_cloud_test_repo(["Misc", "VisionRT_960_600_uint32.raw"])
        img = image.load_raw_visionrt(Path(path))
        self.assertIsInstance(img, ArrayImage)

    def test_vision_rt_image(self):
        """Test that a VisionRT image can be loaded"""
        path = get_file_from_cloud_test_repo(["Misc", "VisionRT_960_600_uint32.raw"])
        img = image.load_raw_visionrt(path, dpi=1)
        self.assertIsInstance(img, ArrayImage)
        self.assertEqual(img.array.shape, (600, 960))
        self.assertEqual(img.array.dtype, np.uint32)
        blobs = img.compute(
            GlobalSizedFieldLocator(
                field_width_px=160, field_height_px=100, field_tolerance_px=30
            )
        )
        first_blob = blobs[0]
        self.assertAlmostEqual(first_blob.x, 492, delta=1)
        self.assertAlmostEqual(first_blob.y, 320, delta=1)

    def test_cyberknife_512(self):
        """Test that a CyberKnife image can be loaded"""
        path = get_file_from_cloud_test_repo(
            ["Misc", "Cyberknife_512x512_uint16_320.raw"]
        )
        img = image.load_raw_cyberknife(path, shape=(512, 512))
        self.assertIsInstance(img, ArrayImage)
        self.assertEqual(img.array.shape, (512, 512))
        self.assertEqual(img.array.dtype, np.uint16)

    def test_cyberknife_1536(self):
        """Test that a CyberKnife image can be loaded"""
        path = get_file_from_cloud_test_repo(
            ["Misc", "Cyberknife_1536_1536_uint16_320.raw"]
        )
        img = image.load_raw_cyberknife(path, shape=(1536, 1536))
        self.assertIsInstance(img, ArrayImage)
        self.assertEqual(img.array.shape, (1536, 1536))
        self.assertEqual(img.array.dtype, np.uint16)

    def test_cyberknife_auto_shape(self):
        """Test that a CyberKnife image can be loaded"""
        path = get_file_from_cloud_test_repo(
            ["Misc", "Cyberknife_1536_1536_uint16_320.raw"]
        )
        img = image.load_raw_cyberknife(path)
        self.assertIsInstance(img, ArrayImage)
        self.assertEqual(img.array.shape, (1536, 1536))
        self.assertEqual(img.array.dtype, np.uint16)

    def test_cyberknife_bad_image(self):
        # pass a visionrt (no good header) image to test shape error
        path = get_file_from_cloud_test_repo(["Misc", "VisionRT_960_600_uint32.raw"])
        with self.assertRaises(ValueError):
            image.load_raw_cyberknife(path)

    def test_sid_is_passed(self):
        path = get_file_from_cloud_test_repo(["Misc", "VisionRT_960_600_uint32.raw"])
        img = image.load_raw_visionrt(path, shape=(960, 600), sid=1000)
        self.assertEqual(img.sid, 1000)

    def test_dpi_is_passed(self):
        path = get_file_from_cloud_test_repo(["Misc", "VisionRT_960_600_uint32.raw"])
        img = image.load_raw_visionrt(path, shape=(960, 600), dpi=100)
        self.assertEqual(img.dpi, 100)


class TestTiffToDicom(TestCase):

    @classmethod
    def setUpClass(cls) -> None:
        cls.tif_path = get_file_from_cloud_test_repo(tif_path_list)

    def test_conversion_can_be_loaded_as_dicom(self):
        ds = tiff_to_dicom(
            self.tif_path,
            sid=1000,
            dpi=200,
            gantry=10,
            coll=22,
            couch=33,
        )
        # shouldn't raise
        LinacDicomImage.from_dataset(ds)

    def test_conversion_captures_axes(self):
        ds = tiff_to_dicom(
            self.tif_path,
            sid=1000,
            dpi=200,
            gantry=10,
            coll=22,
            couch=33,
        )
        dicom_img = LinacDicomImage.from_dataset(ds)
        self.assertEqual(dicom_img.gantry_angle, 10)
        self.assertEqual(dicom_img.collimator_angle, 22)
        self.assertEqual(dicom_img.couch_angle, 33)

    def test_conversion_of_dpmm(self):
        ds = tiff_to_dicom(self.tif_path, sid=1000, gantry=10, coll=22, couch=33)
        dicom_img = LinacDicomImage.from_dataset(ds)
        self.assertEqual(dicom_img.dpi, 150)
        self.assertEqual(dicom_img.dpmm, 150 / 25.4)

    def test_conversion_keeps_datatype(self):
        tiff_img = FileImage(self.tif_path)
        ds = tiff_to_dicom(
            self.tif_path,
            sid=1000,
            dpi=200,
            gantry=10,
            coll=22,
            couch=33,
        )
        self.assertEqual(tiff_img.array.dtype, np.uint8)
        dicom_img = LinacDicomImage.from_dataset(ds)
        self.assertEqual(dicom_img.array.dtype, np.uint8)

    def test_mass_conversion(self):
        """Mass conversion; shouldn't fail. All images have dpi tag"""
        all_starshot_files = get_folder_from_cloud_repo(["Starshot"])
        for img in Path(all_starshot_files).iterdir():
            if img.suffix in (".tif", ".tiff"):
                tiff_to_dicom(img, sid=1000, gantry=10, coll=11, couch=12)
