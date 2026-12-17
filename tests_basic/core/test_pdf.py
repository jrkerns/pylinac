import os.path
import io
import tempfile
import unittest
from pathlib import Path
from PIL import Image

from pylinac.core.pdf import PylinacCanvas

from pylinac import (
    DRGS,
    CatPhan604,
    Dynalog,
    FieldAnalysis,
    LeedsTOR,
    PicketFence,
    QuartDVT,
    StandardImagingFC2,
    Starshot,
    WinstonLutz,
)

CUSTOM_LOGO = Path(__file__).parent / "rm-logo.png"  # stuffcicles


class TestPDF(unittest.TestCase):
    def test_pylinac_template_logo_only(self):
        """Test header. At the moment only tests if it can be written. Layout has to
        be visually inspected. TODO add layout tests."""

        canvas = PylinacCanvas("test_header_pdf.pdf",
                               page_title="Test")
        canvas._metadata = {"Institution": "Home",
                            "Machine": "Heap of Junk",
                            "Author": "Me",
                            "Study": "Not today",
                            "Series": "Far too many",
                            "One more": "dir entry",
                            "Another": "dir entry"}
        canvas.add_new_page()
        canvas.finish()

    def test_metadata_location(self):
        """Test header. At the moment only tests if it can be written. Layout has to
        be visually inspected. TODO add layout tests."""

        canvas = PylinacCanvas("test_metadata_loc.pdf",
                               page_title="Test",
                               metadata={"Institution": "Home",
                                         "Machine": "Heap of Junk",
                                         "Author": "Me",
                                         "Study": "Not today",
                                         "Series": "Far too many",
                                         "One more": "dir entry",
                                         "Another": "dir entry"})
        canvas._metadata_location = (2, 25)
        canvas.add_new_page()
        canvas.finish()

    def test_add_text(self):
        """Test text layout of pdf and pagination. At the moment only tests if it can be written. Layout has to
        be visually inspected. TODO add layout tests."""
        canvas = PylinacCanvas("test_text_pdf.pdf",
                               page_title="Test",
                               metadata={
                                   "Institution": "Home",
                                   "Machine": "Heap of Junk",
                                   "Author": "Me",
                                   "Study": "Not today",
                                   "Series": "Far too many"},
                               )

        # create some random text
        lines = ["Lorem ipsum dolor sit amet, consectetur adipiscing elit, sed do eiusmod tempor",
                 "incididunt ut labore et dolore magna aliqua. Ut enim ad minim veniam, quis nostrud",
                 "exercitation ullamco laboris nisi ut aliquip ex ea commodo consequat. Duis aute irure",
                 "dolor in reprehenderit in voluptate velit esse cillum dolore eu fugiat nulla pariatur. ",
                 "Excepteur sint occaecat cupidatat non proident, sunt in culpa qui officia deserunt mollit ",
                 "anim id est laborum."]

        # add three blocks of text
        canvas.add_text(lines, location=(1.24, None))
        canvas.add_text(lines, location=(1.24, None))
        canvas.add_text(lines, location=(1.24, None))

        # test fixed position, can overwrite text but it should not interrupt flow
        canvas.add_text(lines, location=(11, 26.2))

        # should flow from previous floating paragraph
        canvas.add_text(lines)

        # does it accommodate changing font size and paginate correctly
        for i in range(10):
            canvas.add_text(lines, font_size=10 + i)

        canvas.finish()

    def test_add_image(self):
        """Test text layout of pdf and pagination. At the moment only tests if it can be written. Layout has to
        be visually inspected. TODO add layout tests."""
        canvas = PylinacCanvas("test_image_pdf.pdf",
                               page_title="Test",
                               metadata={
                                   "Institution": "Home",
                                   "Machine": "Heap of Junk",
                                   "Author": "Me",
                                   "Study": "Not today",
                                   "Series": "Far too many"},
        )
        image = Image.open(canvas._logo)
        stream = io.BytesIO()
        image.save(stream, format="PNG")
        # add image
        canvas.add_image(stream)
        # add image with dimensions
        canvas.add_image(stream, dimensions=(5, 3))
        # add image with absolute location, should overwrite
        canvas.add_image(stream, location=(11, 20), dimensions=(7, 5))
        # add three images last two should go on new page
        for _ in range(4):
            canvas.add_image(stream)
        canvas.finish()

    def test_normal_pdf(self):
        pf = PicketFence.from_demo_image()
        pf.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            pf.publish_pdf(tf)

    def test_custom_logo_str(self):
        pf = PicketFence.from_demo_image()
        pf.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            pf.publish_pdf(
                tf, logo=os.path.join(os.path.dirname(__file__), "rm-logo.png")
            )

    def test_custom_logo_path(self):
        pf = PicketFence.from_demo_image()
        pf.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            pf.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_catphan(self):
        ct = CatPhan604.from_demo_images()
        ct.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            ct.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_field_analysis(self):
        fa = FieldAnalysis.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_dynalog(self):
        dyn = Dynalog.from_demo()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            dyn.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_planar_imaging(self):
        fa = LeedsTOR.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_fc2(self):
        fa = StandardImagingFC2.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_quart(self):
        fa = QuartDVT.from_demo_images()
        fa.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_starshot(self):
        fa = Starshot.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_vmat(self):
        fa = DRGS.from_demo_images()
        fa.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_winston_lutz(self):
        fa = WinstonLutz.from_demo_images()
        fa.analyze()
        with tempfile.NamedTemporaryFile() as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, logo=CUSTOM_LOGO)
