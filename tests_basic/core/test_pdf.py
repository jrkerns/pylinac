"""Test PDF creation and layout"""
# TODO check layout using fitz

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
    TrajectoryLog,
    FieldAnalysis,
    FieldProfileAnalysis,
    LeedsTOR,
    PicketFence,
    QuartDVT,
    StandardImagingFC2,
    ACRDigitalMammography,
    Starshot,
    WinstonLutz,
    TomoCheese,
    tg51,
    trs398
)

CUSTOM_LOGO = Path(__file__).parent / "rm-logo.png"  # stuffcicles
METADATA = {"Institution": "Home",
            "Machine": "Heap of Junk",
            "Author": "Me",
            "Study": "Not today",
            "Series": "Far too many"}
NOTES = ["This is a test PDF", "For testing puposes only"]
DELETE = False                                       # whether to delete the temp files or not. Useful for inspecting


class TestPDF(unittest.TestCase):
    def test_pylinac_template_logo_only(self):
        """Test header. At the moment only tests if it can be written. Layout has to
        be visually inspected."""

        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            canvas = PylinacCanvas(tf, page_title="Test")
            # create very long metadata
            canvas._metadata = {**METADATA, "One more": "dir entry", "Another": "dir entry"}
            canvas.add_new_page()
            canvas.finish()

    def test_very_long_header(self):
        """Test header. At the moment only tests if it can be written. Layout has to
        be visually inspected."""

        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            canvas = PylinacCanvas(tf, page_title="THIS IS A VERY LONG HEADER THAT SHOULD WRAP", metadata=METADATA)
            canvas.finish()

    def test_metadata_location(self):
        """Test header. At the moment only tests if it can be written. Layout has to
        be visually inspected."""

        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            canvas = PylinacCanvas(tf, page_title="Test", metadata=METADATA)
            # explicityly specify metadata location. Should print here and not in header.
            canvas._metadata_location = (2, 25)
            canvas.add_new_page()
            canvas.finish()

    def test_add_text(self):
        """Test text layout of pdf and pagination. At the moment only tests if it can be written. Layout has to
        be visually inspected."""
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            canvas = PylinacCanvas(tf, page_title="Test", metadata=METADATA)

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
        be visually inspected."""
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            canvas = PylinacCanvas(tf, page_title="Test", metadata=METADATA)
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
            # add two images side by side
            height = canvas.current_height
            canvas.add_image(stream, location=(1.24, None), dimensions=(5, 3))
            canvas.current_height = height
            canvas.add_image(stream, location=(10, None), dimensions=(5, 3))
            canvas.finish()

    def test_normal_pdf(self):
        pf = PicketFence.from_demo_image()
        pf.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            pf.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_custom_logo_str(self):
        pf = PicketFence.from_demo_image()
        pf.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            pf.publish_pdf(
                tf, logo=os.path.join(os.path.dirname(__file__), "rm-logo.png")
            )

    def test_custom_logo_path(self):
        pf = PicketFence.from_demo_image()
        pf.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            pf.publish_pdf(tf, logo=CUSTOM_LOGO)

    def test_catphan(self):
        ct = CatPhan604.from_demo_images()
        ct.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            ct.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_field_analysis(self):
        fa = FieldAnalysis.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_field_profile_analysis(self):
        fa = FieldProfileAnalysis.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_dynalog(self):
        dyn = Dynalog.from_demo()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            dyn.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_trajectorylog(self):
        dyn = TrajectoryLog.from_demo()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            dyn.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_planar_imaging(self):
        fa = LeedsTOR.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_fc2(self):
        fa = StandardImagingFC2.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_acr_digital_mammography(self):
        fa = ACRDigitalMammography.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_quart(self):
        fa = QuartDVT.from_demo_images()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_starshot(self):
        fa = Starshot.from_demo_image()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_vmat(self):
        fa = DRGS.from_demo_images()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_winston_lutz(self):
        fa = WinstonLutz.from_demo_images()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_tomo_cheese(self):
        fa = TomoCheese.from_demo_images()
        fa.analyze()
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            # shouldn't raise.
            fa.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_tg51_photon(self):
        # a publish_pdf test already exists in test_tg51 but we include one here to have all pdf tests in one place
        tg = tg51.TG51Photon(unit="Truebeam",
                             chamber=tg51.IonChambers.PTW_30013,
                             temp=22.1,
                             press=101.3,
                             n_dw=5.443,
                             p_elec=1,
                             measured_pdd10=66.4,
                             lead_foil=tg51.LeadFoil.NONE,
                             clinical_pdd10=66.5,
                             energy=6,
                             voltage_reference=-300,
                             voltage_reduced=-150,
                             m_reference=(25.65, 25.66, 25.65),
                             m_opposite=(25.64, 25.65, 25.65),
                             m_reduced=(25.64, 25.63, 25.63),
                             mu=200,
                             tissue_correction=1.0)
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            tg.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_tg51_electron_legacy(self):
        # a publish_pdf test already exists in test_tg51 but we include one here to have all pdf tests in one place
        tg = tg51.TG51ElectronLegacy(unit="Truebeam",
                                     chamber=tg51.IonChambers.PTW_30013,
                                     temp=22.1,
                                     press=101.3,
                                     n_dw=5.443,
                                     p_elec=1,
                                     energy=6,
                                     k_ecal=1.0,
                                     clinical_pdd=99.4,
                                     m_gradient=1.0,
                                     cone="10x10",
                                     i_50=3.0,
                                     voltage_reference=-300,
                                     voltage_reduced=-150,
                                     m_reference=(25.65, 25.66, 25.65),
                                     m_opposite=(25.64, 25.65, 25.65),
                                     m_reduced=(25.64, 25.63, 25.63),
                                     mu=200,
                                     tissue_correction=1.0)
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            tg.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_tg51_electron_modern(self):
        # a publish_pdf test already exists in test_tg51 but we include one here to have all pdf tests in one place
        tg = tg51.TG51ElectronModern(unit="Truebeam",
                                     chamber=tg51.IonChambers.PTW_30013,
                                     temp=22.1,
                                     press=101.3,
                                     n_dw=5.443,
                                     p_elec=1,
                                     energy=6,
                                     clinical_pdd=99.4,
                                     cone="10x10",
                                     i_50=3.0,
                                     voltage_reference=-300,
                                     voltage_reduced=-150,
                                     m_reference=(25.65, 25.66, 25.65),
                                     m_opposite=(25.64, 25.65, 25.65),
                                     m_reduced=(25.64, 25.63, 25.63),
                                     mu=200,
                                     tissue_correction=1.0)
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            tg.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_trs398_photon(self):
        # a publish_pdf test already exists in test_trs398 but we include one here to have all pdf tests in one place
        tg = trs398.TRS398Photon(unit="Truebeam",
                                 fff=False,
                                 chamber="30013",
                                 setup="SSD",
                                 temp=22.1,
                                 press=101.3,
                                 n_dw=5.443,
                                 k_elec=1,
                                 tpr2010=0.74,
                                 clinical_pdd_zref=66.5,
                                 energy=6,
                                 voltage_reference=-300,
                                 voltage_reduced=-150,
                                 m_reference=(25.65, 25.66, 25.65),
                                 m_opposite=(25.64, 25.65, 25.65),
                                 m_reduced=(25.64, 25.63, 25.63),
                                 mu=200,
                                 tissue_correction=1.0)
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            tg.publish_pdf(tf, metadata=METADATA, notes=NOTES)

    def test_trs398_electron(self):
        # a publish_pdf test already exists in test_tg51 but we include one here to have all pdf tests in one place
        tg = trs398.TRS398Electron(unit="Truebeam",
                                   chamber="30013",
                                   temp=22.1,
                                   press=101.3,
                                   n_dw=5.443,
                                   k_elec=1,
                                   energy=6,
                                   cone="10x10",
                                   clinical_pdd_zref=99.4,
                                   i_50=4.0,
                                   voltage_reference=-300,
                                   voltage_reduced=-150,
                                   m_reference=(25.65, 25.66, 25.65),
                                   m_opposite=(25.64, 25.65, 25.65),
                                   m_reduced=(25.64, 25.63, 25.63),
                                   mu=200,
                                   tissue_correction=1.0)
        with tempfile.NamedTemporaryFile(delete=DELETE) as tf:
            tg.publish_pdf(tf, metadata=METADATA, notes=NOTES)

