"""Module for constructing and interacting with PDF reports for Pylinac.
Modified 15/12/2026 AC Chamberlain to allow floating text and images. The y drawing position is given by
_current_height

Usage:
    import io
    from pylinac.core.pdf import PylinacCanvas
    from PIL import Image

    canvas = PylinacCanvas("test.pdf", page_title="Test", metadata={"Institution": "Home"})
    text = "Hello world"
    canvas.add_text(text)
    image = Image.open(canvas._logo)
    stream = io.BytesIO()
    image.save(stream, format="PNG")
    canvas.add_image(stream)
    canvas.add_new_page()
    # add some more stuff
    canvas.finish()
"""

from __future__ import annotations

import io
import textwrap
from datetime import datetime
from pathlib import Path
from typing import NamedTuple

from PIL import Image
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm, inch
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen.canvas import Canvas

from .. import __version__
from .io import get_url


class Margin(NamedTuple):
    Top: float
    Bottom: float
    Left: float
    Right: float


# set half inch margin all round
MARGIN = Margin(Top=A4[1] - inch / 4, Bottom=inch / 2, Left=inch / 2, Right=A4[0] - inch / 2)


def get_logo() -> Path:
    """Get the Pylinac logo. First try the embedded version, then try the internet.
    When pylinac is embedded in RadMachine as a package non-py files aren't correctly uncompressed.
    """
    logo_file = Path(__file__).parent.parent / "files" / "Pylinac-GREEN.png"
    if logo_file.exists():
        return logo_file
    else:
        filepath = get_url(
            url=r"https://storage.googleapis.com/pylinac_demo_files/Pylinac-GREEN.png",
            progress_bar=False,
        )
        return Path(filepath)


class PylinacCanvas:
    def __init__(
        self,
        filename: str,
        page_title: str,
        font: str = "Helvetica",
        metadata: dict | None = None,
        metadata_location: tuple = (None, None),
        logo: Path | str | None = None,
    ):
        self.canvas = Canvas(filename, pagesize=A4)
        self._width, self._height = A4
        self._current_height = MARGIN.Top         # add a half inch margin
        self._font = font
        self._title = page_title
        self._metadata = metadata
        self._logo = logo or get_logo()
        self._metadata_location = metadata_location     # deprecated
        self._generate_pylinac_template_theme()
        self._add_metadata()

    def add_new_page(self) -> None:
        self.canvas.showPage()
        self._current_height = MARGIN.Top
        self._generate_pylinac_template_theme()
        self._add_metadata()

    def _add_metadata(self) -> None:
        if (self._metadata is not None
                and self._metadata_location[0] is not None
                and self._metadata_location[1] is not None):
            text = ["Metadata:"]
            for key, value in self._metadata.items():
                text.append(f"{key}: {value}")
            self.add_text(text=text, location=self._metadata_location)

    def _draw_header(self) -> None:
        # Use primitives for more control
        self.canvas.drawImage(
            self._logo,
            MARGIN.Left,
            MARGIN.Top - 3 * cm,
            width=5 * cm,
            height=3 * cm,
            mask="auto",
            preserveAspectRatio=True,
        )

        # write meta-data top left if location not defined
        if (self._metadata is not None
            and self._metadata_location[0] is None
            and self._metadata_location[1] is None):
            self.canvas.setFont("Helvetica-Bold", 10)
            self._current_height -= 12  # line height 12 points
            self.canvas.drawRightString(MARGIN.Right, self._current_height, "Metadata:")
            self.canvas.setFont("Helvetica", 10)
            for key, value in self._metadata.items():
                self._current_height -= 12         # line height 12 points
                self.canvas.drawRightString(MARGIN.Right, self._current_height, f"{key}: {value}")

        # line must be below both logo and metadata
        if self._current_height > MARGIN.Top - 3 * cm:
            self._current_height = MARGIN.Top - 3 * cm

        # draw title last centred between logo and metadata
        self.canvas.setFont("Helvetica", 24)
        title_text = textwrap.wrap(self._title, width=17) if isinstance(self._title, str) else self._title
        title_height = len(title_text) * (24 + 12) - 12    # height is number of lines + spacing between lines
        header_height = MARGIN.Top - self._current_height
        title_top = MARGIN.Top - (header_height - title_height) / 2 if header_height > title_height else MARGIN.Top
        for line in title_text:
            title_top -= 24                                # text postion is bottom right
            self.canvas.drawCentredString(self._width/2, title_top, text=line)
            title_top -= 12                                # 1.5 line spacing
        if self._current_height > title_top:
            self._current_height = title_top

        # draw divider, line must go below both logo, title and metadata
        self.canvas.line(MARGIN.Left, self._current_height, MARGIN.Right, self._current_height)
        self._current_height -= 12  # line height 12 points

    def _draw_footer(self):
        date = datetime.now().strftime("%B %d, %Y, %H:%M")
        self.canvas.setFont("Helvetica", size=8)
        self.canvas.drawString(0.5 * cm, 0.5 * cm, f"Generated with Pylinac v{__version__} on {date}")

    def _generate_pylinac_template_theme(self) -> None:
        # draw logo, metadata and header separation line
        self._draw_header()
        # draw "generated by pylinac" tag
        self._draw_footer()

    def add_text(
        self,
        text: str | list[str],
        location: (float | None, float | None) = (None, None),
        font_size: int = 10,
        font: str | None = None,
    ) -> None:
        """Draw string or list of strings. If no location defined will print at left margin next line.

        Parameters
        ----------
        location : Sequence of two numbers
            The first item is the distance from left edge in cm
            The second item is the distance from bottom edge in cm.
        text : str, list of strings
            Text data; if str, prints single line.
            If list of strings, each list item is printed on its own line.
        font_size : int
            Text font size.
        font : str
            Text font name, e.g. Helvetica, Courier, Times Roman

        Usage
        -----
        add_text(text): prints text at (MARGIN.Left, _current_line)
        add_text(text, location=(3, None): prints text offset at (3, _current_line)
        add_text(text, location=(3, 20): prints text at (3, 20). Does not check for pagination
        """
        font = font or self._font
        textobj = self.canvas.beginText()

        # get postion of text. Note: documentation is incorrect location specifies text top left.
        x = MARGIN.Left if location[0] is None else location[0] * cm
        if location[1] is None:
            y = self._current_height
            # if we are floating check we are not writing off the bottom of the page
            if y - font_size < MARGIN.Bottom:
                self.add_new_page()
                y = self._current_height
        else:
            y = location[1] * cm
        textobj.setTextOrigin(x, y)
        textobj.setFont(font, int(font_size))
        # only one line
        if isinstance(text, str):
            textobj.textLine(text)
        # many lines, check we don't write off end of page
        elif isinstance(text, list):
            for line in text[:-1]:
                textobj.textLine(line)
                # if we are floating check we don't go off the page
                if (textobj.getY() - font_size < MARGIN.Bottom) and (location[1] is None):
                    # write out text so far
                    self.canvas.drawText(textobj)
                    self.add_new_page()
                    y = self._current_height
                    textobj = self.canvas.beginText()
                    textobj.setTextOrigin(x, y)
                    textobj.setFont(font, int(font_size))
            textobj.textLines(text[-1])
        self.canvas.drawText(textobj)

        # update to below text
        self._current_height = textobj.getY() if location[1] is None else self._current_height

    def add_image(
        self,
        image_data: io.BytesIO,
        location: (float | None, float | None) = (None, None),
        dimensions: (float | None, float, None) = (None, None),
        preserve_aspect_ratio: bool = True,
    ) -> None:
        """Places an image on the canvas. Image position is specified by the bottom left corner.
        If location is not specified prints on next line, left margin. If dimensions are not specified
        prints 1 pixel/point.

        Parameters
        ----------
            image_data : Formatted file stream with image
            location : Position of the image. Default is (None, None) in which case the image will be postioned with
                the top left corner at (MARGIN.Left, _current_height)
            dimensions : Size of the image. Default is (None, None) in which case the image will print 1 pixel/point
            preserve_aspect_ratio: Use with dimensions to keep the aspect ratio correct

        Usage
        -----
            add_image(image): for image floating at left margin, _current_height
            add_image(image, dimensions=(5, 3)): for image floating at centre, _current_height in 5x3 box
            add_image(image, location=(5, None)) for image offset at _current_height
            add_image(image,location=(5,10)) for image absolute position on page
        """
        image_data.seek(0)
        image = ImageReader(Image.open(image_data))

        # determine position
        width = image.getSize()[0] if dimensions[0] is None else dimensions[0] * cm
        height = image.getSize()[1] if dimensions[1] is None else dimensions[1] * cm
        x = (MARGIN.Left + MARGIN.Right - width) / 2 if location[0] is None else location[0] * cm
        if location[1] is None:
            y = self._current_height - height
            self._current_height = y
        else:
            y = location[1] * cm
        if y < MARGIN.Bottom and location[1] is None:
            self.add_new_page()
            y = self._current_height - height
            self._current_height = y
        self.canvas.drawImage(
            image,
            x,
            y,
            width=dimensions[0] * cm if dimensions[0] is not None else None,
            height=dimensions[1] * cm if dimensions[1] is not None else None,
            preserveAspectRatio=preserve_aspect_ratio,
        )

    def finish(self) -> None:
        self.canvas.showPage()
        self.canvas.save()

    @property
    def current_height(self):
        return self._current_height

    @current_height.setter
    def current_height(self, height):
        self._current_height = height
