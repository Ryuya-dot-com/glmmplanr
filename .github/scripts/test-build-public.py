"""Regression checks for the gallery's pre-publication scan."""

import base64
import runpy
import struct
import unittest
import zlib
from pathlib import Path


builder = runpy.run_path(str(Path(__file__).with_name("build-public.py")))


def chunk(kind, body):
    return (struct.pack(">I", len(body)) + kind + body
            + struct.pack(">I", zlib.crc32(kind + body)))


def picture(metadata=b""):
    # One scanline of three RGB pixels. Storing it uncompressed puts a
    # path-like sequence at a known position in the Base64 representation.
    header = struct.pack(">IIBBBBB", 3, 1, 8, 2, 0, 0, 0)
    row = b"\0\0\0" + bytes.fromhex("fed9a9fc0000") + b"\0"
    png = (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", header) + metadata
           + chunk(b"IDAT", zlib.compress(row, 0)) + chunk(b"IEND", b""))
    return b'<img src="data:image/png;base64,' + base64.b64encode(png) + b'">'


class PublicPages(unittest.TestCase):
    def test_only_encoded_pixels_are_excluded(self):
        image = picture()
        self.assertRegex(image.decode(), builder["LOCAL"])
        builder["check_text"]("example.html", image)
        path = b"/" + b"tmp/example"
        metadata = chunk(b"zTXt", b"Comment\0\0" + zlib.compress(path))
        for html in (image + path, image.replace(b"<img", b'<img alt="' + path + b'"'),
                     picture(metadata), image[:-10] + b'">'):
            with self.assertRaises(ValueError):
                builder["check_text"]("example.html", html)

    def test_figure_needs_its_own_description(self):
        figure = '<figure id="fig-plot-meta-candidates">{}</figure>'
        image = '<img alt="Two study designs">'
        builder["check_comparison"](figure.format(image))
        with self.assertRaises(ValueError):
            builder["check_comparison"](figure.format("") + image)


if __name__ == "__main__":
    unittest.main()
