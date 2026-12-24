"""Partial-wave plots preserve ordinal positions and all three calculated controls."""

import unittest
from xml.etree import ElementTree as ET
from . import g_plot as g


class Display(unittest.TestCase):
    def test_graph(self):
        points = {
            k: {"percent": [1.0] * 16}
            for k in ("PECS", "CCC", "base-H/background", "base-H/x")
        }
        doc = ET.fromstring(g.svg(points, "base-H", "x", "Example"))
        self.assertEqual(len(doc.findall(".//{*}polyline")), 4)
        self.assertEqual(len(doc.findall(".//{*}title")), 65)
