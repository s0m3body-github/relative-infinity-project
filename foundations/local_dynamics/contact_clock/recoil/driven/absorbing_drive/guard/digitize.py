"""Verify the stored Fig. 9 marker centres against the native NBS page scan."""

import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import find_objects, label

from .west import DATA


def extract(scan, threshold=190):
    with Image.open(scan) as page:
        if page.size != (4438, 6066):
            raise ValueError(
                "Use the first native image from PDF page 9 at its original size."
            )
        image = np.asarray(page.convert("L"))
    x0, y0 = 2380, 3230
    labels, _ = label(image[y0:5060, x0:4140] > threshold)
    centres = []
    for index, box in enumerate(find_objects(labels), 1):
        if box is None:
            continue
        y, x = box
        if (
            14 <= x.stop - x.start <= 32
            and 14 <= y.stop - y.start <= 32
            and np.count_nonzero(labels[box] == index) > 80
        ):
            centres.append(
                (x0 + (x.start + x.stop - 1) / 2, y0 + (y.start + y.stop - 1) / 2)
            )
    markers = []
    for time in range(8, 33, 4):
        tick = 2426 + time * (4081 - 2426) / 32
        pair = sorted(
            (p for p in centres if abs(p[0] - tick) <= 25), key=lambda p: p[1]
        )
        if len(pair) != 2:
            raise ValueError(f"Expected two resolved symbols at {time} s.")
        (laser_x, laser_y), (heater_x, heater_y) = pair
        x = round(laser_x)
        local_axis = 4980 + int(image[4980:5070, x - 45 : x - 15].mean(axis=1).argmin())
        markers.append([time, laser_x, laser_y, heater_x, heater_y, local_axis])
    return markers


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scan", type=Path)
    scan = parser.parse_args().scan
    archived = np.array(json.loads(DATA.read_text())["markers"], dtype=float)
    actual = np.array(extract(scan))
    if not np.array_equal(actual, archived):
        raise ValueError(
            f"The measured centres or axis differ from the transcription: {actual.tolist()}"
        )
    print("All seven paired readings reproduce.")
