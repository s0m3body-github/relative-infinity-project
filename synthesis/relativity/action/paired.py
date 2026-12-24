"""Preserve the complete analysis and vary only the weight of shared exposures."""

from . import chromatic, overlap, beam


def packet(law, shape, radius):
    return chromatic.packet(law, shape, radius, load=overlap.load)


def reduce(packets):
    return chromatic.reduce(packets, "paired", overlap.load)


if __name__ == "__main__":
    beam.dispatch("paired", packet, reduce)
