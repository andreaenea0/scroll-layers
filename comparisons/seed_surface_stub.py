"""Partial seed_surface interface for an independent metric cross-check.

The missing project is not bundled. Only the exact calls made by the pinned
front_seed and front_metric files are supported, using PR 3024's geometry.
"""
import sys
from types import ModuleType

import numpy as np


def install(consensus):
    if any(k == "seed_surface" or k.startswith("seed_surface.") for k in sys.modules):
        raise RuntimeError("Run the cross-check in a fresh interpreter")

    class Grid(consensus._Grid):
        def __init__(self, xyz, pitch, *, normal):
            if normal.shape != xyz.shape or np.any(normal):
                raise ValueError("Only the metric's zero dummy normal is supported")
            super().__init__(xyz, pitch)

    def choose(xyz, corners, ij, rows, cols, lower, pitch, sentinel):
        # The metric never reads the fourth result. Villa uses the same
        # row-major cell indices and returns squared distance, face and uv.
        if (ij.shape != (len(corners), 2) or pitch not in (2., 20.) or sentinel != 1.e12):
            raise ValueError("Unsupported retrace._choose signature")
        d2, face, uv = consensus._choose(xyz, corners, rows, cols, lower)
        return d2, face, uv, None

    package = ModuleType("seed_surface")
    package.__path__ = []
    package.render = ModuleType("seed_surface.render")
    package.render._quads = consensus._quads
    package.retrace = ModuleType("seed_surface.retrace")
    package.retrace.Grid = Grid
    package.retrace._choose = choose
    for name in ("_unit", "_corners", "_mix"):
        setattr(package.retrace, name, getattr(consensus, name))
    for module in (package, package.render, package.retrace):
        sys.modules[module.__name__] = module
