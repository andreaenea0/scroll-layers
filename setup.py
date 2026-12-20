"""CPU extensions, built for the local machine."""
from pybind11.setup_helpers import Pybind11Extension
from setuptools import setup

setup(ext_modules=[
    Pybind11Extension("scroll_layers._kernels", ["scroll_layers/kernels.cpp"], cxx_std=17),
    Pybind11Extension("scroll_layers._enclosure", ["scroll_layers/enclosure.cpp"], cxx_std=17),
])
