from pybind11.setup_helpers import Pybind11Extension, build_ext
from setuptools import setup

# The extension compiles the unmodified sources in src/ into a single
# translation unit (see python/fingerprintscan/fpscan_core.hpp).
extension = Pybind11Extension(
    "fingerprintscan._core",
    ["python/fingerprintscan/_core.cpp"],
    include_dirs=["src", "python/fingerprintscan"],
    depends=["python/fingerprintscan/fpscan_core.hpp"],
    cxx_std=17,
    # No floating-point contraction (FMA), so that p-values and E-values are
    # identical to those of the command-line tool on every architecture.
    extra_compile_args=["-ffp-contract=off"],
)

setup(ext_modules=[extension], cmdclass={"build_ext": build_ext})
