import numpy

try:
    from setuptools import Extension, setup
except ModuleNotFoundError as error:
    if error.name != "setuptools":
        raise
    # The pinned Python 3.9 pipeline builds in place without setuptools.
    from distutils.core import Extension, setup


setup(
    name="ceres-marsh",
    version="1.0",
    ext_modules=[
        Extension(
            "Marsh",
            sources=["Marsh.c"],
            libraries=["gsl", "gslcblas", "m"],
            include_dirs=[numpy.get_include()],
        ),
    ],
)
