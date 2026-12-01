from setuptools import setup, Extension
from Cython.Build import cythonize
import numpy as np

extensions = [
    Extension(
        "bedcmmPitch.cy_impl",
        ["bedcmmPitch/cy_impl.pyx"],
        include_dirs=[np.get_include()],
        language="c",
        )
]

setup(
    ext_modules=cythonize(extensions, compiler_directives={'language_level': "3"}),
    packages=['bedcmmPitch']
)