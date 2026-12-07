#编译得到.so
from distutils.core import setup, Extension

from matplotlib.pyplot import annotate
from Cython.Build import cythonize
import numpy

setup(ext_modules = cythonize(Extension(
    'halfSpace',#.so文件放在哪儿：当前文件夹Primes.so
    sources=['halfSpace.pyx'],
    language='c++',
    include_dirs=[numpy.get_include()],
    library_dirs=[],
    libraries=[],
    extra_compile_args=[],
    extra_link_args=[]),
    annotate = True))
#run in terminal
#clear&& python setup.py build_ext --inplace && rm -rf build 