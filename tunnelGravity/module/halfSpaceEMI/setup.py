#编译得到.so
from distutils.core import setup, Extension

from matplotlib.pyplot import annotate
from Cython.Build import cythonize
import numpy

setup(ext_modules = cythonize(Extension(
    'lineEMI',#.so文件放在哪儿：当前文件夹Primes.so
    sources=['lineEMI.pyx'],
    language='c++',
    include_dirs=[numpy.get_include(),
                    "/usr/include/eigen3/"],
    library_dirs=["/opt/fftw/lib"],
    libraries=["fftw3","m"],
    extra_compile_args=["-O3", "-DEIGEN_NO_DEBUG",
                "-m64",  "-I/opt/intel/oneapi/mkl/2022.0.2/include"],
    extra_link_args=["-L/opt/intel/oneapi/mkl/2022.0.2/lib/intel64", "-lmkl_rt", "-Wl,--no-as-needed", "-lpthread", "-lm", "-ldl"],
    ),
    annotate = False))
#run in terminal
#clear&& python setup.py build_ext --inplace && rm -rf build 