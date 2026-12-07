#编译得到.so
from distutils.core import setup, Extension

from matplotlib.pyplot import annotate
from Cython.Build import cythonize
import numpy
import os
os.environ["CC"] = "g++"
os.environ["CXX"] = "g++"
setup(ext_modules = cythonize(Extension(
    'lineEMI',#.so文件放在哪儿：当前文件夹Primes.so
    sources=['lineEMI.pyx'],
    language='c++',
    include_dirs=[numpy.get_include(),
                    "/usr/include/eigen3/",
                    "/opt/Libs_jintai/libSolverMUMPS/",],
    library_dirs=["/opt/fftw/lib", 
                    "/opt/Libs_jintai/libSolverMUMPS",],
    libraries=["fftw3","m",
                "solverMUMPS"],
    extra_compile_args=["-O3", "-DEIGEN_NO_DEBUG",
                  ],
    extra_link_args=[]
    ),
    annotate = False))
#run in terminal
#clear&& python setup.py build_ext --inplace && rm -rf build 
# "/opt/Libs_jintai/libsolverMUMPS",
# rm -rf lineEMI.cpython-39-x86_64-linux-gnu.so && clear&& python setup.py build_ext --inplace && rm -rf build 
#                

#   "-m64",  "-I/opt/intel/oneapi/mkl/2022.0.2/include"
#这里有什么东西是多余的？导致报错
# extra_link_args=["-L/opt/intel/oneapi/mkl/2022.0.2/lib/intel64", "-lmkl_scalapack_lp64", "-Wl,--no-as-needed", "-lmkl_cdft_core", "-lmkl_intel_lp64", "-lmkl_intel_thread", "-lmkl_core", "-lmkl_blacs_intelmpi_lp64", "-liomp5", "-lpthread", "-lm", "-ldl"]