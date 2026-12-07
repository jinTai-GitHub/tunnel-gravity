## distutils: language = c++  #编译为cpp
######## distutils: sources  = lineraInv.cpp ##.pxd中定义过了
import numpy as np
cimport numpy as np #include_dirs=[numpy.get_include()],
np.import_array() #应该是说只要cimport numpy ,就加上这句

from libcpp cimport bool
from libcpp.complex cimport *
from libcpp.string cimport *
ctypedef double complex COMPLEX128_t #z这个竟然对应cpp complex
cdef extern from "/home/jintai/proj/linearInv/module/subModule/hankel/filter.h":
    cdef:
        struct filter:##cpp code 里面一定要定义空初始函数filter(),定义两个，这里不用
            size_t len
            double* base
            double* j0
            double* j1
            filter(size_t d, double* baseIn,  double* j0In, double* j1In)
        filter anderson801_1982()
cdef extern from "/home/jintai/proj/linearInv/module/subModule/halfSpaceField/halfSpace.h":
    cdef:
        void EVMDhalfSpace(double& xx, double& yy, double& zz, COMPLEX128_t* outF, filter& filt, double& freq, double& sourceI, double& sourceS, double& sigma0, double& sourceH)
        void EHMDhalfSpace(double& xx, double& yy, double& zz, COMPLEX128_t* outF, filter& filt, double& freq, double& sourceI, double& sourceS, double& sigma0, double& sourceH)

def EVMDField(double xx, double yy, double zz, double freq=1e5, double sourceI=1.0, double sourceS=1.0, double sigma0=0.01, double sourceH=-0.15):
    cdef np.ndarray[np.complex128_t, ndim=1, mode="c"] outField = np.zeros(3,dtype= np.complex128)
    cdef filter filt01 = anderson801_1982()
    EVMDhalfSpace(xx, yy, zz, <COMPLEX128_t*> &outField[0], filt01, freq,sourceI,sourceS,sigma0,sourceH)
    return outField
def EHMDField(double xx, double yy, double zz, double freq=1e5, double sourceI=1.0, double sourceS=1.0, double sigma0=0.01, double sourceH=-0.15):
    cdef np.ndarray[np.complex128_t, ndim=1, mode="c"] outField = np.zeros(3,dtype= np.complex128)
    cdef filter filt01 = anderson801_1982()
    EHMDhalfSpace(xx, yy, zz, <COMPLEX128_t*> &outField[0], filt01, freq,sourceI,sourceS,sigma0,sourceH)
    return outField