## distutils: language = c++  #编译为cpp
######## distutils: sources  = lineraInv.cpp ##.pxd中定义过了
import numpy as np
cimport numpy as np #include_dirs=[numpy.get_include()],
np.import_array() #应该是说只要cimport numpy ,就加上这句

from libcpp cimport bool
from libcpp.complex cimport *
from lineEMI cimport emiInv as cEMI
from lineEMI cimport HCP,PERPX

cdef class cyEMI:
    cdef cEMI* _cthisPtr
    def __cinit__(self, 
                np.ndarray[double] xCoord,
                np.ndarray[double] yCoord,
                np.ndarray[double] zCoord_plus1,
                np.ndarray[double] sourceHeight,
                np.ndarray[double] offsetX,
                np.ndarray[double] offsetY,
                np.ndarray[np.uint64_t] configration,
                double sourceI = 1.0,
                double sourceArea =1.0,
                double sourceFreq =1.0,
                double airSigma = 1e-6):
        cdef np.ndarray[double, ndim=1, mode="c"] c_xCoord = np.ascontiguousarray(xCoord)
        cdef np.ndarray[double, ndim=1, mode="c"] c_yCoord = np.ascontiguousarray(yCoord)
        cdef np.ndarray[double, ndim=1, mode="c"] c_zCoord = np.ascontiguousarray(zCoord_plus1)
        cdef np.ndarray[double, ndim=1, mode="c"] c_sourceHeight = np.ascontiguousarray(sourceHeight)
        cdef np.ndarray[double, ndim=1, mode="c"] c_offsetX = np.ascontiguousarray(offsetX)
        cdef np.ndarray[double, ndim=1, mode="c"] c_offsetY = np.ascontiguousarray(offsetY)
        cdef np.ndarray[size_t, ndim=1, mode="c"] c_configs = np.ascontiguousarray(configration)
        self._cthisPtr = new cEMI(
                            <double *> &c_xCoord[0],<double *> &c_xCoord[0], <size_t> np.size(c_xCoord),
                            <double *> &c_yCoord[0],<double *> &c_yCoord[0], <size_t> np.size(c_yCoord),
                            <double *> &c_zCoord[0], <size_t> np.size(c_zCoord),
                            <double *> &c_sourceHeight[0], <size_t> np.size(c_sourceHeight),
                            sourceI,    sourceArea,     sourceFreq,
                            airSigma)
        self._cthisPtr.setReceiverShift(<double *> &c_offsetX[0], <double *> &c_offsetY[0])
        self._cthisPtr.setConfigration(<size_t *> &c_configs[0], <size_t> np.size(c_configs))
    def __dealloc__(self):
        del self._cthisPtr
    def __repr__(self):
        pass
    @property
    def FORWARDMOD(self):
        return False
    @property
    def INVERSEMOD(self):
        return True
    
    def setChi(self, size_t idlayer, size_t idRow, size_t idCol, COMPLEX128_t newChi):
        self._cthisPtr.setChi(idlayer, idRow, idCol, <COMPLEX128_t> newChi)
    def setChiTotal(self, np.ndarray[np.complex128_t, ndim=3] inputChi):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] inChi = np.ascontiguousarray(inputChi, dtype = np.complex128)
        self._cthisPtr.setChiTotal(<COMPLEX128_t*> &inChi[0,0,0], np.size(inputChi,0), np.size(inputChi,1), np.size(inputChi,2))
    def setSigma(self, size_t idlayer, size_t idRow, size_t idCol, COMPLEX128_t newData):
        self._cthisPtr.setSigma(idlayer, idRow, idCol, <COMPLEX128_t> newData)
    def setSigmaTotal(self, np.ndarray[np.complex128_t, ndim=3] inputData):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] inData = np.ascontiguousarray(inputData, dtype = np.complex128)
        self._cthisPtr.setSigmaTotal(<COMPLEX128_t*> &inData[0,0,0], np.size(inputData,0), np.size(inputData,1), np.size(inputData,2))
    def forwardPt(self, double xTarget, double yTarget, double zTarget, size_t channel):
        return self._cthisPtr.forwardPt(xTarget, yTarget, zTarget, channel)
    def sensElemIP(self, double x, double y, double z, size_t channel):
        return self._cthisPtr.getSensElemH(<double> x, <double> y, <double> z, <size_t> channel)
    def sensElemOP(self, double x, double y, double z, size_t channel):
        return self._cthisPtr.getSensElemE(<double> x, <double> y, <double> z, <size_t> channel)
    def genSenstiveMatrixIP(self):
        self._cthisPtr.genSenstiveMatrixIP()
    def genSenstiveMatrixOP(self):
        self._cthisPtr.genSenstiveMatrixOP()
    def forwardIP(self):
        self._cthisPtr.forwardIP()
    def forwardOP(self):
        self._cthisPtr.forwardOP()
    def getPreDataIP(self):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] outField = np.ascontiguousarray(np.zeros((self._cthisPtr.sHeightLen, self._cthisPtr.yLen, self._cthisPtr.xLen), dtype = np.complex128))
        for idChan in range(self._cthisPtr.sHeightLen):
            for idRow in range(self._cthisPtr.yLen):
                for idCol in range(self._cthisPtr.xLen):
                    outField[idChan,idRow,idCol] = self._cthisPtr.predDataIP[idChan*(self._cthisPtr.yLen*self._cthisPtr.xLen)+idRow*self._cthisPtr.xLen+idCol]
        return outField
    def getPreDataOP(self):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] outField = np.ascontiguousarray(np.zeros((self._cthisPtr.sHeightLen, self._cthisPtr.yLen, self._cthisPtr.xLen), dtype = np.complex128))
        for idChan in range(self._cthisPtr.sHeightLen):
            for idRow in range(self._cthisPtr.yLen):
                for idCol in range(self._cthisPtr.xLen):
                    outField[idChan,idRow,idCol] = self._cthisPtr.predDataOP[idChan*(self._cthisPtr.yLen*self._cthisPtr.xLen)+idRow*self._cthisPtr.xLen+idCol]
        return outField
    def setObserveData(self, np.ndarray[np.complex128_t,ndim=3] obsDataIP, np.ndarray[np.complex128_t,ndim=3] obsDataOP):
        self._cthisPtr.setObserveData(<COMPLEX128_t*> &obsDataIP[0,0,0],<COMPLEX128_t*> &obsDataOP[0,0,0], np.size(obsDataIP,0), np.size(obsDataIP,1),np.size(obsDataIP,2))

    def setLambda(self, double lambdax, double lambday, double lambdaz, double lambdam):
        self._cthisPtr.setLambda(lambdax, lambday, lambdaz, lambdam)
    def invertionIP(self):
        self._cthisPtr.invertionIP()
    def invertionOP(self):
        self._cthisPtr.invertionOP()
    def getInvModChi(self):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] model = np.ascontiguousarray(np.zeros((self._cthisPtr.zLen ,self._cthisPtr.yLen, self._cthisPtr.xLen), dtype = np.complex128))
        for idz in range(self._cthisPtr.zLen):
            for idRow in range(self._cthisPtr.yLen):
                for idCol in range(self._cthisPtr.xLen):
                    model[idz,idRow,idCol] = self._cthisPtr.modInvChiToal[idz*self._cthisPtr.rowNum*self._cthisPtr.colNum+idRow*self._cthisPtr.colNum+idCol]
        return model
    def getInvModSigma(self):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] model = np.ascontiguousarray(np.zeros((self._cthisPtr.zLen ,self._cthisPtr.yLen, self._cthisPtr.xLen), dtype = np.complex128))
        for idz in range(self._cthisPtr.zLen):
            for idRow in range(self._cthisPtr.yLen):
                for idCol in range(self._cthisPtr.xLen):
                    model[idz,idRow,idCol] = self._cthisPtr.modInvSigmaToal[idz*self._cthisPtr.rowNum*self._cthisPtr.colNum+idRow*self._cthisPtr.colNum+idCol]
        return model
    def getK3dModChi(self, int modelFlag, colorLevel=16):
        #(xLen, yLen,zLen) is differrenet with cpp code
        cdef np.ndarray[size_t, ndim=3, mode="c"] colors = np.ascontiguousarray(np.zeros((self._cthisPtr.zLen ,self._cthisPtr.yLen, self._cthisPtr.xLen), dtype = np.uint64))
        cdef double maxChi
        cdef double minChi
        if (modelFlag == self.FORWARDMOD):
            self._cthisPtr.getPlotDataK3d(self._cthisPtr.modChi, <size_t*> &colors[0,0,0], <size_t> colorLevel, <double*> &maxChi,<double*> &minChi, self._cthisPtr.zLen, self._cthisPtr.yLen, self._cthisPtr.xLen)
            return colors, maxChi, minChi
        elif(modelFlag == self.INVERSEMOD):
            self._cthisPtr.getPlotDataK3d(self._cthisPtr.modInvChiToal, <size_t*> &colors[0,0,0], <size_t> colorLevel, <double*> &maxChi,<double*> &minChi, self._cthisPtr.zLen, self._cthisPtr.yLen, self._cthisPtr.xLen)
            return colors, maxChi, minChi
        else:
            print("ErrorInput,Should be:\n      A.getModChi(A.FORWARDMOD) or A.getModChi(A.INVERSEMOD)")
    
    def getK3dModSigma(self, int modelFlag, colorLevel=16):
        #(xLen, yLen,zLen) is differrenet with cpp code
        cdef np.ndarray[size_t, ndim=3, mode="c"] colors = np.ascontiguousarray(np.zeros((self._cthisPtr.zLen ,self._cthisPtr.yLen, self._cthisPtr.xLen), dtype = np.uint64))
        cdef double maxChi
        cdef double minChi
        if (modelFlag == self.FORWARDMOD):
            self._cthisPtr.getPlotDataK3d(self._cthisPtr.modSigma, <size_t*> &colors[0,0,0], <size_t> colorLevel, <double*> &maxChi,<double*> &minChi, self._cthisPtr.zLen, self._cthisPtr.yLen, self._cthisPtr.xLen)
            return colors, maxChi, minChi
        elif(modelFlag == self.INVERSEMOD):
            self._cthisPtr.getPlotDataK3d(self._cthisPtr.modInvSigmaToal, <size_t*> &colors[0,0,0], <size_t> colorLevel, <double*> &maxChi,<double*> &minChi, self._cthisPtr.zLen, self._cthisPtr.yLen, self._cthisPtr.xLen)
            return colors, maxChi, minChi
        else:
            print("ErrorInput,Should be:\n      A.getModSigma(A.FORWARDMOD) or A.getModSigma(A.INVERSEMOD)")
    def reGenSensOP(self, int mod):
        self._cthisPtr.reGenSens_OP(mod)
    def setFreq(self, double freq):
        self._cthisPtr.sourceFreq = freq