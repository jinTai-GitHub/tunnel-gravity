## distutils: language = c++  #编译为cpp
######## distutils: sources  = lineraInv.cpp ##.pxd中定义过了
import numpy as np
cimport numpy as np #include_dirs=[numpy.get_include()],
np.import_array() #应该是说只要cimport numpy ,就加上这句

from libcpp cimport bool
from libcpp.complex cimport *
from tunGrav cimport emiInv as cEMI
from tunGrav cimport HCP,PERPX,WALL_HCP,WALL_PERPX

cdef class cyEMI:
    cdef cEMI* _cthisPtr
    def __cinit__(self, 
                np.ndarray[double] xCoord,
                np.ndarray[double] yCoord_plus1,
                np.ndarray[double] zCoord_plus1,
                np.ndarray[double] offsetX,
                np.ndarray[double] offsetY,
                np.ndarray[double] offsetZ,
                np.ndarray[np.uint64_t] configration,
                double sourceI = 1.0,
                double sourceArea =1.0,
                double sourceFreq =1.0,
                double airSigma = 1e-8):
        cdef np.ndarray[double, ndim=1, mode="c"] c_xCoord = np.ascontiguousarray(xCoord)
        cdef np.ndarray[double, ndim=1, mode="c"] c_yCoord = np.ascontiguousarray(yCoord_plus1)
        cdef np.ndarray[double, ndim=1, mode="c"] c_zCoord = np.ascontiguousarray(zCoord_plus1)
        cdef np.ndarray[double, ndim=1, mode="c"] c_offsetX = np.ascontiguousarray(offsetX)
        cdef np.ndarray[double, ndim=1, mode="c"] c_offsetY = np.ascontiguousarray(offsetY)
        cdef np.ndarray[double, ndim=1, mode="c"] c_offsetZ = np.ascontiguousarray(offsetZ)
        cdef np.ndarray[size_t, ndim=1, mode="c"] c_configs = np.ascontiguousarray(configration)
        self._cthisPtr = new cEMI(
                            <double *> &c_xCoord[0], <size_t> np.size(c_xCoord),
                            <double *> &c_yCoord[0], <size_t> np.size(c_yCoord),
                            <double *> &c_zCoord[0], <size_t> np.size(c_zCoord),
                            <size_t> np.size(c_configs),
                            sourceI,    sourceArea,     sourceFreq,
                            airSigma)
        self._cthisPtr.setOffset(<double *> &c_offsetX[0], <double *> &c_offsetY[0], <double *> &c_offsetZ[0], np.size(c_offsetX))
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
    def sensElemIP(self,  double Rx, double Ry, double Rz, double Tx, double Ty, double Tz, size_t channel):
        return self._cthisPtr.getSensElemH(<double> Rx, <double> Ry, <double> Rz,<double> Tx, <double> Ty, <double> Tz, <size_t> channel)
    def sensElemOP(self, double Tx, double Ty, double Tz, double Rx, double Ry, double Rz, size_t channel):
        return self._cthisPtr.getSensElemE(<double> Rx, <double> Ry, <double> Rz,<double> Tx, <double> Ty, <double> Tz, <size_t> channel)
    def setFreq(self, double freq):
        self._cthisPtr.sourceFreq = freq
    def setLambda(self, double lambdax, double lambday, double lambdaz, double lambdam):
        self._cthisPtr.setLambda(lambdax, lambday, lambdaz, lambdam)    
    def setSourceLoc(self,np.ndarray[double, ndim=2] xCoord,
                    np.ndarray[double, ndim=1] yCoord,
                    np.ndarray[double, ndim=1] zCoord):
        cdef np.ndarray[double, ndim=2, mode="c"] c_xCoord = np.ascontiguousarray(xCoord)
        cdef np.ndarray[double, ndim=1, mode="c"] c_yCoord = np.ascontiguousarray(yCoord)
        cdef np.ndarray[double, ndim=1, mode="c"] c_zCoord = np.ascontiguousarray(zCoord)
        self._cthisPtr.setSourceLoc(<double *> &c_xCoord[0,0], <double *> &c_yCoord[0], <double *> &c_zCoord[0], <size_t> np.size(c_xCoord,0), <size_t> np.size(c_xCoord,1))
    # def genPlan(self):
    #     self._cthisPtr.initFFT()
    # def genSenstiveMatrixIP(self):
    #     self._cthisPtr.genSenstiveMatrixIP()
    def runPredIP(self):
        self._cthisPtr.forwardIP()
    # def genSenstiveMatrixOP(self):
    #     self._cthisPtr.genSenstiveMatrixOP()
    def runPredOP(self):
        self._cthisPtr.forwardOP()
    def getPreDataIP(self):
        cdef np.ndarray[np.complex128_t, ndim=2, mode="c"] outField = np.ascontiguousarray(np.zeros((self._cthisPtr.channelLen, self._cthisPtr.xLen), dtype = np.complex128))
        for idChan in range(self._cthisPtr.channelLen):
            for idCol in range(self._cthisPtr.xLen):
                outField[idChan,idCol] = self._cthisPtr.predDataIP[idChan*self._cthisPtr.xLen+idCol]
        return outField
    def getPreDataOP(self):
        cdef np.ndarray[np.complex128_t, ndim=2, mode="c"] outField = np.ascontiguousarray(np.zeros((self._cthisPtr.channelLen, self._cthisPtr.xLen), dtype = np.complex128))
        for idChan in range(self._cthisPtr.channelLen):
            for idCol in range(self._cthisPtr.xLen):
                outField[idChan,idCol] = self._cthisPtr.predDataOP[idChan*self._cthisPtr.xLen+idCol]
        return outField

    def getInvModChi(self):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] model = np.ascontiguousarray(np.zeros((self._cthisPtr.zLen ,self._cthisPtr.yLen, self._cthisPtr.xLen), dtype = np.complex128))
        for idz in range(self._cthisPtr.zLen):
            for idRow in range(self._cthisPtr.yLen):
                for idCol in range(self._cthisPtr.xLen):
                    model[idz,idRow,idCol] = self._cthisPtr.modInvChi[idz*self._cthisPtr.rowNum*self._cthisPtr.colNum+idRow*self._cthisPtr.colNum+idCol]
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
            self._cthisPtr.getPlotDataK3d(self._cthisPtr.modInvChi, <size_t*> &colors[0,0,0], <size_t> colorLevel, <double*> &maxChi,<double*> &minChi, self._cthisPtr.zLen, self._cthisPtr.yLen, self._cthisPtr.xLen)
            return colors, maxChi, minChi
        else:
            print("ErrorInput,Should be:\n      A.getModChi(A.FORWARDMOD) or A.getModChi(A.INVERSEMOD)")

    def setObsData(self,np.ndarray[np.complex128_t, ndim=2] obsIP,
                    np.ndarray[np.complex128_t, ndim=2] obsOP):
        cdef np.ndarray[np.complex128_t, ndim=2, mode="c"] c_inIP = np.ascontiguousarray(obsIP)
        cdef np.ndarray[np.complex128_t, ndim=2, mode="c"] c_inOP = np.ascontiguousarray(obsOP)
        self._cthisPtr.setObserveData(<COMPLEX128_t*> &c_inIP[0,0], <COMPLEX128_t*> &c_inOP[0,0], <size_t> np.size(obsIP,0), <size_t> np.size(obsIP,1))
    def invertionIP(self,int idStart, int idEnd):
        self._cthisPtr.inversionIP(<size_t> idStart, <size_t> idEnd)
    def invertionOP(self):
        self._cthisPtr.inversionOP()
    def setZeroZone(self,double ymin, double ymax, double zmin, double zmax):
        self._cthisPtr.setZeroZone(<double> ymin, <double> ymax, <double> zmin, <double> zmax)
    def setError(self, double c_error, double omega_error, double epsilon_error,double delta_error):
        self._cthisPtr.setError(c_error, omega_error, epsilon_error, delta_error)
    def inversionIP_multiPara(self,np.ndarray[np.float64_t] bList,
                                    np.ndarray[np.float64_t] aList_X,
                                    np.ndarray[np.float64_t] aList_Y,
                                    np.ndarray[np.float64_t] aList_Z,
                                    size_t maxLoop,
                                    int idStart, int idEnd):
        cdef np.ndarray[np.float64_t, ndim=3, mode="c"] alphaLogs = np.ascontiguousarray(np.zeros((self._cthisPtr.xLen, maxLoop,3), dtype = np.float64))

        cdef np.ndarray[np.float64_t, ndim=2, mode="c"] betaLogs = np.ascontiguousarray(np.zeros((self._cthisPtr.xLen, maxLoop), dtype = np.float64))

        self._cthisPtr.inversionIP_multiPara(Map[ArrayXd](bList),
                        Map[ArrayXd](aList_X),
                        Map[ArrayXd](aList_Y),
                        Map[ArrayXd](aList_Z),
                        <double*> &alphaLogs[0,0,0],
                        <double*> &betaLogs[0,0],
                        <size_t> maxLoop,
                        <size_t> idStart, <size_t> idEnd)
        return bList, aList_X, aList_Y, aList_Z, alphaLogs, betaLogs
    def inversionWithPara(self,np.ndarray[np.float64_t] bList,
                                    np.ndarray[np.float64_t] aList_X,
                                    np.ndarray[np.float64_t] aList_Y,
                                    np.ndarray[np.float64_t] aList_Z,
                                    size_t maxLoop,
                                    int idStart, int idEnd):
        self._cthisPtr.inversionWithPara(Map[ArrayXd](bList),
                        Map[ArrayXd](aList_X),
                        Map[ArrayXd](aList_Y),
                        Map[ArrayXd](aList_Z),
                        <size_t> idStart, <size_t> idEnd)