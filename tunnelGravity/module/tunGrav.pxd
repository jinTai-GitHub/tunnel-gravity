import numpy as np
cimport numpy as np #include_dirs=[numpy.get_include()],
np.import_array()#应该是说只要cimport numpy ,就加上这句
from eigency.core cimport *
from libcpp cimport bool #使用bool类型
from libcpp cimport complex

ctypedef double complex COMPLEX128_t #z这个竟然对应cpp complex

cdef extern from "tunInv.cpp":
   pass
cdef extern from "tunInv.h" namespace "linearInv":
    cdef:
        const double M_mu0
        const double M_epsilon0
        const size_t HCP
        const size_t PERPX
        const size_t WALL_HCP
        const size_t WALL_PERPX

    cdef cppclass emiInv:
        double sourceI
        double sourceS
        double airSigma
        double sourceFreq
        double *sLocx
        double *sLocy
        double *sLocz
        size_t sLocLen
        size_t channelLen 
        size_t *configration

        double* xgridArr # cube grid vec x-direction
        double* ygridArr_Plus1 # 
        double* zgridArr_Plus1
        size_t xLen 
        size_t colNum #equal to xLen cube Num in x- direction
        size_t yLen 
        size_t rowNum #equal to yLen
        size_t zLen

        double dxChi#interval of grid in x- direction
        double* dyChi
        double* dzChi#每层厚度不同

        #grid of receivers
        double* resxGridArr#normally equal to xgrid
        double* resyGridArr#normally equal to ygrid

        # distance between transmitter and receiver
        double* receShift_x#发射点与接受点的相对位置 发射点0. 接受点 0+shift
        double* receShift_y
        double* receShift_z

        double lambdax
        double lambday
        double lambdaz
        double lambdam

        double c_error
        double epsilon_error
        double delta_error
        #敏感度矩阵
        COMPLEX128_t * sensMatH
        COMPLEX128_t * sensMatH_F
        COMPLEX128_t * sensMatE
        COMPLEX128_t * sensMatE_F
        #模型参数矩阵
        COMPLEX128_t * modChi
        COMPLEX128_t * modChi_F
        COMPLEX128_t * modSigma
        COMPLEX128_t * modSigma_F
        #预测数据
        COMPLEX128_t * predDataIP_F
        COMPLEX128_t * predDataIP
        COMPLEX128_t * predDataOP_F
        COMPLEX128_t * predDataOP
        double div_Value #BACKFORWARD 
        #----------------------------
        # COMPLEX128_t* obsDataIP
        # COMPLEX128_t* obsDataOP
        # size_t obsData_rowN
        # size_t obsData_colN
        # size_t obsData_channelN
        # COMPLEX128_t* obsDataIP_F
        # COMPLEX128_t* obsDataOP_F

        COMPLEX128_t* modInvChi 
        COMPLEX128_t* modInvChi_F 
        COMPLEX128_t* modInvSigma 
        COMPLEX128_t* modInvSigma_F 


        emiInv() 
        emiInv(double* xgridArr, size_t xLen,
                double* ygridArr_Plus1, size_t yLenPlus1,
                double* zgridArr_Plus1, size_t zLenPlus1,
                double channelSize,
                double sourceI, double sourceS, double sourceFreq, 
                double airSigma)
        COMPLEX128_t forwardPt(const double &xTarget, const double &yTarget, const double &zTarget, const size_t &channel)
        void setSourceLoc(double* xLocs, double* yLocs, double* zLocs, size_t yzCLen, size_t xLen)
        void setConfigration(size_t* configs, size_t configLen)
        void setOffset(double* xOffset, double* yOffset, double* zOffset, size_t inLen)
        void setChiTotal(COMPLEX128_t* chiArr, size_t layerN, size_t lineN, size_t cubeN)
        void setChi(size_t layerID, size_t lineID, size_t cubeID, COMPLEX128_t chi)
        void setSigmaTotal(COMPLEX128_t* inData, size_t layerN, size_t lineN, size_t cubeN)
        void setSigma(size_t layerID, size_t lineID, size_t cubeID, COMPLEX128_t inData)
        void setLambda(double lambdax, double lambday, double lambdaz, double lambdam)
        COMPLEX128_t getSensElemH(double x, double y, double z,double sLocx, double sLocy, double sLocz, size_t channel)#简化的公式
        COMPLEX128_t getSensElemE(double x, double y, double z,double sLocx, double sLocy, double sLocz, size_t channel)#半空间k!=0

        void getPlotDataK3d(COMPLEX128_t* inModel, size_t* colors, size_t levelN, double* outMaxChi, double* outMinChi, size_t depN, size_t rowN, size_t colN)
        
        void initFFT(size_t TYPEconfig)
        void genSenstiveMatrixIP()
        void genSenstiveMatrixOP()
        void forwardIP()
        void forwardOP()

        void setObserveData(COMPLEX128_t* obsDataIP, COMPLEX128_t* obsDataOP, size_t Nc, size_t Nx)
        void genThicknessMatrix()
        void genSmoothMatrixDy()
        void genSmoothMatrixDz()
        void getGmatH(size_t idkx, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN)
        void getGmatE(size_t idkx, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN)
        void genDiracDeltaFunMatrix()
        void inversionKx(size_t idKx, size_t dataType)
        void inversionIP(size_t addStart, size_t addEnd)
        void inversionOP()
        void setZeroZone(double ymin, double ymax, double zmin, double zmax)
        void genZeroZoneIndex()
        void inversionKx_multiPara_dtdx(size_t idKx,double &alphaX, double &alphaY, double &alphaZ, double &betaX, Map[MatrixXd] alphaLog, Map[VectorXd] betaLog, size_t &maxLoop, size_t dataType)
        void setError(double c_error, double omega_error, double epsilon_error,double delta_error)
        void inversionIP_multiPara(Map[ArrayXd] bList_X,
                        Map[ArrayXd] aList_X,
                        Map[ArrayXd] aList_Y,
                        Map[ArrayXd] aList_Z,
                        double* alphaLogs,
                        double* betaLogs,
                        size_t maxLoop,
                        size_t addStart, size_t addEnd)
        void inversionWithPara_Kx(size_t idKx, double &alphaX, double &alphaY, double &alphaZ, double &betaX, size_t dataType)
        void inversionWithPara(Map[ArrayXd] bList_X,
                        Map[ArrayXd] aList_X,
                        Map[ArrayXd] aList_Y,
                        Map[ArrayXd] aList_Z,
                        size_t addStart, size_t addEnd)