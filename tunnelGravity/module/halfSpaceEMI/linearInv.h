#ifndef linearInv_H
#define linearInv_H
#define EIGEN_USE_MKL_ALL //Eigen 使用intel mkl 计算
#define EIGEN_VECTORIZE_SSE4_2 //Eigen 矢量化 
#include <iostream>
#include "/home/jintai/proj/linearInv/module/subModule/coordIndex.h"
#include "/home/jintai/proj/linearInv/module/subModule/hankel/filter.h"
#include "/home/jintai/proj/linearInv/module/subModule/halfSpaceField/halfSpace.h"
#include <complex>    /* Standard Library of Complex Numbers */
#include "/opt/fftw/include/fftw3.h"
#include <Eigen/Dense>  /*线性代数库，编译参数：   -I /usr/include/eigen3/    */
#include <Eigen/Core>
#include <algorithm> //找最大值和最小值
typedef std::complex<double> COMPLEX128_t;
using namespace std::complex_literals;
namespace linearInv {
const double M_mu0 = 4*M_PI*1e-7;// M_PI 
const double M_epsilon0 = 8.854187816292039e-12;
const size_t HCP=0;
const size_t PERPX=1;

class emiInv{
public:
double sourceI;
double sourceS;
double airSigma;
double sourceFreq;
double *sHeight; size_t sHeightLen; //源高度
size_t *configration;

double* xgridArr; // cube grid vec x-direction
double* ygridArr; // 
double* zgridArr_Plus1;
size_t xLen; size_t colNum; //equal to xLen cube Num in x- direction
size_t yLen; size_t rowNum; //equal to yLen
size_t zLen;

double dxChi;//interval of grid in x- direction
double dyChi;
double* dzChi;//每层厚度不同

//grid of receivers
double* resxGridArr;//normally equal to xgrid
double* resyGridArr;//normally equal to ygrid

/* distance between transmitter and receiver*/
double* receShift_x;//发射点与接受点的相对位置 发射点0. 接受点 0+shift
double* receShift_y;
filter filt;
//敏感度矩阵
COMPLEX128_t * sensMatH;
COMPLEX128_t * sensMatH_F;
COMPLEX128_t * sensMatE;
COMPLEX128_t * sensMatE_F;
//模型参数矩阵
COMPLEX128_t * modChi;
COMPLEX128_t * modChi_F;
COMPLEX128_t * modSigma;
COMPLEX128_t * modSigma_F;
//预测数据
COMPLEX128_t * predDataIP_F;
COMPLEX128_t * predDataIP;
COMPLEX128_t * predDataOP_F;
COMPLEX128_t * predDataOP;
double div_Value; //BACKFORWARD 

fftw_plan planForwardSensH;
fftw_plan planForwardSensE;
fftw_plan planForward_chi;
fftw_plan planForward_sigma;
fftw_plan planBackwardIP;
fftw_plan planBackwardOP;
//观测数据--反演
double lambdax;
double lambday;
double lambdaz;
double lambdam;
/*obverse data*/
COMPLEX128_t* obsDataIP;
COMPLEX128_t* obsDataOP;
size_t obsData_rowN;
size_t obsData_colN;
size_t obsData_channelN;
COMPLEX128_t* obsDataIP_F;
COMPLEX128_t* obsDataOP_F;

//extebnd to size (rowNumResived, colNum) filled with Zero;
COMPLEX128_t* diracVecExtend_X;
COMPLEX128_t* diracVecExtend_Xfreq;
COMPLEX128_t* diracVecExtend_Y;
COMPLEX128_t* diracVecExtend_Yfreq;

Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> matSmooth_LtL;
Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> matThick_DtD;
Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> matThick_D;

COMPLEX128_t* modInvChi; //最小二乘解of size (rowNumResived, colNum)
COMPLEX128_t* modInvChi_F ; //最小二乘解
COMPLEX128_t* modInvSigma; //最小二乘解of size (rowNumResived, colNum)
COMPLEX128_t* modInvSigma_F; //最小二乘解

COMPLEX128_t* modInvChiToal; //size(zLen,yLen,xLen)
COMPLEX128_t* modInvSigmaToal; //size(zLen,yLen,xLen)
fftw_plan planBackwardChi ;//最小二乘解
fftw_plan planBackwardSigma ;
//----------------------------


emiInv();
~emiInv();
emiInv(double* xgridArr, double* resxGridArr, size_t xLen,
                double* ygridArr, double* resyGridArr, size_t yLen,
                double* zgridArr_Plus1, size_t zLenPlus1,
                double* sHeightArr, size_t sHeightArrLen,
                double sourceI, double sourceS, double sourceFreq, 
                double airSigma);
COMPLEX128_t forwardPt(const double &xTarget, const double &yTarget, const double &zTarget, const size_t &channel);

void setConfigration(size_t* configs, size_t configLen);
void setReceiverShift(double* shiftx, double* shifty );
void setChiTotal(COMPLEX128_t* chiArr, size_t layerN, size_t lineN, size_t cubeN);
void setChi(size_t layerID, size_t lineID, size_t cubeID, COMPLEX128_t chi);
void setSigmaTotal(COMPLEX128_t* inData, size_t layerN, size_t lineN, size_t cubeN);
void setSigma(size_t layerID, size_t lineID, size_t cubeID, COMPLEX128_t inData);
void setLambda(double lambdax, double lambday, double lambdaz, double lambdam);
void setObserveData(COMPLEX128_t* obsDataIP,COMPLEX128_t* obsDataOP, size_t channelN, size_t rowN, size_t colN);

void genSenstiveMatrixIP();
void genSenstiveMatrixOP();
void forwardIP();
void forwardOP();
COMPLEX128_t getSensElemH(double x, double y, double z, size_t channel);//简化的公式
COMPLEX128_t getSensElemE(double x, double y, double z, size_t channel);//全空间k!=0
//invertion
void genDiracDeltaFunMatrix_1d();
void genSmoothMatrix_2d();
void genThicknessMatrix_2d();
void getGmatH(size_t idkRow, size_t idkCol, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN);
void getGmatE(size_t idkRow, size_t idkCol, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN);
void inversionKxyIP(size_t idkRow, size_t idkCol);
void inversionKxyOP(size_t idkRow, size_t idkCol);
void invertionIP();
void invertionOP();
void getPlotDataK3d(COMPLEX128_t* inModel, size_t* colors, size_t levelN, double* outMaxChi, double* outMinChi, size_t depN, size_t rowN, size_t colN);
COMPLEX128_t getSensElemE_2(double x, double y, double z, size_t channel);//全空间k!=0
COMPLEX128_t getSensElemE_3(double x, double y, double z, size_t channel);//半空间
void reGenSens_OP(size_t mod);
};//end class

}//end namespace

#endif