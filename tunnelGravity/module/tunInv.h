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
#include <Eigen/Sparse>
#include <unsupported/Eigen/MatrixFunctions>
#include "/home/jintai/proj/linearInv/module/subModule/getTriElems.h"
#include "/opt/Libs_jintai/libSolverMUMPS/solverMUMPS.h"
#include <algorithm> //找最大值和最小值
#include <vector> /*动态数组*/
#include "/home/jintai/proj/linearInv/module/moduleTunnel/multiPara.h"/*多参数正则化*/
/*throw error*/
#include <stdio.h>
#include <stdlib.h>
#define NDEBUG        //可以禁止断言assert防止内存开销
#include <assert.h>

typedef std::complex<double> COMPLEX128_t;
using namespace std::complex_literals;
namespace linearInv {
const double M_mu0 = 4*M_PI*1e-7;// M_PI 
const double M_epsilon0 = 8.854187816292039e-12;
const size_t HCP=0;
const size_t PERPX=1;
const size_t WALL_HCP=2;
const size_t WALL_PERPX=3;
const int NOT_EXIST = -2333;

const size_t TYPE_IP =1;
const size_t TYPE_OP =2;

class emiInv{
public:
double sourceI;
double sourceS;
double airSigma;
double sourceFreq;
double *sLocx;
double *sLocy;
double *sLocz;
size_t sLocLen;
size_t channelLen; //通道数
size_t *configration; //通道装置

double* xgridArr; // cube grid vec x-direction
double* ygridArr_Plus1; // 
double* zgridArr_Plus1;
size_t xLen; size_t colNum; //equal to xLen cube Num in x- direction
size_t yLen; size_t rowNum; //equal to yLen
size_t zLen;

double dxChi;//interval of grid in x- direction
double* dyChi;
double* dzChi;//每层厚度不同

//grid of receivers
double* resxGridArr;//normally equal to xgrid
double* resyGridArr;//normally equal to ygrid

/* distance between transmitter and receiver*/
double* receShift_x; //发射点与接受点的相对位置 发射点0. 接受点 0+shift
double* receShift_y;
double* receShift_z;
filter filt;

double lambdax;
double lambday;
double lambdaz;
double lambdam;
double base_mx=1.0, base_my=1.0, base_mz=1.0, base_mi=1.0, base_sym=1.0;

double c_error;
double epsilon_error;
double delta_error;
double omega_error;
double* alphaLog;
double* betaLog;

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
/*obverse data*/
COMPLEX128_t* obsDataIP;//理论上来说这个可以删除，不需要数据的纯空间域
COMPLEX128_t* obsDataOP;
size_t obsDataNx;
size_t obsDataNc;
COMPLEX128_t* obsDataIP_F;
COMPLEX128_t* obsDataOP_F;

// //extebnd to size (rowNumResived, colNum) filled with Zero;
COMPLEX128_t* diracX;
COMPLEX128_t* diracX_F;

Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matSmoothDy_L;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matSmoothDz_L;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matSmoothDy_LtL;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matSmoothDz_LtL;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matThick_D;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matThick_DtD;

Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matDis_W;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matDis_WtW;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matSym_W;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matSym_WtW;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> matSym_WtWSmat;

Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> SmatMy;
Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> SmatMz;
Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> SmatMm;
Eigen::MatrixXcd SmatMx_Dense_B_const;
Eigen::MatrixXcd SmatMx_Dense_B;
Eigen::MatrixXcd SmatMy_Dense_B;
Eigen::MatrixXcd SmatMz_Dense_B;

std::vector<COMPLEX128_t*> BmatVec;/*光滑矩阵的1/2次方*/

COMPLEX128_t* modInvChi; //最小二乘解of size (rowNumResived, colNum)
COMPLEX128_t* modInvChi_F ; //最小二乘解
COMPLEX128_t* modInvSigma; //最小二乘解of size (rowNumResived, colNum)
COMPLEX128_t* modInvSigma_F; //最小二乘解

fftw_plan planBackwardChi ;//最小二乘解
fftw_plan planBackwardSigma ;

bool* isIPInvFinished;
bool* isZeroElem;
size_t* origonIDs; /* 减小后的 Nz*Ny-zeroElemNum 向量 在原来NyNz截面的id*/
int* newIDs;  /* NyNz截面向量减小后的 的new id, -1为不存在*/
size_t zeroElemNum;
//----------------------------
emiInv();
~emiInv();
emiInv(double* xgridArr,  size_t xLen,
        double* ygridArr_Plus1, size_t yLenPlus1,
        double* zgridArr_Plus1, size_t zLenPlus1,
        double channelSize,
        double sourceI, double sourceS, double sourceFreq, 
        double airSigma);
COMPLEX128_t forwardPt(const double &xTarget, const double &yTarget, const double &zTarget, const size_t &channel);
void setSourceLoc(double* xLocs, double* yLocs, double* zLocs, size_t yzCLen, size_t xLen);
void setConfigration(size_t* configs, size_t configLen);
void setOffset(double* xOffset, double* yOffset, double* zOffset, size_t inLen);
void setChiTotal(COMPLEX128_t* chiArr, size_t layerN, size_t lineN, size_t cubeN);
void setChi(size_t layerID, size_t lineID, size_t cubeID, COMPLEX128_t chi);
void setSigmaTotal(COMPLEX128_t* inData, size_t layerN, size_t lineN, size_t cubeN);
void setSigma(size_t layerID, size_t lineID, size_t cubeID, COMPLEX128_t inData);
void setLambda(double lambdax, double lambday, double lambdaz, double lambdam);
COMPLEX128_t getSensElemH(double x, double y, double z, double sLocx, double sLocy, double sLocz, size_t channel);//简化的公式
COMPLEX128_t getSensElemE(double x, double y, double z, double sLocx, double sLocy, double sLocz, size_t channel);//全空间k!=0
//invertion
void getPlotDataK3d(COMPLEX128_t* inModel, size_t* colors, size_t levelN, double* outMaxChi, double* outMinChi, size_t depN, size_t rowN, size_t colN);
void initFFT(size_t TYPEconfig);
void genSenstiveMatrixIP();
void genSenstiveMatrixOP();
void forwardIP();
void forwardOP();

void setObserveData(COMPLEX128_t* obsDataIP, COMPLEX128_t* obsDataOP, size_t Nc, size_t Nx);
void genThicknessMatrix();
void genDistanceMatrix();
void genSmoothMatrixDy();
void genSmoothMatrixDz();
void genSymmetricMatrix(double zTunnelLoc);

void getGmatH(size_t idkx, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN);
void getGmatE(size_t idkx, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN);
void genDiracDeltaFunMatrix();
void inversionKx(size_t idKx, size_t dataType);
void inversionKx_multiPara_dtdx(size_t idKx, double &alphaX, double &alphaY, double &alphaZ, double &betaX, Eigen::Map<Eigen::MatrixXd> alphaLog, Eigen::Map<Eigen::VectorXd> betaLog, size_t &maxLoop, size_t dataType);
void inversionIP_multiPara(Eigen::Map<Eigen::ArrayXd> bList_X,
                        Eigen::Map<Eigen::ArrayXd> aList_X,
                        Eigen::Map<Eigen::ArrayXd> aList_Y,
                        Eigen::Map<Eigen::ArrayXd> aList_Z,
                        double* alphaLogs,
                        double* betaLogs,
                        size_t maxLoop,
                        size_t addStart, size_t addEnd);
void inversionIP(size_t addStart, size_t addEnd);
void inversionOP();
void setZeroZone(double ymin, double ymax, double zmin, double zmax);
void genZeroZoneIndex();
void setError(double c_error, double omega_error, double epsilon_error,double delta_error);
void inversionWithPara_Kx(size_t idKx, double &alphaX, double &alphaY, double &alphaZ, double &betaX, size_t dataType);
void inversionWithPara(Eigen::Map<Eigen::ArrayXd> bList_X,
                        Eigen::Map<Eigen::ArrayXd> aList_X,
                        Eigen::Map<Eigen::ArrayXd> aList_Y,
                        Eigen::Map<Eigen::ArrayXd> aList_Z,
                        size_t addStart, size_t addEnd);
};//end class

}//end namespace

#endif