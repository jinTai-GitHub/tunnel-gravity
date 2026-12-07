#ifndef multiPara_H
#define multiPara_H
#include <iostream>
#include <complex>    /* Standard Library of Complex Numbers */
#include <Eigen/Dense>  /*线性代数库，编译参数：   -I /usr/include/eigen3/    */
#include <unsupported/Eigen/MatrixFunctions>
#include <Eigen/Core>
#include <Eigen/Sparse>
#include <algorithm> //找最大值和最小值
#define EIGEN_USE_MKL_ALL //Eigen 使用intel mkl 计算
#define EIGEN_VECTORIZE_SSE4_2 //Eigen 矢量化
#include "/opt/Libs_jintai/libSolverMUMPS/solverMUMPS.h"
#include <vector> /*动态数组*/

/*Model function based multi-parameter discrepancy principle.*/
/*The multi-parameter regularization*/
/*const Eigen::Map<Eigen::VectorXcd> y_delta 不能再次调用，去掉const 就可以*/
/// @brief 基于多参数差异原理的模型函数 Model function based multi-parameter discrepancy principle
/// @param alphaVec Eigen::Map<Eigen::VectorXd> 光滑项正则化约束因子向量 alpha_i B_i, 需要包含各个光滑项初始值！
/// @param x_delta Eigen::Map<Eigen::VectorXcd> 求解出来的x Ax=y
/// @param beta double 模型正则化约束因子 beta,  需要包含初始值！
/// @param y_delta const Eigen::Map<Eigen::VectorXcd> 方程右端项目 Ax=y
/// @param Amat const Eigen::Map<Eigen::MatrixXcd> 模拟的矩阵  Ax=y
/// @param BmatInitVec const std::vector<Eigen::Map<Eigen::MatrixXcd>> 光滑项正则化矩阵的向量 alpha_i B_i，包含多个矩阵
/// @param epsilon const double迭代终止参数 epsilon>0
/// @param delta const double迭代终止参数 c delta
/// @param c  const double迭代终止参数 c delta, c>=1
/// @param omega const double 收缩因子 contraction factor
void multiParameterRegularization(Eigen::Map<Eigen::VectorXd> alphaVec,
    Eigen::Map<Eigen::VectorXcd> x_delta,
    double &beta,
    Eigen::Map<Eigen::VectorXcd> y_delta,
    Eigen::Map<Eigen::MatrixXcd> Amat,
    std::vector<COMPLEX128_t*> &BmatInitVec,
    Eigen::Map<Eigen::MatrixXd> alphaLog,
    Eigen::Map<Eigen::VectorXd> betaLog,
    const double epsilon,
    const double delta,
    const double c,
    const double omega,
    const size_t maxLoop){
    Amat = 1e2*Amat;
    y_delta = 1e2*y_delta;
    size_t aLen = alphaVec.size();
    size_t matLen = Amat.cols();
    double cDelta = c*delta;
    /*状态检测*/
    if(alphaLog.rows()!=maxLoop or alphaLog.cols()!=alphaVec.size()){
        std::cout<<"    resize alphaLog:"<<std::endl;
        alphaLog.resize(maxLoop, alphaVec.size());
    }
    if(betaLog.size()!=maxLoop){
        std::cout<<"    resize betaLog:"<<std::endl;
        betaLog.resize(maxLoop);
    }
    for(size_t idx=0; idx<aLen; ++idx){
        if (std::fabs(alphaVec[idx])< 1e-4){
            std::cout<<"    alpha 初始值检测(不能为0 <小于1e-4>)不通过: alphaVec["<<idx<<"]"<<std::endl;
            std::cout<<"    修正前—————alphaVec["<<idx<<"]="<<alphaVec[idx]<<std::endl;
            alphaVec[idx] = 1.0;
            std::cout<<"    修正为1.0, alphaVec["<<idx<<"]="<<alphaVec[idx]<<std::endl;
        }/*endIf*/
    }/*endFor*/

    /*开始计算 Loop*/
    double F,Flp1, D, T;
    double tempTD, tempBetaNew, tempAB, tempCA;
    Eigen::VectorXd Fvec(aLen),Cvec(aLen), tempAlphaNew(aLen);
    // Eigen::MatrixXcd Bmat;
    double ydelNorm2 = y_delta.squaredNorm();
    tempAB = cDelta*cDelta -ydelNorm2;
    size_t nowLoop = 0;
    // std::cout<<"    JintaiLog:开始多正则因子反演："<<std::endl;
    Eigen::MatrixXcd linMat;
    linMat.resize(matLen,matLen);
    Eigen::SparseMatrix<COMPLEX128_t> S_spView;
    Eigen::VectorXcd AtyDelta = Amat.transpose()*y_delta;
    bool alphaFlag = true;
    while(nowLoop<maxLoop){
        /*step2: slove linSystem (A∗A + βI + ∑l i=1 αiB∗ i Bi )x = A∗yδ*/
        linMat = Amat.transpose()*Amat+ beta* Eigen::MatrixXcd::Identity(matLen,matLen);
        for(size_t idx=0; idx<aLen; ++idx){
            Eigen::Map<Eigen::MatrixXcd> Bmat(BmatInitVec[idx], matLen, matLen);
            linMat += alphaVec[idx]*Bmat.transpose()*Bmat;
            }
        S_spView = linMat.sparseView();
        MUMPSEigen3(Eigen::Map<Eigen::SparseMatrix<COMPLEX128_t>>(S_spView.rows(),S_spView.cols(), 
                    S_spView.nonZeros(), S_spView.outerIndexPtr(), S_spView.innerIndexPtr(), S_spView.valuePtr()),
                    Eigen::Map<Eigen::VectorXcd>(&x_delta(0),matLen),
                    Eigen::Map<Eigen::VectorXcd>(&AtyDelta(0),matLen),
                    false);

        F = (Amat*x_delta-y_delta).squaredNorm(); /*这里只算了一部分的F，在后面会补上*/
        std::cout<<"        残差2范数:"<<F<<std::endl;
        if(F<cDelta){return; /*void 函数直接返回*/}
        /*calculation*/
        Flp1 = x_delta.squaredNorm();
        F += beta*Flp1; /*F的第三部分*/
        // std::cout<<"        Flp1:"<<Flp1<<std::endl;
        for(size_t idx=0; idx<aLen; ++idx){
            Eigen::Map<Eigen::MatrixXcd> Bmat(BmatInitVec[idx], matLen, matLen);
            Fvec[idx] = (Bmat*x_delta).squaredNorm();
            Cvec[idx] = -1.0*Fvec[idx]*alphaVec[idx]*alphaVec[idx];
            F += alphaVec[idx]*Fvec[idx]; /*F的第二部分*/
            }
        std::cout<<"        (Ax-y).Norm2:"<<(Amat*x_delta-y_delta).squaredNorm()<<std::endl;
        std::cout<<"        (Ax).lp2 + y.lp2 -2*<Ax,y>:"<<(Amat*x_delta).squaredNorm()+ydelNorm2-2.0*(Amat*x_delta).dot(y_delta)<<std::endl;
        std::cout<<"        F(目标函数):"<<F<<std::endl;
        std::cout<<"        F(目标函数 方法2):"<<(ydelNorm2-(Amat*x_delta).squaredNorm()-alphaVec.dot(Fvec)-beta*Flp1)<<std::endl;
        tempTD = (ydelNorm2 -F - alphaVec.dot(Fvec)); /*D的分子，T的分子*/
        D = -1.0*tempTD*tempTD/Flp1;
        std::cout<<"        D:"<<D<<std::endl;
        T = tempTD/Flp1 -beta;
        std::cout<<"        T:"<<T<<std::endl;
        std::cout<<"        beta+T:"<<beta+T<<std::endl;
        /*step3: update parameters*/
        tempCA = (2.0*Cvec.array()/alphaVec.array()).sum(); /*每个元素做除法*/
        tempBetaNew = omega* (2.0*D/(tempAB -tempCA+ D*T/std::pow(beta+T, 2.0))-T);
        // std::cout<<"            tempBetaNew:"<<tempBetaNew<<std::endl;
        for(size_t idx=0; idx<aLen; ++idx){
            tempAlphaNew[idx] = 2.0*Cvec[idx]/(tempAB -(tempCA-2.0*Cvec[idx]/alphaVec[idx]) -D/(beta+T) -beta*D/std::pow(beta+T, 2.0));
            }/*endFor*/
        /*save paraLog*/
        std::cout<<"        计算完成,alpha为"<<tempAlphaNew.transpose()<<std::endl;
        std::cout<<"        计算完成,beta 为"<<tempBetaNew<<std::endl;
        /*step 4 IF continue loop?*/
        for(size_t idx=0; idx<aLen; ++idx){
            if(epsilon>tempAlphaNew[idx]){//如果alpha中任何一个太小都不要算了
                alphaFlag = false;
                std::cout<<"    alpha:"<<idx<<"降低到阈值"<<std::endl;
            }/*end IF*/
        }/*end for*/
        if (epsilon <= ((tempAlphaNew-alphaVec).lpNorm<1>() + std::fabs(tempBetaNew-beta))
        and alphaFlag and (epsilon<=tempBetaNew) ){
            alphaVec = tempAlphaNew;
            beta = tempBetaNew;
            betaLog[nowLoop] = tempBetaNew;
            for(size_t idx=0; idx<alphaVec.size();++idx){
                alphaLog.coeffRef(idx,nowLoop) = tempAlphaNew[idx];
            }
            nowLoop++;
            continue;
        }else{
            std::cout<<"    计算完成,alpha为"<<alphaVec.transpose()<<std::endl;
            std::cout<<"    计算完成,beta 为"<<beta<<std::endl;
            return;
        }//endIF
    }//endwhile
    std::cout<<"    达到最大迭代次数,maxLoop:"<< maxLoop<<std::endl;
    std::cout<<"    计算完成,alpha为"<<tempAlphaNew.transpose()<<std::endl;
    std::cout<<"    计算完成,beta 为"<<tempBetaNew<<std::endl;
}/*end multiParameterRegularization*/

void getPowMatrix(Eigen::Map<Eigen::MatrixXcd> outMat,
    Eigen::Map<Eigen::MatrixXcd> inMat){
    /*计算矩阵的特征分解*/
    // std::cout<<"    JintaiLog:getPowMatrix:eigensolver"<<std::endl;
    // Eigen::LLT<Eigen::MatrixXcd> lltOfA(inMat); // compute the Cholesky decomposition of A
    // if(lltOfA.info() == Eigen::NumericalIssue)
    // {
    //     throw std::runtime_error("Possibly non semi-positive definitie matrix!");
    // }
    // std::cout<<"    JintaiLog:getPowMatrix:eigensolver 正定"<<std::endl;
    // outMat = inMat.pow(0.5);
    // 
    /* 方案2 使用eigen3的matrix power 函数*/
    // Eigen::MatrixPower<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> AyPow(
    // Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>(
    //         this->matThick_D.transpose()*this->matSmoothDy_L.transpose()*this->matSmoothDy_L*this->matThick_D
    //         ));
    // AyPow.compute(this->SmatMy_Dense_B, 0.5);/*这一步挺耗时的，可能是在赋值*/
    // this->BmatVec.push_back(&this->SmatMy_Dense_B(0));

    /* 方案3 使用eigen3特征值*/
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> eigensolver(inMat);
    if (eigensolver.info() != Eigen::Success) {
        std::cerr << "特征分解失败！" << std::endl;
        return;
    }
    // std::cout<<"    JintaiLog:获取特征值:"<<std::endl;
    Eigen::MatrixXcd eigenvalues = eigensolver.eigenvalues();// 获取特征值
    // std::cout<<"    JintaiLog:获取特征向量:"<<std::endl;
    Eigen::MatrixXcd eigenvectors = eigensolver.eigenvectors();// 获取特征向量
    // std::cout<<"    JintaiLog:计算矩阵的1/2次方:"<<std::endl;
    // std::cout<<"    rows:"<<eigenvectors.rows()<<",  cols:"<<eigenvectors.cols()<<std::endl;
    // Eigen::MatrixXcd out = eigenvectors * eigenvectors.transpose(); // 计算矩阵的1/2次方
    outMat = eigenvectors * eigenvalues.cwiseSqrt().asDiagonal() * eigenvectors.transpose(); // 计算矩阵的1/2次方
    // std::cout<<"    JintaiLog:getPowMatrix完成.."<<std::endl;
    }

#endif