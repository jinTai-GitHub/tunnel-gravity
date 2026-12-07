#include <iostream>
#include "Eigen/Core"
#include <Eigen/Sparse>
#include<vector>
#include<complex>
#include "/opt/Libs_jintai/libSolverMUMPS/solverMUMPS.h"
#include "/home/jintai/proj/linearInv/module/solver/printX.h"
#include "/home/jintai/proj/linearInv/module/subModule/getTriElems.h"
using namespace std;
using namespace Eigen;
void printX(size_t Len){
    for(size_t idx=0; idx<Len;++idx){
        std::cout<<"=";
    }
    std::cout<<std::endl;
}
int main(){
    size_t rhsLen=10000;
    MatrixXd mat00 = MatrixXd::Random(rhsLen,rhsLen)*10;
    // cout << mat00 <<endl;
    printX(50);
    MatrixXd rhs = MatrixXd::Random(rhsLen,1)*10;
    // cout<< rhs.transpose()<<std::endl;
    printX(50);
    Eigen::SparseMatrix<double> mat01 =mat00.sparseView();
    size_t* triplet_rows = new size_t[mat01.nonZeros()];
    size_t* triplet_cols = new size_t[mat01.nonZeros()];
    double* triplet_elems = new double[mat01.nonZeros()];
    getTriElems(&mat01, triplet_rows, triplet_cols, triplet_elems,mat01.nonZeros());
    COMPLEX128_t* elemC = new COMPLEX128_t[mat01.nonZeros()];
    std::cout<<mat01.nonZeros()<<std::endl;
    printX(50);
    for(size_t idx=0;idx<mat01.nonZeros();++idx){
        elemC[idx] = triplet_elems[idx];
    }
    COMPLEX128_t* rhsData= new COMPLEX128_t[rhsLen]();
    COMPLEX128_t* outPtr= new COMPLEX128_t[rhsLen]();
    for(size_t idx=0; idx<rhsLen; ++idx){
        rhsData[idx] = *(rhs.data()+idx);
    }
    printX(50);
    MUMPS_slover(triplet_rows, triplet_cols, elemC, mat01.nonZeros(), rhsData, outPtr,rhsLen);
    // for(size_t idx=0; idx<rhsLen; ++idx){
    //     std::cout<<outPtr[idx];
    // }
    std::cout<<"finished:  rank(A)="<<rhsLen<<std::endl;
    printX(50);
    // std::cout<<"start multply big matrix"<<std::endl;
    // MatrixXd mat04 = MatrixXd::Random(5000,5000)*10;
    // MatrixXd mat02 = MatrixXd::Random(5000,5000)*10;
    // MatrixXd mat03 = mat04*mat02;
    // std::cout<<"finished multply big matrix"<<std::endl;
    return 0;
}
//export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/home/jintai/proj/linearInv/module/solver 