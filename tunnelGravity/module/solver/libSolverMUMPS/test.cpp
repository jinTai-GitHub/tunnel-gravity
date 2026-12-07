#include<iostream>
#include "/home/jintai/proj/linearInv/module/solver/libSolverMUMPS/solverMUMPS.h"
#include <cstdlib>// Header file needed to use rand && system("pause")
#include <time.h>//引入头文件
#include <unistd.h>
#define matSize 3
#define seed 123
int main(){
    srand(seed);//set randomSeed
    MUMPS_INT* triplet_rows = new MUMPS_INT[matSize*matSize]();
    MUMPS_INT* triplet_cols = new MUMPS_INT[matSize*matSize]();
    ZMUMPS_COMPLEX* triplet_elems = new ZMUMPS_COMPLEX[matSize*matSize]();
    COMPLEX128_t* outData= new COMPLEX128_t[matSize]();
    COMPLEX128_t* rhsData = new COMPLEX128_t[matSize]();
    for(size_t idy=0; idy<matSize; ++idy){
        for(size_t idx; idx<matSize; ++idx){
            triplet_rows[idy*matSize+idx] = idy;
            triplet_cols[idy*matSize+idx] = idx;
            triplet_elems[idy*matSize+idx] = {(double)(rand()%100)/10.0,0.0};
        }
        rhsData[idy] = {(double)(rand()%100)/10.0,0.0};
    }
    clock_t start,end;//定义clock_t变量
    bool showInfoFlag =false;

    /*EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE*/
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic> denseMat = Eigen::MatrixXcd::Random(matSize,matSize);
    Eigen::SparseMatrix<COMPLEX128_t> Amat;
    Amat.resize(matSize,matSize);
    Amat = denseMat.sparseView();
    Eigen::Map<Eigen::SparseMatrix<COMPLEX128_t>>matMap(Amat.rows(),Amat.cols(), Amat.nonZeros(), Amat.outerIndexPtr(), Amat.innerIndexPtr(), Amat.valuePtr());
    start = clock();//开始时间
    MUMPSEigen3(matMap,
        Eigen::Map<Eigen::VectorXcd>(outData,matSize),
        Eigen::Map<Eigen::VectorXcd>(rhsData,matSize),
        true);
    end = clock();
    std::cout<<"MUMPSEigen3 solved: "<<", time = "<<double(end-start)/CLOCKS_PER_SEC<<"s"<<std::endl;
    // if(matSize<10){
    //     std::cout<<matMap<<std::endl;
    //     std::cout<<Amat<<std::endl;
    // }
    /*EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE*/

    /*EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE*/
    getTriElemsInMUMPS(matMap,
                triplet_rows,  triplet_cols, triplet_elems,
                matSize*matSize);
    start = clock();//开始时间
    size_t* triplet_rows_ = new size_t[matSize*matSize]();
    size_t* triplet_cols_ = new size_t[matSize*matSize]();
    COMPLEX128_t* triplet_elems_ = new COMPLEX128_t[matSize*matSize]();
    for(size_t idx=0;idx<matSize*matSize;++idx){
        triplet_rows_[idx] = (size_t) triplet_rows[idx];
        triplet_cols_[idx] = (size_t) triplet_cols[idx];
        triplet_elems_[idx] = {triplet_elems[idx].r, triplet_elems[idx].i} ;
    }
    Eigen::Map<Eigen::MatrixXcd>matMap1(triplet_elems_, matSize, matSize);
    std::cout<<matMap1<<std::endl;
    std::cout<<matMap<<std::endl;
    MUMPS_slover(triplet_rows_, triplet_cols_, triplet_elems_, matSize*matSize, rhsData, outData, matSize, showInfoFlag);
    end = clock();
    std::cout<<"MUMPS_slover solved: "<<", time = "<<double(end-start)/CLOCKS_PER_SEC<<"s"<<std::endl;
    /*EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE*/
    MUMPSEigen3(matMap,
        Eigen::Map<Eigen::VectorXcd>(outData,matSize),
        Eigen::Map<Eigen::VectorXcd>(rhsData,matSize),
        true);
    return 0;
}