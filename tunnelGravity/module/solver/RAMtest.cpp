#include<iostream>
#include "/opt/Libs_jintai/libSolverMUMPS/solverMUMPS.h"
#include <cstdlib>// Header file needed to use rand && system("pause")
#include <time.h>//引入头文件
#include <unistd.h>
#define matSize 500
#define seed 123
int main(){
    srand(seed);//set randomSeed
    size_t* triplet_rows = new size_t[matSize*matSize]();
    size_t* triplet_cols = new size_t[matSize*matSize]();
    COMPLEX128_t* triplet_elems = new COMPLEX128_t[matSize*matSize]();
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
    for(size_t idx=0;idx<50;++idx){
        start = clock();//开始时间
        MUMPS_slover(triplet_rows, triplet_cols, triplet_elems, matSize*matSize, rhsData, outData, matSize, showInfoFlag);
        end = clock();
        std::cout<<"solved: "<<idx<<", time = "<<double(end-start)/CLOCKS_PER_SEC<<"s"<<std::endl;
        sleep(0.05);
    }
    pause();
    return 0;
}