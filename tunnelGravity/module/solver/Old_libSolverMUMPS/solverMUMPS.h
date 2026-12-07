#ifndef solverMUMPS_H
#define solverMUMPS_H
#include <stdio.h>
#include "/opt/intel/oneapi/mpi/2021.5.1/include/mpi.h"
#include "/opt/MUMPS_5.4.1/include/zmumps_c.h"
#define JOB_INIT -1
#define JOB_END -2
#define USE_COMM_WORLD -987654//MPI自带的参数
#include <iostream>
#include <fstream> 
#include <sstream>
#include <string>
#include <string.h>
#include <complex>
typedef std::complex<double> COMPLEX128_t;
#define ICNTL(I) icntl[(I)-1] /* macro s.t. indices match documentation */
/// @brief 调用mumps求解复数稀疏矩阵与向量的解
/// @param irnDataPtr 矩阵三元组 i
/// @param jcnDataPtr 矩阵三元组 j
/// @param sysValuePtr 矩阵三元组 value
/// @param sysLen 矩阵大小
/// @param rhsValuePtr 右端项 rhsReal
/// @param rhsLen 右端项 rhs长度
/// @param outPtr 输出数组指针 
void MUMPS_slover(size_t* irnDataPtr, size_t* jcnDataPtr, COMPLEX128_t* sysValuePtr, size_t sysLen, COMPLEX128_t* rhsValuePtr,COMPLEX128_t* outPtr,size_t rhsLen);
int callMPI_Finalize();
#endif
/*生成.so文件 python 

mpiicc -lstdc++ -fPIC -shared -Wall -O3 $(python3 -m pybind11 --includes) -qopenmp -I/opt/MUMPS_5.4.1/examples -I/opt/MUMPS_5.4.1/include -I/opt/MUMPS_5.4.1/src  -I/opt/parmetis-4.0.3/include -c cSolve.cpp -o cSolve.o && mpiifort -lstdc++  cSolve.o -fPIC -shared -O3 -nofor-main -qopenmp -o cSolve.so -L/opt/MUMPS_5.4.1/lib  -lzmumps -lmumps_common -L/opt/parmetis-4.0.3/lib -lparmetis -lmetis -L/opt/MUMPS_5.4.1/PORD/lib/ -lpord  -L/opt/intel/oneapi/mkl/2022.0.2/lib/intel64 -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 -L/opt/intel/oneapi/mkl/2022.0.2/lib/intel64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -L/opt/intel/oneapi/mkl/2022.0.2/lib/intel64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -lpthread 

*/
/*生成.so文件 cpp 在linux终端中使用，vscode中没有激活source? 一定要-c solverMUMPS.cpp

mpiicc -lstdc++ -fPIC -shared -Wall -O3 -qopenmp -I/opt/MUMPS_5.4.1/examples -I/opt/MUMPS_5.4.1/include -I/opt/MUMPS_5.4.1/src  -I/opt/parmetis-4.0.3/include -c solverMUMPS.cpp -o solverMUMPS.o && mpiifort -lstdc++  solverMUMPS.o -fPIC -shared -O3 -nofor-main -qopenmp -o libsolverMUMPS.so -L/opt/MUMPS_5.4.1/lib  -lzmumps -lmumps_common -L/opt/parmetis-4.0.3/lib -lparmetis -lmetis -L/opt/MUMPS_5.4.1/PORD/lib/ -lpord  -L/opt/intel/oneapi/mkl/2022.0.2/lib/intel64 -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 -L/opt/intel/oneapi/mkl/2022.0.2/lib/intel64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -L/opt/intel/oneapi/mkl/2022.0.2/lib/intel64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -lpthread 
*/
