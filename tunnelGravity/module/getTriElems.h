#ifndef getTriElems_H
#define getTriElems_H
#include "Eigen/Core"
#include <Eigen/Sparse>
#include<vector>
#include<complex>
/// @brief 基于Eigen稀疏矩阵 & sparseMatrix= matA.sparseView()获得其三元组数组
/// @tparam T 
/// @param sparseMatrixPtr 
/// @param triplet_rows typename size_t
/// @param triplet_cols typename size_t
/// @param triplet_elems typename T
/// @param NonZerosLen sparseMatrix.nonZeros()
template <class T>
void getTriElems(Eigen::SparseMatrix<T>* sparseMatrixPtr,
                size_t* triplet_rows, size_t* triplet_cols, T* triplet_elems,
                size_t NonZerosLen){
    size_t idCount = 0;
    for (size_t k = 0; k < (size_t) sparseMatrixPtr->outerSize(); ++k)
    {
        // lineCount =0;
        for (typename Eigen::SparseMatrix<T>::InnerIterator it(*sparseMatrixPtr, k); it; ++it)
        {
            triplet_rows[idCount] = it.row();
            triplet_cols[idCount] = it.col();
            triplet_elems[idCount] = it.value();
            idCount++;
        }//endfor_it
    };//endfor_k
}
#endif