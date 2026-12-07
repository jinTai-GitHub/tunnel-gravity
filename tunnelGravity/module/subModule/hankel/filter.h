#ifndef filter_H
#define filter_H
#include <sstream>
#include <fstream>
#include <iostream>
#include <stdlib.h>
#include <complex>
typedef std::complex<double> COMPLEX128_t;
struct filter
{
    size_t len;
    double* base;
    double* j0;
    double* j1;
    filter(size_t d, double* baseIn,  double* j0In, double* j1In){
        len = d;
        base = new double[len];
        j0 = new double[len];
        j1 = new double[len];
        base = new double[len];
        for(size_t idx=0; idx<len;++idx){
            base[idx]=baseIn[idx];
            j0[idx]=j0In[idx];
            j1[idx]=j1In[idx];
        }
    }
    filter(){}
};
filter anderson801_1982(){
    std::ifstream infsBase;
    infsBase.open("/home/jintai/proj/linearInv/module/subModule/hankel/filters/anderson_801_1982_base.txt");
    if (!infsBase.is_open()){
        std::cerr << "open file failed!" <<std::endl;
        exit(-1);
    }
    std::ifstream infsJ0;
    infsJ0.open("/home/jintai/proj/linearInv/module/subModule/hankel/filters/anderson_801_1982_j0.txt");
    if (!infsJ0.is_open()){
        std::cerr << "open file failed!" <<std::endl;
        exit(-1);
    }
    std::ifstream infsJ1;
    infsJ1.open("/home/jintai/proj/linearInv/module/subModule/hankel/filters/anderson_801_1982_j1.txt");
    if (!infsJ1.is_open()){
        std::cerr << "open file failed!" <<std::endl;
        exit(-1);
    }
    std::string s = "anderson801_1982";
    size_t len = 801;
    double* base = new double[len];
    double* j0 = new double[len];
    double* j1 = new double[len];
    for(size_t idx=0;idx<len;++idx)
    {
        getline(infsBase,s);
        base[idx]=stof(s);
        getline(infsJ0,s);
        j0[idx]=stof(s);
        getline(infsJ1,s);
        j1[idx]=stof(s);
    }
infsBase.close();infsJ0.close();infsJ1.close();
return filter(len,base,j0,j1);
};

filter kong61_2007(){
    std::ifstream infsBase;
    infsBase.open("/home/jintai/proj/linearInv/module/subModule/hankel/filters/kong_61_2007_base.txt");
    if (!infsBase.is_open()){
        std::cerr << "open file failed!" <<std::endl;
        exit(-1);
    }
    std::ifstream infsJ0;
    infsJ0.open("/home/jintai/proj/linearInv/module/subModule/hankel/filters/kong_61_2007_j0.txt");
    if (!infsJ0.is_open()){
        std::cerr << "open file failed!" <<std::endl;
        exit(-1);
    }
    std::ifstream infsJ1;
    infsJ1.open("/home/jintai/proj/linearInv/module/subModule/hankel/filters/kong_61_2007_j1.txt");
    if (!infsJ1.is_open()){
        std::cerr << "open file failed!" <<std::endl;
        exit(-1);
    }
    std::string s = "kong61_2007";
    size_t len = 61;
    double* base = new double[len];
    double* j0 = new double[len];
    double* j1 = new double[len];
    for(size_t idx=0;idx<len;++idx)
    {
        getline(infsBase,s);
        base[idx]=stof(s);
        getline(infsJ0,s);
        j0[idx]=stof(s);
        getline(infsJ1,s);
        j1[idx]=stof(s);
    }
infsBase.close();infsJ0.close();infsJ1.close();
return filter(len,base,j0,j1);
};
filter key201_2012(){
    std::ifstream infsBase;
    infsBase.open("/home/jintai/proj/linearInv/module/subModule/hankel/filters/key_201_2012_base.txt");
    if (!infsBase.is_open()){
        std::cerr << "open file failed!" <<std::endl;
        exit(-1);
    }
    std::ifstream infsJ0;
    infsJ0.open("/home/jintai/proj/linearInv/module/subModule/hankel/filters/key_201_2012_j0.txt");
    if (!infsJ0.is_open()){
        std::cerr << "open file failed!" <<std::endl;
        exit(-1);
    }
    std::ifstream infsJ1;
    infsJ1.open("/home/jintai/proj/linearInv/module/subModule/hankel/filters/key_201_2012_j1.txt");
    if (!infsJ1.is_open()){
        std::cerr << "open file failed!" <<std::endl;
        exit(-1);
    }
    std::string s = "key201_2012";
    size_t len = 201;
    double* base = new double[len];
    double* j0 = new double[len];
    double* j1 = new double[len];
    for(size_t idx=0;idx<len;++idx)
    {
        getline(infsBase,s);
        base[idx]=stof(s);
        getline(infsJ0,s);
        j0[idx]=stof(s);
        getline(infsJ1,s);
        j1[idx]=stof(s);
    }
infsBase.close();infsJ0.close();infsJ1.close();
return filter(len,base,j0,j1);
};
#endif