#include "/home/jintai/proj/linearInv/module/subModule/hankel/filter.h"
#include <iostream>
int main(){
    filter filt01 = anderson801_1982();
    std::cout<<filt01.len<<std::endl;
    std::cout<<filt01.base[0]<<std::endl;
    std::cout<<filt01.base[filt01.len-1]<<std::endl;
    return 0;
}