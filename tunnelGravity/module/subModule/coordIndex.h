#ifndef coordIndex_H
#define coordIndex_H
#include <stdlib.h>
size_t coordIndex(double target_coord, double * coords, size_t coords_len){
    /*算出targetCoord 在 coordsLen 长度的数组中处于那一个区间的, 返回区间(size_t)id
    也就是返回输入节点左边第一个节点的位置
    x 属于 [id0, id0+1)
    例如坐标xCoord = {0,1,2,3,4}, 
    inLoc = 3.1, out=3;
    inLoc = 3.0, out=3;
    inLoc= inLoc=2.9 out =2
    */
    size_t xid, tempID,startID,endID;//二分法
    /*xID 二分法确定*/
    startID = 0;
    endID = coords_len-1;
    while(endID-startID!=1){//false锁定区间了
        tempID = (startID+endID)>>1;//向右移位1,等价于 floor((startID-endID)/2)
        if (coords[tempID]>target_coord){//大于：在左边
            endID = tempID;
        }else{//小于等于，在右边
            startID = tempID;
        }//endif
    }//endwhile
    xid = startID;
    return xid;
}

#endif