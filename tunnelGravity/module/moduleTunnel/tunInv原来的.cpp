#include "/home/jintai/proj/linearInv/module/moduleTunnel/tunInv.h"
namespace linearInv {
emiInv::emiInv(){};
emiInv::~emiInv(){};
emiInv::emiInv(double* xgridArr, size_t xLen,
                double* ygridArr_Plus1, size_t yLenPlus1,
                double* zgridArr_Plus1, size_t zLenPlus1,
                double channelSize,
                double sourceI, double sourceS, double sourceFreq, 
                double airSigma){
        //xgrid,输入中心坐标, ygrid zgrid输入网格节点坐标,所以多一个节点
        this->sourceI = sourceI;
        this->sourceS =sourceS;
        this->sourceFreq = sourceFreq;
        this->airSigma = airSigma;
        this->channelLen = channelSize;

        this->xgridArr =new double[xLen]();
        this->ygridArr_Plus1 =new double[yLenPlus1]();
        this->zgridArr_Plus1 = new double[zLenPlus1]();
        for(size_t idx=0;idx<xLen;++idx){
            this->xgridArr[idx] =xgridArr[idx];
        }
        for(size_t idx=0;idx<yLenPlus1;++idx){
            this->ygridArr_Plus1[idx] = ygridArr_Plus1[idx];
        }
        for(size_t idx=0;idx<zLenPlus1;++idx){
            this->zgridArr_Plus1[idx] = zgridArr_Plus1[idx];
        }

        this->xLen = xLen;
        this->yLen = yLenPlus1-1;
        this->zLen = zLenPlus1-1;

        this->dxChi = fabs(xgridArr[1]-xgridArr[0]);
        this->dzChi = new double[this->zLen];
        this->dyChi = new double[this->yLen];
        for(size_t idz=0; idz<this->zLen; ++idz){
            this->dzChi[idz] = fabs(zgridArr_Plus1[idz+1]-zgridArr_Plus1[idz]);
        }//每一层厚度不同
        for(size_t idy=0; idy<this->yLen; ++idy){
            this->dyChi[idy] = fabs(ygridArr_Plus1[idy+1]-ygridArr_Plus1[idy]);
        }//每一层厚度不同

        this->colNum = this->xLen;
        this->rowNum = this->yLen;

        //new 并且初始化为0
        this->modChi =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modChi_F =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modSigma =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modSigma_F =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        //敏感度矩阵
        //这个占用太多内存了！！！！ move to genSenMat
        this->sensMatH=NULL;
        this->sensMatH_F=NULL;
        this->sensMatE=NULL; 
        this->sensMatE_F=NULL;


        //预测值
        this->predDataIP_F = new COMPLEX128_t[this->channelLen* this->colNum]();
        this->predDataIP = new COMPLEX128_t[this->channelLen* this->colNum]();
        this->predDataOP_F = new COMPLEX128_t[this->channelLen* this->colNum]();
        this->predDataOP = new COMPLEX128_t[this->channelLen* this->colNum]();
        //FFT逆变换除以一个数
        this->div_Value = (double) this->colNum;
        //滤波系数
        this->filt = kong61_2007();
        //inverseMod
        this->lambdax = 1.0;
        this->lambday = 1.0;
        this->lambdaz = 1.0;
        this->modInvChi =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modInvChi_F =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        // this->modInvChiToal = new COMPLEX128_t[this->zLen* this->yLen* this->xLen]();

        this->modInvSigma =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modInvSigma_F =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        // this->modInvSigmaToal = new COMPLEX128_t[this->zLen* this->yLen* this->xLen]();

}

COMPLEX128_t emiInv::forwardPt(const double &xTarget, const double &yTarget, const double &zTarget, const size_t &channel){
        COMPLEX128_t resValue =0.;
        double sLocx = xTarget -0.5*this->receShift_x[channel];
        double sLocy = yTarget -0.5*this->receShift_y[channel];
        double sLocz = zTarget -0.5*this->receShift_z[channel];
        double gLocy =0.;
        double gLocz =0.;
        for(size_t idz=0; idz<zLen; ++idz){
            gLocz = 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]);
            for(size_t idy=0; idy<yLen; ++idy){
                gLocy = 0.5*(this->ygridArr_Plus1[idy]+this->ygridArr_Plus1[idy+1]);
                for(size_t idx=0; idx<xLen; ++idx){
                    resValue += ( (*(this->modChi+idz*(this->rowNum*this->colNum)+idy*this->colNum+idx))*this->getSensElemH(this->xgridArr[idx],gLocy,gLocz, sLocx, sLocy,sLocz, channel));
                }//endfor
            }//endfor
        }//endfor
        return resValue;
}
void emiInv::setSourceLoc(double* xLocs, double* yLocs, double* zLocs, size_t yzCLen, size_t xLen){
    assert(yzCLen==this->channelLen);
    assert(xLen==this->xLen);
    this->sLocLen = xLen;
    this->sLocx = new double[this->channelLen*this->xLen]();
    this->sLocy = new double[this->channelLen]();
    this->sLocz = new double[this->channelLen]();
    for(size_t idL=0;idL<this->channelLen;++idL){
        for(size_t idx=0;idx<this->xLen;++idx){
            this->sLocx[idL*this->xLen+idx] = xLocs[idL*this->xLen+idx];
        }
        this->sLocy[idL] = yLocs[idL];
        this->sLocz[idL] = zLocs[idL];
    }
}
void emiInv::setOffset(double* xOffset, double* yOffset, double* zOffset, size_t channelSize){
    assert(channelSize==this->channelLen);/*fasle throw error and exit*/
    this->receShift_x = new double[this->channelLen]();
    this->receShift_y = new double[this->channelLen]();
    this->receShift_z = new double[this->channelLen]();
    for(size_t idx=0;idx<this->channelLen;++idx){
        this->receShift_x[idx] = xOffset[idx];
        this->receShift_y[idx] = yOffset[idx];
        this->receShift_z[idx] = zOffset[idx];
    }

}
void emiInv::setConfigration(size_t* configs, size_t configLen){
    /*设置每一个通道的类型：HCP, PREPx, eg.*/
    assert(configLen==this->channelLen);/*fasle throw error and exit*/
    this->configration = new size_t[this->channelLen]();
    for(size_t idx=0;idx<this->channelLen;++idx){
        this->configration[idx] = configs[idx];
    }
}

void emiInv::setChi(size_t layerID, size_t lineID, size_t cubeID, COMPLEX128_t chi){
    *(this->modChi+layerID*this->rowNum*this->colNum+lineID*this->colNum+cubeID)=chi;
}
void emiInv::setChiTotal(COMPLEX128_t* chiArr, size_t layerN, size_t lineN, size_t cubeN){
    if(layerN==this->zLen && lineN==this->rowNum && cubeN==this->colNum){
        for(size_t idz=0;idz<this->zLen;++idz){
            for(size_t idy=0;idy<this->yLen;++idy){
                for(size_t idx=0;idx<this->xLen;++idx){
                    this->modChi[idz*lineN*cubeN+idy*cubeN+idx]=chiArr[idz*lineN*cubeN+idy*cubeN+idx];
                }
            }
        }//endfor
    }else{
        std::cout<<"ERROR Input Chi size!"<<std::endl;
    }
}
void emiInv::setSigma(size_t layerID, size_t lineID, size_t cubeID, COMPLEX128_t inData){
    *(this->modSigma+layerID*this->rowNum*this->colNum+lineID*this->colNum+cubeID)=inData;
}
void emiInv::setLambda(double lambdax, double lambday, double lambdaz,double lambdam){
    this->lambdax = lambdax;
    this->lambday = lambday;
    this->lambdaz = lambdaz;
    this->lambdam = lambdam;
}

void emiInv::setSigmaTotal(COMPLEX128_t* inData, size_t layerN, size_t lineN, size_t cubeN){
    if(layerN==this->zLen && lineN==this->rowNum && cubeN==this->colNum){
        for(size_t idz=0;idz<this->zLen;++idz){
            for(size_t idy=0;idy<this->yLen;++idy){
                for(size_t idx=0;idx<this->xLen;++idx){
                    this->modSigma[idz*lineN*cubeN+idy*cubeN+idx]=inData[idz*lineN*cubeN+idy*cubeN+idx];
                }
            }
        }//endfor  
    }else{
        std::cout<<"ERROR Input Sigma size!"<<std::endl;
    }
}

void emiInv::getPlotDataK3d(COMPLEX128_t* inModel, size_t* colors, size_t levelN, double* outMaxChi, double* outMinChi,  size_t depN, size_t rowN,size_t colN){// colors(x,y,z)
    /*data: bool 是否绘制这个单元 size(depN,rowN,colN), 默认初始为1吧;
    colors: double 每个单元4元数色彩 size(depN, rowN, colN, 4)
    depN: depth num= zLen ___ row: row num =yLen  ___  col: col num=xLen
    levelN: 颜色等级 1:levelN, 0不显示
    */
    /*normalize model*/
    size_t sizeArr = depN*rowN*colN;
    size_t colorSize = 1; //每个颜色只用一个整数表示[0,levelN]
    double *modelChi = new double[sizeArr]();

    // //模型只取实部吧
    for(size_t idElem=0; idElem<sizeArr; ++idElem){
        *(modelChi+idElem) = (*(inModel+idElem)).real();
    }
    *outMaxChi = *std::max_element(modelChi,modelChi+sizeArr);
    *outMinChi = *std::min_element(modelChi,modelChi+sizeArr);
    double lenChi = (*outMaxChi)-(*outMinChi);

    size_t depN2 = depN;
    size_t rowN2 = rowN;
    size_t colN2 = colN;

    size_t pyElemID=0;
    size_t cElemID = 0;
    size_t tempChi =0.0;

    for(size_t idz=0; idz<depN2; ++idz){
        for(size_t idy=0; idy<rowN2; ++idy){
            for(size_t idx=0; idx<colN2; ++idx){
                pyElemID = idz*(rowN2*colN)+idy*colN+idx; //k3d Mat(x,y,z)
                cElemID = idz*(this->rowNum*this->colNum)+idy*this->colNum+idx; //CMat(z,y,x)
                tempChi = (size_t) floor(1+ 0.99999*levelN*(*(modelChi+cElemID)-(*outMinChi))/lenChi); //int range[1,levelN]
                if(tempChi<(levelN>>3)){
                    *(colors+pyElemID*colorSize) = (size_t) 0;//异常很小不画
                }else{
                    *(colors+pyElemID*colorSize) = tempChi; 
                }//endif
            }//endfor
        }//endfor
    }//endfor
    delete[] modelChi;
}//endFunc
COMPLEX128_t emiInv::getSensElemE(double x, double y, double z,double sLocx, double sLocy, double sLocz, size_t channel){
    //调用半空间公式
    size_t idz = coordIndex(z, this->zgridArr_Plus1, (this->zLen+1));
    size_t idy = coordIndex(y, this->ygridArr_Plus1, (this->yLen+1));
    double dxdydz = this->dxChi*this->dyChi[idy]*this->dzChi[idz];
    double omega =this->sourceFreq*2.0*M_PI;
    double Mu0 = 4*M_PI*1e-7;
    COMPLEX128_t Et[3];
    COMPLEX128_t Er[3];

    double rela_x = x-sLocx;
    double rela_y = y-sLocy;
    double rela_z = z-sLocz;
    double sigma0= 0.01;

    /* 根据是否在墙上,两种计算方法，本质一致*/
    COMPLEX128_t TempValue = 0.0;
    double yTemp =0.0;
    switch (this->configration[channel])
    {
    case linearInv::HCP:
    case linearInv::PERPX:
        EVMDhalfSpace(rela_x,  rela_y, rela_z, Et, this->filt, this->sourceFreq, this->sourceI, this->sourceS, sigma0, sLocz);
        break;
    case linearInv::WALL_HCP:
    case linearInv::WALL_PERPX:
        yTemp = rela_y;
        rela_y = -1.0*rela_z;
        rela_z = yTemp;
        EVMDhalfSpace(rela_x,  rela_y, rela_z, Et, this->filt, this->sourceFreq, this->sourceI, this->sourceS, sigma0, sLocz);
        TempValue = Et[1];
        Et[1] = Et[2];
        Et[2] = -1.0*TempValue;
        break;
    default:
        break;
    }


    rela_x = x-sLocx-this->receShift_x[channel];
    rela_y = y-sLocy-this->receShift_y[channel];
    rela_z = z-sLocz-this->receShift_z[channel];
    /* 根据是否在墙上以及两种装置,4种计算方法，本质一致*/
    TempValue = 0.0;
    yTemp =0.0;
    switch (this->configration[channel])
    {
    case linearInv::HCP :
        EVMDhalfSpace(rela_x,  rela_y, rela_z, Er, this->filt, this->sourceFreq, this->sourceI, this->sourceS, sigma0, sLocz);
        break;
    case linearInv::PERPX:
        EHMDhalfSpace(rela_x,  rela_y, rela_z, Er, this->filt, this->sourceFreq, this->sourceI, this->sourceS, sigma0, sLocz);
        break;
    case linearInv::WALL_HCP:
        /*forward x1=x0, y1=-z0, z1=y0, sLocz1 = sLocy0*/
        yTemp = rela_y;
        rela_y = -1.0*rela_z;
        rela_z = yTemp;
        EVMDhalfSpace(rela_x, rela_y, rela_z, Er, this->filt, this->sourceFreq, this->sourceI, this->sourceS, sigma0, sLocy);
        /*forward x0=x1, y0=z1, z0=-y1*/
        TempValue=Er[1];
        Er[1] = Er[2];
        Er[2] = -1.0*TempValue;
        break;
    case linearInv::WALL_PERPX:
        /*forward x1=x0, y1=-z0, z1=y0, sLocz1 = sLocy0*/
        yTemp = rela_y;
        rela_y = -1.0*rela_z;
        rela_z = yTemp;
        EHMDhalfSpace(rela_x, rela_y, rela_z, Er, this->filt, this->sourceFreq, this->sourceI, this->sourceS, sigma0, sLocy);
        /*Backward x0=x1, y0=z1, z0=-y1*/
        TempValue=Er[1];
        Er[1] = Er[2];
        Er[2] = -1.0*TempValue;
        break;
    default: 
        break;
    }
    double offset = sqrt(pow(this->receShift_x[channel],2.0)+pow(this->receShift_y[channel],2.0));
    // COMPLEX128_t magMom = this->sourceI*this->sourceS;
    // COMPLEX128_t C_sigma = -16.0*M_PI*offset/(omega*Mu0*Mu0*magMom*magMom);
    // COMPLEX128_t C_Hs = 1.0/(1.0i*omega*Mu0*magMom);
    // return (dxdydz*(Et[0]*Er[0]+Et[1]*Er[1]+Et[2]*Er[2])*C_Hs).imag();//sens to Field Hs
    return (dxdydz*(Et[0]*Er[0]+Et[1]*Er[1]+Et[2]*Er[2])).real(); //sens to OP data
}
void emiInv::initFFT(size_t TYPEconfig){
        //new 并且初始化为0
        //FFT逆变换除以一个数
        this->div_Value = (double) this->colNum;
        int rank =1;
        int n[] = {(int)this->xLen};
        int howmanyForSens = this->channelLen*this->zLen*this->yLen;
        int howmanyForChi = this->zLen*this->yLen;
        int howmanyForData = this->channelLen;
        int idist = n[0], odist = n[0];
        int istride  = 1, ostride =1; /* array is contiguous in memory */
        int *inembed = n, *onembed = n;
        switch (TYPEconfig)
        {
        case linearInv::TYPE_IP:
            if(this->sensMatH==NULL or this->sensMatH_F==NULL){
                std::cout<<"ERROR in initFFT: sensMatPtr is NULL!"<<std::endl;
            }
            this->planForwardSensH = fftw_plan_many_dft(rank,  n,  howmanyForSens,
                                reinterpret_cast<fftw_complex*> (&this->sensMatH[0]), inembed,
                                istride,  idist,
                                reinterpret_cast<fftw_complex*> (&this->sensMatH_F[0]), onembed,
                                ostride,  odist,
                                FFTW_FORWARD, FFTW_MEASURE);
            this->planForward_chi = fftw_plan_many_dft( rank,  n,  howmanyForChi,
                                reinterpret_cast<fftw_complex*> (&this->modChi[0]), inembed,
                                istride,  idist,
                                reinterpret_cast<fftw_complex*> (&this->modChi_F[0]), onembed,
                                ostride,  odist,
                                FFTW_FORWARD, FFTW_MEASURE);
            this->planBackwardIP = fftw_plan_many_dft( rank,  n,  howmanyForData,
                                reinterpret_cast<fftw_complex*> (&this->predDataIP_F[0]), inembed,
                                istride,  idist,
                                reinterpret_cast<fftw_complex*> (&this->predDataIP[0]), onembed,
                                ostride,  odist,
                                FFTW_BACKWARD, FFTW_MEASURE);
            this->planBackwardChi = fftw_plan_many_dft( rank,  n,  howmanyForChi,
                                reinterpret_cast<fftw_complex*> (&this->modInvChi_F[0]), inembed, istride,  idist,
                                reinterpret_cast<fftw_complex*> (&this->modInvChi[0]), onembed,
                                ostride,  odist,
                                FFTW_BACKWARD, FFTW_MEASURE);
            break;
        case linearInv::TYPE_OP:
            if(this->sensMatE==NULL or this->sensMatE_F==NULL){
                std::cout<<"ERROR in initFFT: sensMatPtr is NULL!"<<std::endl;
            }
            this->planForwardSensE = fftw_plan_many_dft(rank,  n,  howmanyForSens,
                                reinterpret_cast<fftw_complex*> (&this->sensMatE[0]), inembed,
                                istride,  idist,
                                reinterpret_cast<fftw_complex*> (&this->sensMatE_F[0]), onembed,
                                ostride,  odist,
                                FFTW_FORWARD, FFTW_MEASURE);
            this->planForward_sigma = fftw_plan_many_dft( rank,  n,  howmanyForChi,
                                reinterpret_cast<fftw_complex*> (&this->modSigma[0]), inembed,
                                istride,  idist,
                                reinterpret_cast<fftw_complex*> (&this->modSigma_F[0]), onembed,
                                ostride,  odist,
                                FFTW_FORWARD, FFTW_MEASURE);
            this->planBackwardOP = fftw_plan_many_dft( rank,  n,  howmanyForData,
                                reinterpret_cast<fftw_complex*> (&this->predDataOP_F[0]), inembed,
                                istride,  idist,
                                reinterpret_cast<fftw_complex*> (&this->predDataOP[0]), onembed,
                                ostride,  odist,
                                FFTW_BACKWARD, FFTW_MEASURE);
            this->planBackwardSigma = fftw_plan_many_dft( rank,  n,  howmanyForChi,
                                reinterpret_cast<fftw_complex*> (&this->modInvSigma_F[0]), inembed, istride,  idist,
                                reinterpret_cast<fftw_complex*> (&this->modInvSigma[0]), onembed,
                                ostride,  odist,
                                FFTW_BACKWARD, FFTW_MEASURE);
            this->filt = kong61_2007();
            break; 
        default:
            std::cout<<"ERROR in init_FFT: error Type!"<<std::endl;
            break;
        }
}

void emiInv::genSenstiveMatrixIP(){
    double *xgrid = new double[this->colNum]();//初始化为0
    for(size_t idx=1; idx<=(this->colNum>>1);++idx){//直接从1开始
        xgrid[this->colNum-idx] = -1.0*idx*this->dxChi;
        xgrid[idx] = idx*this->dxChi;
    }
    //如果指针为空,则建立分配指针！
    if(this->sensMatH== NULL){
        this->sensMatH = new COMPLEX128_t[this->channelLen*this->zLen* this->rowNum* this->colNum]();}
    if(this->sensMatH_F== NULL){this->sensMatH_F = new COMPLEX128_t[this->channelLen*this->zLen* this->rowNum* this->colNum]();}
    // //leftUp
    double yLoc =0.0;
    double zLoc = 0.0;
    for(size_t idC=0; idC<this->channelLen; ++idC){
        for(size_t idz = 0; idz<this->zLen; ++idz){
            zLoc = 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]);
            for(size_t idy = 0; idy<this->rowNum; ++idy){
                yLoc = 0.5*(this->ygridArr_Plus1[idy]+this->ygridArr_Plus1[idy+1]);
                for(size_t idx =0; idx<this->colNum;++idx){
                    this->sensMatH[idC*(this->zLen*this->rowNum*this->colNum)+idz*(this->rowNum*this->colNum)+idy*this->colNum+idx] = this->getSensElemH(xgrid[idx], yLoc, zLoc, -0.5* this->receShift_x[idC], this->sLocy[idC]-0.5* this->receShift_y[idC], this->sLocz[idC]-0.5* this->receShift_z[idC], idC);
                }//endfor idx
            }//endfor idy
        }// endfor idz
    }//endfor idC
    delete[] xgrid;
}//end genSenstiveMatrixIP

void emiInv::genSenstiveMatrixOP(){
    double *xgrid = new double[this->colNum]();//初始化为0
    for(size_t idx=1; idx<=(this->colNum>>1);++idx){//直接从1开始
        xgrid[this->colNum-idx] = -1.0*idx*this->dxChi;
        xgrid[idx] = idx*this->dxChi;
    }
    if(this->sensMatE==NULL){this->sensMatE = new COMPLEX128_t[this->channelLen*this->zLen* this->rowNum* this->colNum]();}
    if(this->sensMatE_F==NULL){this->sensMatE_F = new COMPLEX128_t[this->channelLen*this->zLen* this->rowNum* this->colNum]();}
    //leftUp
    double yLoc =0.0;
    double zLoc = 0.0;
    for(size_t idC=0; idC<this->channelLen; ++idC){
        for(size_t idz = 0; idz<this->zLen; ++idz){
            zLoc = 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]);
            for(size_t idy = 0; idy<this->rowNum; ++idy){
                yLoc = 0.5*(this->ygridArr_Plus1[idy]+this->ygridArr_Plus1[idy+1]);
                for(size_t idx =0; idx<this->colNum;++idx){
                    this->sensMatE[idC*(this->zLen*this->rowNum*this->colNum)+idz*(this->rowNum*this->colNum)+idy*this->colNum+idx] = this->getSensElemE(xgrid[idx], yLoc, zLoc, -0.5* this->receShift_x[idC], this->sLocy[idC]-0.5* this->receShift_y[idC], this->sLocz[idC]-0.5* this->receShift_z[idC], idC);
                }//endfor idx
            }//endfor idy
        }// endfor idz
    }//endfor idC
    delete[] xgrid;
}//endFunc genSenstiveMatrixOP

/// @brief 根据发射线圈和模型微元位置计算敏感度函数
/// @param x 模型参数位置x
/// @param y 模型参数位置y
/// @param z 模型参数位置z
/// @param sLocx 发射线圈位置x，不是收发线圈中心
/// @param sLocy 发射线圈位置y，不是收发线圈中心
/// @param sLocz 发射线圈位置z，不是收发线圈中心
/// @param channel 通道，对应不同装置参数
/// @return 敏感度函数*dx*Dy(id,iy)*Dz(id,iy)
COMPLEX128_t emiInv::getSensElemH(double x, double y, double z, double sLocx, double sLocy, double sLocz, size_t channel){
    /* 这里应该加上x的变量，因为地下是一维的，卷积只处理了一个维度，剩下两个维度都需要计算*/
    size_t idz = coordIndex(z, this->zgridArr_Plus1, (this->zLen+1));
    size_t idy = coordIndex(y, this->ygridArr_Plus1, (this->yLen+1));
    double dxdydz = this->dxChi*this->dyChi[idy]*this->dzChi[idz];
    /*Hp*/
    double rela_x = this->receShift_x[channel];
    double rela_y = this->receShift_y[channel];
    double rela_z = this->receShift_z[channel];
    double r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-15){
        r = 1e-15;
    }
    COMPLEX128_t Hp;
    // COMPLEX128_t magMom =2.0*this->sourceI*M_PI*this->sourceFreq*linearInv::M_mu0;
    COMPLEX128_t magMom =this->sourceI*this->sourceS;
    Hp = -magMom/(4.0*M_PI*pow(r,3.0));

    rela_x = x-sLocx;
    rela_y = y-sLocy;
    rela_z = z-sLocz;

    r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-15){
        r = 1e-15;
    }
    
    COMPLEX128_t Ht[3];
    magMom =1.0;

    /* 根据是否在墙上,两种计算方法，本质一致*/
    COMPLEX128_t TempValue = 0.0;
    double yTemp =0.0;
    switch (this->configration[channel])
    {
    case linearInv::HCP:
    case linearInv::PERPX:
        Ht[0] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
        Ht[1] =  3.0*magMom*rela_y*rela_z/(4.0*M_PI*pow(r,5.0));
        Ht[2] = -1.0*magMom/(4.0*M_PI*pow(r,3.0))+3.0*magMom*rela_z*rela_z/(4.0*M_PI*pow(r,5.0));
        break;
    case linearInv::WALL_HCP:
    case linearInv::WALL_PERPX:
        yTemp=rela_y;
        rela_y = -1.0*rela_z;
        rela_z = yTemp;
        Ht[0] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
        Ht[1] =  3.0*magMom*rela_y*rela_z/(4.0*M_PI*pow(r,5.0));
        Ht[2] = -1.0*magMom/(4.0*M_PI*pow(r,3.0))+3.0*magMom*rela_z*rela_z/(4.0*M_PI*pow(r,5.0));
        TempValue=Ht[1];
        Ht[1] = Ht[2];
        Ht[2] = -1.0*TempValue;
        break;
    default:
        Ht[0] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
        Ht[1] =  3.0*magMom*rela_y*rela_z/(4.0*M_PI*pow(r,5.0));
        Ht[2] = -1.0*magMom/(4.0*M_PI*pow(r,3.0))+3.0*magMom*rela_z*rela_z/(4.0*M_PI*pow(r,5.0));
        break;
    }


    magMom = this->sourceI*this->sourceS;//这个i到底是电流还是虚数单位,应该是电流

    rela_x = x-sLocx-this->receShift_x[channel];
    rela_y = y-sLocy-this->receShift_y[channel];
    rela_z = z-sLocz-this->receShift_z[channel];

    r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-15){
        r = 1e-15;
    }
    COMPLEX128_t Hr[3];

    /* 根据是否在墙上,4种计算方法，本质一致*/
    TempValue = 0.0;
    yTemp =0.0;
    switch (this->configration[channel])
    {
    case linearInv::HCP:
        Hr[0] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
        Hr[1] =  3.0*magMom*rela_y*rela_z/(4.0*M_PI*pow(r,5.0));
        Hr[2] = -magMom/(4.0*M_PI*pow(r,3.0))+3.0*magMom*rela_z*rela_z/(4.0*M_PI*pow(r,5.0));
        break;
    case linearInv::PERPX:
        Hr[0] = 3.0*magMom*rela_x*rela_x/(4.0*M_PI*pow(r,5.0)) -magMom/(4.0*M_PI*pow(r,3.0)) ;
        Hr[1] = 3.0*magMom*rela_x*rela_y/(4.0*M_PI*pow(r,5.0));
        Hr[2] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
        break;
    case linearInv::WALL_HCP:
        yTemp=rela_y;
        rela_y = -1.0*rela_z;
        rela_z = yTemp;
        Hr[0] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
        Hr[1] =  3.0*magMom*rela_y*rela_z/(4.0*M_PI*pow(r,5.0));
        Hr[2] = -magMom/(4.0*M_PI*pow(r,3.0))+3.0*magMom*rela_z*rela_z/(4.0*M_PI*pow(r,5.0));
        TempValue=Hr[1];
        Hr[1] = Hr[2];
        Hr[2] = -1.0*TempValue;
        break;
    case linearInv::WALL_PERPX:
        yTemp=rela_y;
        rela_y = -1.0*rela_z;
        rela_z = yTemp;
        Hr[0] = 3.0*magMom*rela_x*rela_x/(4.0*M_PI*pow(r,5.0)) -magMom/(4.0*M_PI*pow(r,3.0)) ;
        Hr[1] = 3.0*magMom*rela_x*rela_y/(4.0*M_PI*pow(r,5.0));
        Hr[2] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
        TempValue=Hr[1];
        Hr[1] = Hr[2];
        Hr[2] = -1.0*TempValue;
        break;
    default:
        std::cout<<"Error in configration: getSensElemH(...)"<<std::endl;
        break;
    }
    return -1.0*dxdydz*(Ht[0]*Hr[0]+Ht[1]*Hr[1]+Ht[2]*Hr[2])/fabs(Hp);
}

void emiInv::forwardIP(){
    this->genSenstiveMatrixIP();
    this->initFFT(linearInv::TYPE_IP);
    fftw_execute(this->planForwardSensH);
    fftw_execute(this->planForward_chi);
    // set as 0.0 before sum, avoid error in multiply execute this subrountine
    size_t sizeData = this->channelLen*this->colNum;
    for(size_t idx =0; idx<sizeData;++idx){
        this->predDataIP_F[idx] =0.0;
    }

    //dot and sum in frequency domain
    size_t predDataID=0;
    size_t shiftLayer = this->rowNum*this->colNum;
    size_t shiftChannel = this->zLen*this->rowNum*this->colNum;
    for(size_t idC=0; idC<this->channelLen; ++idC){
        for(size_t idx =0; idx<this->colNum;++idx){
            predDataID = idC*this->colNum+idx;
            for(size_t idz = 0; idz<this->zLen; ++idz){
                for(size_t idy = 0; idy<this->rowNum; ++idy){
                    this->predDataIP_F[predDataID] += this->modChi_F[idz*shiftLayer+idy*this->colNum+idx]*this->sensMatH_F[idC*shiftChannel+idz*shiftLayer+idy*this->colNum+idx];
                    }
                }
            }
    }
    //BACKFORWARD
    fftw_execute(this->planBackwardIP);
    //revise the data in space domain
    for(size_t idz = 0; idz<sizeData; ++idz){
        this->predDataIP[idz]/=(this->div_Value);
    }
    delete[] this->sensMatH;
    this->sensMatH =NULL;
}//endFunc forwardIP
void emiInv::forwardOP(){
    this->genSenstiveMatrixOP();
    this->initFFT(linearInv::TYPE_OP);
    fftw_execute(this->planForwardSensE);
    fftw_execute(this->planForward_sigma);

    // set as 0.0 before sum, avoid error in multiply execute this subrountine
    size_t sizeData = this->channelLen*this->colNum;
    for(size_t idx =0; idx<sizeData;++idx){
        this->predDataOP_F[idx] =0.0;
    }

    //dot and sum in frequency domain
    size_t predDataID=0;
    size_t shiftLayer = this->rowNum*this->colNum;
    size_t shiftChannel = this->zLen*this->rowNum*this->colNum;
    for(size_t idC=0; idC<this->channelLen; ++idC){
        for(size_t idx =0; idx<this->colNum;++idx){
            predDataID = idC*this->colNum+idx;
            for(size_t idz = 0; idz<this->zLen; ++idz){
                for(size_t idy = 0; idy<this->rowNum; ++idy){
                    this->predDataOP_F[predDataID] += this->modSigma_F[idz*shiftLayer+idy*this->colNum+idx]*this->sensMatE_F[idC*shiftChannel+idz*shiftLayer+idy*this->colNum+idx];
                    }
                }
            }
    }
    //BACKFORWARD
    fftw_execute(this->planBackwardIP);
    //revise the data in space domain
    for(size_t idz = 0; idz<sizeData; ++idz){
        this->predDataOP[idz]/=(this->div_Value);
    }
    delete[] this->sensMatE;
    this->sensMatE =NULL;
}//endFunc forwardOP
                                                                                                                           
/// @brief 
/// @param obsDataIP 大小为Nc*Nx的数组
/// @param obsDataOP 大小为Nc*Nx的数组
/// @param channelN Nc
/// @param rowN 
/// @param colN 
void emiInv::setObserveData(COMPLEX128_t* obsDataIP, COMPLEX128_t* obsDataOP, size_t Nc, size_t Nx){
    this->obsDataIP = obsDataIP;
    this->obsDataOP = obsDataOP;
    this->obsDataNc = Nc;
    this->obsDataNx = Nx;
    this->obsDataIP_F = new COMPLEX128_t[this->obsDataNc* this->obsDataNx]();
    this->obsDataOP_F = new COMPLEX128_t[this->obsDataNc* this->obsDataNx]();

    this->isIPInvFinished = new bool[Nx]();
    for(size_t idx=0;idx<Nx;++idx){this->isIPInvFinished[idx] = false;}

    //转化到到频率域的傅里叶变换的plan
    int rank =1;
    int n[] = {(int) this->obsDataNx};
    int howmanyForData =  this->obsDataNc;
    int idist = n[0], odist = n[0];
    int istride  = 1, ostride =1; /* array is contiguous in memory */
    int *inembed = n, *onembed = n;

    fftw_plan planForIP_obs = fftw_plan_many_dft(rank,  n,  howmanyForData,
                            reinterpret_cast<fftw_complex*> (&this->obsDataIP[0]), inembed,
                            istride,  idist,
                            reinterpret_cast<fftw_complex*> (&this->obsDataIP_F[0]), onembed,
                            ostride,  odist,
                            FFTW_FORWARD, FFTW_ESTIMATE);
    fftw_execute(planForIP_obs);
    fftw_plan planForOP_obs = fftw_plan_many_dft(rank,  n,  howmanyForData,
                            reinterpret_cast<fftw_complex*> (&this->obsDataOP[0]), inembed,
                            istride,  idist,
                            reinterpret_cast<fftw_complex*> (&this->obsDataOP_F[0]), onembed,
                            ostride,  odist,
                            FFTW_FORWARD, FFTW_ESTIMATE);
    fftw_execute(planForOP_obs);
}
void emiInv::genThicknessMatrix(){
    size_t matSize = this->zLen*this->yLen;
    // this->matThick_DtD = Eigen::MatrixXd::Zero(matSize, matSize);
    this->matThick_DtD.resize(matSize,matSize);
    this->matThick_DtD.reserve(Eigen::VectorXi::Constant(matSize, 15));
    // assign data
    size_t idrow = 0;
    for(size_t idz=0; idz<this->zLen; ++idz){
        for(size_t idy=0;idy<this->yLen;++idy){
            idrow = idz*(this->yLen)+idy;
            this->matThick_DtD.coeffRef(idrow,idrow) = this->dyChi[idy]*this->dzChi[idz];
        }
    }
    //L**2=> LTL
    this->matThick_DtD = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_DtD.transpose())*this->matThick_DtD;
}
void emiInv::genSmoothMatrixDy(){
    //y方向是数组连续的元素做差
    size_t matSize = this->zLen*this->yLen;
    // this->matSmoothDy_LtL = Eigen::MatrixXd::Zero(matSize-1, matSize);
    Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> spMat;
    spMat.resize(matSize-1,matSize);

    // spMat.reserve(Eigen::VectorXi::Constant(matSize, 3));

    // assign data
    for(size_t idrow=0; idrow<matSize-1;++idrow){//没有最后一行
        spMat.coeffRef(idrow,idrow) += 1.0;
        spMat.coeffRef(idrow,idrow+1) += -1.0;
    }
    //L**2=> LTL
    this->matSmoothDy_LtL.resize(matSize,matSize);
    this->matSmoothDy_LtL.reserve(Eigen::VectorXi::Constant(matSize, 15));
    this->matSmoothDy_LtL = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(spMat.transpose())*spMat;
}
void emiInv::genSmoothMatrixDz(){
    //z方向是数组间len元素做差
    size_t matSize = this->zLen*this->yLen;
    size_t rowSize = matSize-this->yLen;

    // this->matSmoothDz_LtL = Eigen::MatrixXd::Zero(rowSize, matSize);
    Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> spMat;
    spMat.resize(rowSize,matSize);
    // spMat.reserve(Eigen::VectorXi::Constant(rowSize, 3));

    // assign data
    for(size_t idrow=0; idrow<rowSize;++idrow){//没有最后一行
        spMat.coeffRef(idrow,idrow) += 1.0;
        spMat.coeffRef(idrow,idrow+this->yLen) += -1.0;
    }
    //L**2=> LTL
    this->matSmoothDz_LtL.resize(matSize,matSize);
    this->matSmoothDz_LtL.reserve(Eigen::VectorXi::Constant(matSize, 15));
    this->matSmoothDz_LtL = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(spMat.transpose())*spMat;
}
void emiInv::getGmatH(size_t idkx, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN){
    size_t shiftLayer = this->yLen* this->xLen;
    size_t shiftChannel = this->zLen*this->yLen* this->xLen;

    for(size_t idC=0; idC<GmatRowN; ++idC){
        for(size_t idz=0; idz<this->zLen;++idz){
            for(size_t idy=0; idy<this->yLen;++idy){
            Gmat[idC*GmatColN +idz*this->yLen +idy] = *(this->sensMatH_F + idC*shiftChannel+idz*shiftLayer+ idy*this->xLen+idkx);
            }
        }
    }//endfor
}//endfunc getGmatH
void emiInv::getGmatE(size_t idkx, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN){
    size_t shiftLayer = this->yLen* this->xLen;//shift in sensMatE_F
    size_t shiftChannel = this->zLen*this->yLen* this->xLen;////shift in sensMatE_F

    for(size_t idC=0; idC<GmatRowN; ++idC){
        for(size_t idz=0; idz<this->zLen;++idz){
            for(size_t idy=0; idy<this->yLen;++idy){
            Gmat[idC*GmatColN +idz*this->yLen +idy] = *(this->sensMatE_F + idC*shiftChannel+idz*shiftLayer+ idy*this->xLen+idkx);
            }
        }
    }//endfor
}//endfunc getGmat

void emiInv::genDiracDeltaFunMatrix(){
    //根据内部数据生成矩阵以及矩阵的频率
    this->diracX = new COMPLEX128_t[this->xLen]();//filled zero
    this->diracX_F = new COMPLEX128_t[this->xLen]();//filled zero
    // assign data to obsExtend
    *(this->diracX+0) = 1.0;
    *(this->diracX+1) = -1.0;//s(-1)=1
    // gen Dirac func in freq domain
    fftw_plan planDirac_X = fftw_plan_dft_1d(this->colNum,
                        reinterpret_cast<fftw_complex*> (&this->diracX[0]), reinterpret_cast<fftw_complex*> (&this->diracX_F[0]),
                        FFTW_FORWARD,
                        FFTW_ESTIMATE);// FFTW_ESTIMATE. FFTW_MEASURE
    fftw_execute(planDirac_X);
}

void emiInv::inversionKx(size_t idKx, size_t dataType){
    //gen Gmat for G~(kx,ky)
    size_t matSize = this->zLen*this->yLen;
    /*init inversion data*/
    COMPLEX128_t* Gmat = new COMPLEX128_t[this->channelLen*matSize]();
    COMPLEX128_t* obsFkx = new COMPLEX128_t[this->channelLen]();
    switch (dataType)
    {
    case linearInv::TYPE_IP:
        this->getGmatH(idKx, Gmat, this->channelLen, matSize);
        for(size_t idE=0;idE<this->channelLen;++idE){
            obsFkx[idE] = obsDataIP_F[idE*(this->xLen)+idKx];
        }
        break;
    case linearInv::TYPE_OP:
        this->getGmatE(idKx, Gmat, this->channelLen, matSize);
        for(size_t idE=0;idE<this->channelLen;++idE){
            obsFkx[idE] = obsDataOP_F[idE*(this->xLen)+idKx];
        }
        break;
    default://linearInv::TYPE_IP
        std::cout<<"Error Inversion data type! performed as IP data"<<std::endl;
        this->getGmatH(idKx, Gmat, this->channelLen, matSize);
        for(size_t idE=0;idE<this->channelLen;++idE){
            obsFkx[idE] = obsDataIP_F[idE*(this->xLen)+idKx];
        }
        break;
    }//end Switch


    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> GkxMat(Gmat,this->channelLen, matSize);// trans to eigen3

    Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> Smat =this->lambdax*this->lambdax*this->diracX_F[idKx]*this->diracX_F[idKx]*this->matThick_DtD \
    +this->lambday*this->lambday*this->SmatMy\
    +this->lambdaz*this->lambdaz*this->SmatMz\
    +this->lambdam*this->lambdam*this->matThick_DtD*this->SmatMm;

    /*slove linSystem in MUMPS start*/ 
    Eigen::SparseMatrix<COMPLEX128_t> matA = (GkxMat.transpose()*GkxMat+Smat);
    size_t* triplet_rows = new size_t[matA.nonZeros()];
    size_t* triplet_cols = new size_t[matA.nonZeros()];
    COMPLEX128_t* triplet_elems = new COMPLEX128_t[matA.nonZeros()];
    getTriElems(&matA, triplet_rows, triplet_cols, triplet_elems,matA.nonZeros());
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> obsFkxMat(obsFkx,this->channelLen, 1);// trans to eigen3
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> GT_dot_obs_Fk;
    GT_dot_obs_Fk = GkxMat.transpose()*obsFkxMat;

    COMPLEX128_t* outData= new COMPLEX128_t[matSize]();
    COMPLEX128_t* rhsData = GT_dot_obs_Fk.data();
    bool showInfoFlag =false;
    MUMPS_slover(triplet_rows, triplet_cols, triplet_elems, matA.nonZeros(), rhsData, outData, matSize, showInfoFlag);

    /*slove linSystem in MUMPS end*/
    size_t NumNxNy = this->xLen*this->yLen;
    //update chi in freq
    switch (dataType)
    {
    case linearInv::TYPE_IP:
        for(size_t idz=0;idz<this->zLen;++idz){
            for(size_t idy=0;idy<this->yLen;++idy){
                *(this->modInvChi_F+idz*NumNxNy+idy*this->xLen+idKx)=outData[idz*this->yLen+idy];
            }//endfor
        }//endfor
        break;
    case linearInv::TYPE_OP:
        for(size_t idz=0;idz<this->zLen;++idz){
            for(size_t idy=0;idy<this->yLen;++idy){
                *(this->modInvSigma_F+idz*NumNxNy+idy*this->xLen+idKx)=outData[idz*this->yLen+idy];
            }//endfor
        }//endfor
        break;
    default://linearInv::TYPE_IP
        for(size_t idz=0;idz<this->zLen;++idz){
            for(size_t idy=0;idy<this->yLen;++idy){
                *(this->modInvChi_F+idz*NumNxNy+idy*this->xLen+idKx)=outData[idz*this->yLen+idy];
            }//endfor
        }//endfor
        break;
    }//end Switch
    /*释放内存！！！*/
    delete[] Gmat;
    delete[] obsFkx;
    delete[] triplet_rows;
    delete[] triplet_cols;
    delete[] triplet_elems;
    delete[] outData;
    matA.resize(0,0);
    GT_dot_obs_Fk.resize(0,0);
}//endFunc: inversionKxIP
void emiInv::inversionIP(size_t addStart, size_t addEnd){
    this->genDiracDeltaFunMatrix();
    this->genSmoothMatrixDy();
    this->genSmoothMatrixDz();
    this->genThicknessMatrix();
    size_t matSize = this->zLen*this->yLen;
    this->SmatMm =  Eigen::MatrixXd::Identity(matSize,matSize);
    this->SmatMy =  Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_DtD*this->matSmoothDy_LtL);
    this->SmatMz =  Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_DtD*this->matSmoothDz_LtL);
    size_t inversionTYPE =linearInv::TYPE_IP;
    //invert in freq domain
    size_t *invKxID = new size_t[this->xLen]();
    size_t kxNum = 0;
    bool forDir = true;
    for(size_t idx=0; idx<this->xLen; ++idx){//直接从1开始
        if(forDir){
            invKxID[idx] = kxNum;
            forDir =false;
        }else{
            invKxID[idx] = this->xLen-1 - kxNum;
            ++kxNum;
            forDir=true;
        }
    }
    // size_t invNUM = this->xLen>>1;
    if(addStart<0){addStart=0;}
    if(addEnd>(this->xLen)){addEnd=this->xLen;}
    for(size_t idKx=addStart; idKx<addEnd; ++idKx){
        if(!this->isIPInvFinished[idKx]){
            this->inversionKx(invKxID[idKx],inversionTYPE);
            this->isIPInvFinished[idKx]=true;
        }
    }//endfor
    delete[] invKxID;
    /*backward*/
    fftw_execute(this->planBackwardChi);
    /*div the size of matrix;*/
    for(size_t idz =0; idz<this->zLen;++idz){
        for(size_t idy=0; idy<this->yLen;++idy){//并不需要对全部的数据rowNumRevised处理
            for(size_t idx=0;idx<this->xLen; ++idx){
                this->modInvChi[idz*(this->colNum*this->rowNum)+idy*this->colNum+idx]/=this->div_Value;
            }//endfor
        }//endfor
    }//endfor
    this->SmatMm.resize(0,0);//这三个是可以不重复生成的
    this->SmatMy.resize(0,0);//
    this->SmatMz.resize(0,0);//
}//endFunc InvertionIP

void emiInv::inversionOP(){
    this->genDiracDeltaFunMatrix();
    this->genSmoothMatrixDy();
    this->genSmoothMatrixDz();
    this->genThicknessMatrix();
    size_t matSize = this->zLen*this->yLen;
    this->SmatMm =  Eigen::MatrixXd::Identity(matSize,matSize);
    this->SmatMy =  Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_DtD*this->matSmoothDy_LtL);
    this->SmatMz =  Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_DtD*this->matSmoothDz_LtL);
    //invert in freq domain
    size_t inversionTYPE =linearInv::TYPE_OP;
    for(size_t idKx=0; idKx<this->xLen; ++idKx){
        this->inversionKx(idKx,inversionTYPE);
    }//endfor
    //backward
    fftw_execute(this->planBackwardSigma);
    //div the size of matrix;
    for(size_t idz =0; idz<this->zLen;++idz){
        for(size_t idy=0; idy<this->yLen;++idy){//并不需要对全部的数据rowNumRevised处理
            for(size_t idx=0;idx<this->xLen; ++idx){
                this->modInvSigma[idz*(this->colNum*this->rowNum)+idy*this->colNum+idx]/=this->div_Value;
            }//endfor
        }//endfor
    }//endfor
    this->SmatMm.resize(0,0);//这三个是可以不重复生成的
    this->SmatMy.resize(0,0);//
    this->SmatMz.resize(0,0);//
}//endFunc InvertionIP

}//end namespace 