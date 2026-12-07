#include "tunInv.h"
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

        /*指针初始化*/
        this->isZeroElem =NULL;
        this->zeroElemNum =0;
        this->origonIDs =NULL;
        this->newIDs =NULL;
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
        this->c_error=1.0;
        this->epsilon_error=1e-4;
        this->delta_error=1e-4;
        this->omega_error=0.5;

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
                    /*测点在中间，这样的话每一个装置的发射源不再一起！*/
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
    double halfDx = 0.5*this->dxChi;
    double halfDy = 0.5*this->dyChi[idy];
    double halfDz = 0.5*this->dzChi[idz];
    bool fieldType = (this->configration[channel] > 10);
    if (fieldType){
    static const double G = 6.672e-11; //重力常数
    double kernal_value=0.0; //initialize
    double rx, ry, rz, r;
    double X[2], Y[2], Z[2];
    X[0] = sLocx -x + halfDx;
    Y[0] = sLocy -y + halfDy;
    Z[0] = sLocz -z + halfDz;
    X[1] = sLocx -x - halfDx;
    Y[1] = sLocy -y - halfDy;
    Z[1] = sLocz -z - halfDz;
    switch (this->configration[channel]) {
        case 10: // HCP 就当作 重力异常处理
            rx = sLocx-x;
            ry = sLocy-y;
            rz = sLocz-z;
            r = sqrt(rx*rx +ry*ry+rz*rz);
            if (r<1e-10) r = 1e-10;
            kernal_value = -dxdydz*G*rz/std::pow(r, 3);
            break;
        case 11: //Ux fomua
            for (int i = 0; i < 2; i++){
                for (int j = 0; j < 2; j++){
                    for (int k = 0; k < 2; k++){
                        r = std::sqrt(X[i]*X[i] + Y[j]*Y[j] + Z[k]*Z[k]);
                        kernal_value += std::pow(-1, i + j + k +3)*(
                            Y[j]*std::log(Z[k]+ r) 
                            + Z[k]*std::log(Y[j] + r) 
                            - X[i]*std::atan2( Y[j]*Z[k], X[i]*r)
                        );
            }}}//end for i,j,k
            kernal_value *= -G;
            break;       
        case 12: //Uy fomua
            for (int i = 0; i < 2; i++){
                for (int j = 0; j < 2; j++){
                    for (int k = 0; k < 2; k++){
                        r = std::sqrt(X[i]*X[i] + Y[j]*Y[j] + Z[k]*Z[k]);
                        kernal_value += std::pow(-1, i + j + k +3)*(
                            Z[k]*std::log(X[i]+ r) 
                            + X[i]*std::log(Z[k] + r) 
                            - Y[j]*std::atan2( Z[k]*X[i], Y[j]*r)
                        );
            }}}//end for i,j,k
            kernal_value *= -G;
            break;    
        case 13: //Uz fomua
            for (int i = 0; i < 2; i++){
                for (int j = 0; j < 2; j++){
                    for (int k = 0; k < 2; k++){
                        r = std::sqrt(X[i]*X[i] + Y[j]*Y[j] + Z[k]*Z[k]);
                        kernal_value += std::pow(-1, i + j + k +3)*(
                            X[i]*std::log(Y[j]+ r) 
                            + Y[j]*std::log(X[i] + r) 
                            + Z[k]*std::atan2( Z[k]*r, X[i]*Y[j])
                        );
            }}}//end for i,j,k
            kernal_value *= -G;
            break;
        case 20: //Uxx
            for (int i = 0; i < 2; i++){
                for (int j = 0; j < 2; j++){
                    for (int k = 0; k < 2; k++){
                        r = std::sqrt(X[i]*X[i] + Y[j]*Y[j] + Z[k]*Z[k]);
                        kernal_value += std::pow(-1, i + j + k +3)*(
                            std::atan2(Y[j]*Z[k], X[i]*r)
                        );
            }}}//end for i,j,k
            kernal_value *= G;
            break;
        case 21: //Uyy
            for (int i = 0; i < 2; i++){
                for (int j = 0; j < 2; j++){
                    for (int k = 0; k < 2; k++){
                        r = std::sqrt(X[i]*X[i] + Y[j]*Y[j] + Z[k]*Z[k]);
                        kernal_value += std::pow(-1, i + j + k +3)*(
                            std::atan2(X[i]*Z[k], Y[j]*r)
                        );
            }}}//end for i,j,k
            kernal_value *= G;
            break;
        case 22: //Uzz
            for (int i = 0; i < 2; i++){
                for (int j = 0; j < 2; j++){
                    for (int k = 0; k < 2; k++){
                        r = std::sqrt(X[i]*X[i] + Y[j]*Y[j] + Z[k]*Z[k]);
                        kernal_value += std::pow(-1, i + j + k +3)*(
                            std::atan2(X[i]*Y[j], Z[k]*r)
                        );
            }}}//end for i,j,k
            kernal_value *= G;
            break;
        case 23: //Uxy
            for (int i = 0; i < 2; i++){
                for (int j = 0; j < 2; j++){
                    for (int k = 0; k < 2; k++){
                        r = std::sqrt(X[i]*X[i] + Y[j]*Y[j] + Z[k]*Z[k]);
                        kernal_value += std::pow(-1, i + j + k +3)*(
                            std::log(Z[k] + r) 
                        );
            }}}//end for i,j,k
            kernal_value *= -G;
            break;
        case 24: //Uxz
            for (int i = 0; i < 2; i++){
                for (int j = 0; j < 2; j++){
                    for (int k = 0; k < 2; k++){
                        r = std::sqrt(X[i]*X[i] + Y[j]*Y[j] + Z[k]*Z[k]);
                        kernal_value += std::pow(-1, i + j + k +3)*(
                            std::log(Y[j] + r) 
                        );
            }}}//end for i,j,k
            kernal_value *= -G;
            break;
        case 25: //Uyz
            for (int i = 0; i < 2; i++){
                for (int j = 0; j < 2; j++){
                    for (int k = 0; k < 2; k++){
                        r = std::sqrt(X[i]*X[i] + Y[j]*Y[j] + Z[k]*Z[k]);
                        kernal_value += std::pow(-1, i + j + k +3)*(
                            std::log(X[i] + r) 
                        );
            }}}//end for i,j,k
            kernal_value *= -G;
            break;
        default:
            std::cout<<"Error in configration: getSensElemH(...)"<<std::endl;
            break;
    }//end switch
    return (COMPLEX128_t)kernal_value;
}else{// fieldType <10 磁化率，计算IP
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
}//endif 
}

void emiInv::forwardIP(){
    this->genSenstiveMatrixIP();
    this->initFFT(linearInv::TYPE_IP);
    fftw_execute(this->planForwardSensH);
    fftw_execute(this->planForward_chi);
    // set as 0.0 before sum, avoid error in multiply execute this subrountine
    size_t sizeData = this->channelLen*this->colNum;
    size_t sizeSens = this->channelLen*this->zLen*this->rowNum*this->colNum;
    size_t sizeMod = this->zLen*this->rowNum*this->colNum;
    for(size_t idx =0; idx<sizeData;++idx){
        this->predDataIP_F[idx] =0.0;
    }

    int COUNT_IP_NAN =0, COUNT_CHI_NAN =0, COUNT_CHI_F_NAN=0, COUNT_SENS_NAN =0, COUNT_SENS_F_NAN=0;
    for(size_t idx=0; idx<sizeSens; ++idx){
        if(std::isnan(this->sensMatH[idx].real())) COUNT_SENS_NAN++;
        if(std::isnan(this->sensMatH_F[idx].real())) COUNT_SENS_F_NAN++;
    }
    if (COUNT_SENS_NAN>0) std::cout<<"Warning: "<<COUNT_SENS_NAN<<" NaN in sensMatH"<<std::endl;
    if (COUNT_SENS_F_NAN>0) std::cout<<"Warning: "<<COUNT_SENS_F_NAN<<" NaN in sensMatH_F"<<std::endl;
    for(size_t idx=0; idx<sizeMod; ++idx){
        if(std::isnan(this->modChi[idx].real())) COUNT_CHI_NAN++;
        if(std::isnan(this->modChi_F[idx].real())) COUNT_CHI_F_NAN++;
    }
    if (COUNT_CHI_NAN>0) std::cout<<"Warning: "<<COUNT_CHI_NAN<<" NaN in modChi"<<std::endl;
    if (COUNT_CHI_F_NAN>0) std::cout<<"Warning: "<<COUNT_CHI_F_NAN<<" NaN in modChi_F"<<std::endl;

    //dot and sum in frequency domain
    size_t predDataID=0;
    size_t shiftLayer = this->rowNum*this->colNum;
    size_t shiftChannel = this->zLen*this->rowNum*this->colNum;
    COUNT_IP_NAN =0;
    COUNT_CHI_NAN =0;
    COUNT_SENS_NAN =0;
    for(size_t idC=0; idC<this->channelLen; ++idC){
        for(size_t idx =0; idx<this->colNum;++idx){
            predDataID = idC*this->colNum+idx;
            for(size_t idz = 0; idz<this->zLen; ++idz){
                for(size_t idy = 0; idy<this->rowNum; ++idy){
                    COMPLEX128_t addVal = this->modChi_F[idz*shiftLayer+idy*this->colNum+idx]*this->sensMatH_F[idC*shiftChannel+idz*shiftLayer+idy*this->colNum+idx];
                    if(std::isnan(addVal.real())) COUNT_IP_NAN++;
                    if(std::isnan(this->modChi_F[idz*shiftLayer+idy*this->colNum+idx].real())) COUNT_CHI_NAN++;
                    if(std::isnan(this->sensMatH_F[idC*shiftChannel+idz*shiftLayer+idy*this->colNum+idx].real())) COUNT_SENS_NAN++;
                    this->predDataIP_F[predDataID] += addVal;
                    }//end for idy
                }//end for idz
            }//end for idx
    }//end for idC

    if(COUNT_IP_NAN>0) std::cout<<COUNT_IP_NAN<<" nan in predDataIP_F_elems"<<std::endl;
    if(COUNT_CHI_NAN>0) std::cout<<COUNT_CHI_NAN<<" nan in modChi_F_elems"<<std::endl;
    if(COUNT_SENS_NAN>0) std::cout<<COUNT_SENS_NAN<<" nan in sensMatH_F_elems"<<std::endl;

    int countINF =0, countNAN =0;
    for(size_t idx =0; idx<sizeData;++idx){
        assert(!std::isnan(this->predDataIP_F[idx].real()));
        assert(!std::isinf(this->predDataIP_F[idx].real()));
        if(std::isnan(this->predDataIP_F[idx].real())) countNAN++;
        if(std::isinf(this->predDataIP_F[idx].real())) countINF++;
    }
    if(countINF>0) std::cout<<countINF<<" inf in predDataIP_F"<<std::endl;
    if(countNAN>0) std::cout<<countNAN<<" nan in predDataIP_F"<<std::endl;

    //BACKFORWARD
    fftw_execute(this->planBackwardIP);
    countINF =0, countNAN =0;
    for(size_t idx =0; idx<sizeData;++idx){
        assert(!std::isnan(this->predDataIP[idx].real()));
        assert(!std::isinf(this->predDataIP[idx].real()));
        if(std::isnan(this->predDataIP[idx].real())) countNAN++;
        if(std::isinf(this->predDataIP[idx].real())) countINF++;
    }
    if(countINF>0) std::cout<<countINF<<" inf in predDataIP"<<std::endl;
    if(countNAN>0) std::cout<<countNAN<<" nan in predDataIP"<<std::endl;

    assert(!std::isnan(this->div_Value) || "div_Value is nan in forwardIP");
    assert(!std::isinf(this->div_Value) || "div_Value is inf in forwardIP");
    if(std::isnan(this->div_Value)) std::cout<<"Error in forwardIP: div_Value is nan"<<std::endl;
    if(std::isinf(this->div_Value)) std::cout<<"Error in forwardIP: div_Value is inf"<<std::endl;
    if(std::abs(this->div_Value)<1e-6) std::cout<<"Error in forwardIP: div_Value is 0.0"<<std::endl;

    //revise the data in space domain
    countINF =0, countNAN =0;
    for(size_t idz = 0; idz<sizeData; ++idz){
        this->predDataIP[idz] /= (this->div_Value);
        if(std::isnan(this->predDataIP[idz].real())) countNAN++;
        if(std::isinf(this->predDataIP[idz].real())) countINF++;
        assert(!std::isnan(this->predDataIP[idz].real()));
        assert(!std::isinf(this->predDataIP[idz].real()));
    }
    if(countINF>0) printf("Error in forwardIP:{%d} inf in predDataIP, div={%e}\n", countINF, this->div_Value);
    if(countNAN>0) printf("Error in forwardIP:{%d} nan in predDataIP, div={%e}\n", countINF, this->div_Value);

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
    size_t matSize = this->zLen*this->yLen-this->zeroElemNum;
    this->matThick_D.resize(matSize,matSize);
    this->matThick_D.reserve(Eigen::VectorXi::Constant(matSize, 15));
    this->SmatMx_Dense_B_const.resize(matSize,matSize);
    // assign data
    size_t idNew = 0;
    size_t idOld = 0;
    for(size_t idz=0; idz<this->zLen; ++idz){
        for(size_t idy=0;idy<this->yLen;++idy){
            idOld = idz*this->yLen+idy;
            if(!this->isZeroElem[idOld]){ /*如果不为空单元*/
                idNew = this->newIDs[idOld];
                this->matThick_D.coeffRef(idNew,idNew) = this->dyChi[idy]*this->dzChi[idz];
                this->SmatMx_Dense_B_const.coeffRef(idNew,idNew) = std::sqrt(this->dyChi[idy]*this->dzChi[idz]);
            }//endIF
        }
    }

    //L**2=> LTL
    this->matThick_DtD = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_D.transpose())*this->matThick_D;
    this->SmatMx_Dense_B_const = this->SmatMx_Dense_B_const.transpose()*this->SmatMx_Dense_B_const;
}
void emiInv::genSmoothMatrixDy(){
    //y方向是数组连续的元素做差
    size_t matSize = this->zLen*this->yLen-this->zeroElemNum;
    size_t rowSize = this->zLen*this->yLen-1;
    // this->matSmoothDy_L = Eigen::MatrixXd::Zero(matSize-1, matSize);
    // Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> spMat;
    this->matSmoothDy_L.resize(rowSize,matSize);
    // assign data
    for(size_t idrow=0; idrow<rowSize;++idrow){//没有最后一行
        if(!this->isZeroElem[idrow]){/*这列元素不为空*/
            this->matSmoothDy_L.coeffRef(idrow,this->newIDs[idrow]) += 1.0;
        } 
        if(!this->isZeroElem[idrow+1]){/*下列元素不为空*/
            this->matSmoothDy_L.coeffRef(idrow,this->newIDs[idrow+1]) += -1.0;
        }        
    }
    //L**2=> LTL
    this->matSmoothDy_LtL.resize(matSize,matSize);
    this->matSmoothDy_LtL.reserve(Eigen::VectorXi::Constant(matSize, 15));
    this->matSmoothDy_LtL = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matSmoothDy_L.transpose())*this->matSmoothDy_L;
}
void emiInv::genSmoothMatrixDz(){
    //z方向是数组间len元素做差
    size_t matSize = this->zLen*this->yLen-this->zeroElemNum;
    size_t shift = this->yLen;
    size_t rowSize = this->zLen*this->yLen-shift;

    // Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> spMat;
    this->matSmoothDz_L.resize(rowSize,matSize);
    // assign data
    for(size_t idrow=0; idrow<rowSize;++idrow){
        if(!this->isZeroElem[idrow]){/*这列元素不为空*/
            this->matSmoothDz_L.coeffRef(idrow,this->newIDs[idrow]) += 1.0;
        }
        if(!this->isZeroElem[idrow+shift]){/*N列后元素不为空*/
            this->matSmoothDz_L.coeffRef(idrow, this->newIDs[idrow+shift]) += -1.0;
        }
    }
    //L**2=> LTL
    this->matSmoothDz_LtL.resize(matSize,matSize);
    this->matSmoothDz_LtL.reserve(Eigen::VectorXi::Constant(matSize, 15));
    this->matSmoothDz_LtL = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matSmoothDz_L.transpose()*this->matSmoothDz_L);
}
void emiInv::getGmatH(size_t idkx, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN){
    // size_t shiftLayer = this->yLen* this->xLen;
    size_t shiftChannel = this->zLen*this->yLen* this->xLen;
    size_t oldID =0; /*原截面的ID; NyNz*/
    for(size_t idC=0; idC<GmatRowN; ++idC){
        for(size_t idNew=0; idNew<GmatColN;++idNew){/*newID*/
            oldID = origonIDs[idNew];
            Gmat[idC*GmatColN +idNew] = this->sensMatH_F[idC*shiftChannel+oldID*this->xLen+idkx];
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
    size_t matSize = this->zLen*this->yLen -this->zeroElemNum;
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

    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> GtGMat = GkxMat.adjoint()*GkxMat;
    // 修正lambda 
#if true
    double lambdaG = std::sqrt(GtGMat.trace().real());
    double base_mxkx = this->base_mx*std::sqrt((this->diracX_F[idKx]*this->diracX_F[idKx]).real());
    double power = this->xLen/2.0f - std::abs(idKx*1.0f-this->xLen/2.0f)+1.0f;
    double power_kx = power*M_PI/this->xLen; // 2*pi/N * 0.5*idk
    double lambdaX2 = std::pow(2.71, -power_kx)*lambdaG/this->base_mx;
    double lambdaY2 = std::pow(2.71, -power_kx)*lambdaG/this->base_my;
    double lambdaZ2 = std::pow(2.71, -power_kx)*lambdaG/this->base_mz;
    double lambdaM2 = std::pow(2.71, -power_kx)*lambdaG/this->base_mi;
    // double lambdaSYM2 = std::pow(1.25, power)*lambdaG/this->base_sym;
    // double lambdaSYM = 0.1*this->lambdaz;
#else
    double lambdaX2=1.0, lambdaY2=1.0, lambdaZ2=1.0, lambdaM2=1.0;
#endif
    Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> Smat =lambdaX2*this->lambdax*this->lambdax*this->diracX_F[idKx]*this->diracX_F[idKx]*this->matThick_DtD \
    +lambdaY2*this->lambday*this->lambday*this->SmatMy\
    +lambdaZ2*this->lambdaz*this->lambdaz*this->SmatMz\
    +lambdaM2*this->lambdam*this->lambdam*this->matThick_DtD*this->SmatMm;
    // -lambdaSYM2*lambdaSYM*lambdaSYM*this->matSym_WtWSmat;


    /*slove linSystem in MUMPS start*/ 
    Eigen::SparseMatrix<COMPLEX128_t> matA = (GtGMat+Smat);
    
    size_t* triplet_rows = new size_t[matA.nonZeros()];
    size_t* triplet_cols = new size_t[matA.nonZeros()];
    COMPLEX128_t* triplet_elems = new COMPLEX128_t[matA.nonZeros()];
    getTriElems(&matA, triplet_rows, triplet_cols, triplet_elems, matA.nonZeros());
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> obsFkxMat(obsFkx,this->channelLen, 1);// trans to eigen3
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> GT_dot_obs_Fk;
    GT_dot_obs_Fk = GkxMat.adjoint()*obsFkxMat;

    COMPLEX128_t* outData= new COMPLEX128_t[matSize]();/*也是降维后的 结果*/
    COMPLEX128_t* rhsData = GT_dot_obs_Fk.data();
    bool showInfoFlag =false;
    MUMPS_slover(triplet_rows, triplet_cols, triplet_elems, matA.nonZeros(), rhsData, outData, matSize, showInfoFlag);
    // ############################################
    // COMPLEX128_t* outData_2= new COMPLEX128_t[matSize]();/*也是降维后的 结果*/
    // MUMPSEigen3(Eigen::Map<Eigen::SparseMatrix<COMPLEX128_t>>(matA.rows(),matA.cols(), 
    //             matA.nonZeros(), matA.outerIndexPtr(), matA.innerIndexPtr(), matA.valuePtr()),
    //             Eigen::Map<Eigen::VectorXcd>(outData_2,matSize),
    //             Eigen::Map<Eigen::VectorXcd>(rhsData,matSize),
    //             false);
    // std::cout<<"    两个求解器是否一致："<<outData[0]<<",   :"<<outData_2[0]<<std::endl;
    // ############################################
    /*slove linSystem in MUMPS end*/
    /*把反演结果组装还原到全局*/
    switch (dataType)
    {
    case linearInv::TYPE_IP:
        for(size_t idx=0; idx<matSize;++idx){
            this->modInvChi_F[this->origonIDs[idx]*this->xLen+idKx] = outData[idx];
        }
        break;
    case linearInv::TYPE_OP:
        for(size_t idx=0; idx<matSize;++idx){
            this->modInvSigma_F[this->origonIDs[idx]*this->xLen+idKx] = outData[idx];
        }
        break;
    default://linearInv::TYPE_IP
        for(size_t idx=0; idx<matSize;++idx){
            this->modInvChi_F[this->origonIDs[idx]*this->xLen+idKx] = outData[idx];
        }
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
void emiInv::inversionIP_multiPara(Eigen::Map<Eigen::ArrayXd> bList_X,
                        Eigen::Map<Eigen::ArrayXd> aList_X,
                        Eigen::Map<Eigen::ArrayXd> aList_Y,
                        Eigen::Map<Eigen::ArrayXd> aList_Z,
                        double* alphaLogs,
                        double* betaLogs,
                        size_t maxLoop,
                        size_t addStart, size_t addEnd){
    size_t modelSize = this->zLen*this->yLen*this->xLen;
    /*初始化反演结果*/
    for(size_t idx=0; idx<modelSize; ++idx){
        this->modInvSigma_F[idx]=0.0;
    }
    this->genDiracDeltaFunMatrix();
    this->genZeroZoneIndex();
    this->genThicknessMatrix();
    this->genSmoothMatrixDy();
    this->genSmoothMatrixDz();

    size_t matSize = this->zLen*this->yLen-this->zeroElemNum;
    this->SmatMm =  Eigen::MatrixXd::Identity(matSize,matSize);

    size_t inversionTYPE =linearInv::TYPE_IP;

    /*获得B矩阵[Bx, By.Bz]*/
    this->SmatMx_Dense_B.resize(matSize, matSize);
    this->BmatVec.push_back(&this->SmatMx_Dense_B(0)); //给x插入一个占位,每个频率还要改值的

    Eigen::MatrixXcd tempMat;
    tempMat.resize(matSize,matSize);
    tempMat= (this->matThick_D.transpose()*this->matSmoothDy_L.transpose()*this->matSmoothDy_L*this->matThick_D);
    this->SmatMy_Dense_B.resize(matSize, matSize);//要赋值需要先分配空间
    getPowMatrix(Eigen::Map<Eigen::MatrixXcd>(&this->SmatMy_Dense_B(0), matSize, matSize),Eigen::Map<Eigen::MatrixXcd>(&tempMat(0), matSize, matSize) );
    this->BmatVec.push_back(&tempMat(0));

    tempMat.resize(0,0);
    tempMat.resize(matSize,matSize);
    tempMat = (this->matThick_D.transpose()*this->matSmoothDz_L.transpose()*this->matSmoothDz_L*this->matThick_D);
    this->SmatMz_Dense_B.resize(matSize, matSize);//要赋值需要先分配空间
    getPowMatrix(Eigen::Map<Eigen::MatrixXcd>(&this->SmatMz_Dense_B(0), matSize, matSize),
    Eigen::Map<Eigen::MatrixXcd>(&tempMat(0), matSize, matSize));
    this->BmatVec.push_back(&tempMat(0));
    

    /*invert in freq domain*/
    /*生成各个频率计算顺序*/
    /*这个数组装的是计算顺序，invKxID[0]=5, 表示能量最大的是kx=5的时候，第0个计算他*/
    size_t *invKxID = new size_t[this->xLen]();
    size_t kxNum = 0;
    bool forDir = true;//正向查询标志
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
    /*按照能量排序*/
    double *energe_F = new double[this->xLen]();
    double tempEnerge=0.0;
    for(size_t idx=0;idx<this->xLen;++idx){
        for(size_t idc=0; idc<this->obsDataNc; ++idc){
            tempEnerge += pow(fabs(this->obsDataIP_F[this->obsDataNc*idc +idx]),2.0);
        }
        energe_F[idx] =tempEnerge;
        tempEnerge=0.0;
    }
    size_t maxPosition = 0;
    for(size_t idx=0; idx<this->xLen; ++idx){
        maxPosition = std::max_element(energe_F,energe_F+this->xLen) - energe_F;
        tempEnerge =energe_F[maxPosition];
        invKxID[idx]=maxPosition;
        energe_F[maxPosition] = -1.0;
    }

    //按顺序计算
    // size_t invNUM = this->xLen>>1;
    //记录下计算得到的正则化参数
    if(addStart<0){addStart=0;}
    if(addEnd>(this->xLen)){addEnd=this->xLen;}
    bool ifReInvKx = true;
    std::cout<<"    JintaiLog:准备进入inversionKx_multiPara_dtdx:"<<std::endl;
    size_t aLen = 3;/*x, y, z*/
    // double* alphaLogs = new double[(addEnd-addStart+1)*maxLoop*aLen](0.0);
    // double* betaLogs = new double[(addEnd-addStart+1)*maxLoop*1](0.0);
    if(ifReInvKx){
        for(size_t idKx=addStart; idKx<addEnd; ++idKx){
                this->inversionKx_multiPara_dtdx(invKxID[idKx],aList_X[invKxID[idKx]], aList_Y[invKxID[idKx]], aList_Z[invKxID[idKx]], bList_X[invKxID[idKx]],Eigen::Map<Eigen::MatrixXd> (alphaLogs+invKxID[idKx]*(maxLoop*aLen), aLen,maxLoop), /*eigen*/
                Eigen::Map<Eigen::VectorXd> (betaLogs+invKxID[idKx]*(maxLoop), maxLoop),
                maxLoop, inversionTYPE);
                this->isIPInvFinished[idKx]=true;
        }//endfor
    }else{
        for(size_t idKx=addStart; idKx<addEnd; ++idKx){
            if(!this->isIPInvFinished[idKx]){
                    this->inversionKx_multiPara_dtdx(invKxID[idKx],aList_X[invKxID[idKx]], aList_Y[invKxID[idKx]], aList_Z[invKxID[idKx]], bList_X[invKxID[idKx]],Eigen::Map<Eigen::MatrixXd> (alphaLogs+invKxID[idKx]*(maxLoop*aLen), aLen,maxLoop), 
                    Eigen::Map<Eigen::VectorXd> (betaLogs+invKxID[idKx]*(maxLoop), maxLoop),
                     maxLoop, inversionTYPE);
                    this->isIPInvFinished[idKx]=true;
                }//endif
        }//endfor !this->isIPInvFinished[idKx]
    }//endIF ifReInvKx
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
    this->SmatMx_Dense_B.resize(0,0);//
    this->SmatMx_Dense_B_const.resize(0,0);//
    this->SmatMy_Dense_B.resize(0,0);//
    this->SmatMz_Dense_B.resize(0,0);//
    this->BmatVec.clear();
}//endFunc InvertionIP_multiPara
void emiInv::inversionKx_multiPara_dtdx(size_t idKx, double &alphaX, double &alphaY, double &alphaZ, double &betaX, 
Eigen::Map<Eigen::MatrixXd> alphaLog, Eigen::Map<Eigen::VectorXd> betaLog, 
size_t &maxLoop, size_t dataType){
    //gen Gmat for G~(kx,ky)
    size_t matSize = this->zLen*this->yLen -this->zeroElemNum;
    /*数据初始化 init inversion data*/
    COMPLEX128_t* Gmat = new COMPLEX128_t[this->channelLen*matSize]();/*AmatArray*/
    COMPLEX128_t* obsFkx = new COMPLEX128_t[this->channelLen]();/*yDeltaArray*/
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
    std::cout<<"    JintaiLog:Line981开始计算多因子正则化反演的参数:"<<std::endl;
    this->SmatMx_Dense_B =std::sqrt(this->diracX_F[idKx])*this->SmatMx_Dense_B_const;
    /*cpp数组转化成eigenVector, trans to eigen3*/
    /*Amat*/
    Eigen::Map<Eigen::MatrixXcd> Amat(Gmat, this->channelLen, matSize);
    // std::cout<<"    JintaiLog:初始化函数参数:"<<std::endl;
    Eigen::VectorXcd xDelta;
    xDelta.resize(matSize);
    size_t aLen = 3; /*x,y,z*/
    Eigen::VectorXd alphaVec(aLen);
    alphaVec<<alphaX, alphaY, alphaZ;
    Eigen::Map<Eigen::VectorXcd> yDelta(obsFkx, matSize);
    // std::cout<<"    JintaiLog:1013:开始正则化反演..."<<std::endl;
    if(alphaLog.rows()!=maxLoop or alphaLog.cols()!=alphaVec.size()){
        std::cout<<"    resize alphaLog:"<<std::endl;
        alphaLog.resize(maxLoop, alphaVec.size());
    }
    if(betaLog.size()!=maxLoop){
        std::cout<<"    resize betaLog:"<<std::endl;
        betaLog.resize(maxLoop);
    }
    multiParameterRegularization(Eigen::Map<Eigen::VectorXd> (&alphaVec[0], aLen),
                                Eigen::Map<Eigen::VectorXcd> (&xDelta[0], matSize),
                                betaX,
                                Eigen::Map<Eigen::VectorXcd> (&yDelta[0], this->channelLen),
                                Eigen::Map<Eigen::MatrixXcd> (&Amat(0), this->channelLen, matSize),
                                this->BmatVec,
                                Eigen::Map<Eigen::MatrixXd> (&alphaLog(0), maxLoop, aLen),
                                Eigen::Map<Eigen::VectorXd> (&betaLog[0], maxLoop),
                                this->epsilon_error,
                                this->delta_error,
                                this->c_error,
                                this->omega_error,
                                maxLoop);
    alphaX=alphaVec[0];
    alphaY=alphaVec[1];
    alphaZ=alphaVec[2];
    // std::cout<<"    JintaiLog_ idkx:"<<idKx<<"正则化反演完成..."<<std::endl;
    /*slove linSystem in MUMPS end*/
    /*把反演结果组装还原到全局*/
    switch (dataType)
    {
    case linearInv::TYPE_IP:
        for(size_t idx=0; idx<matSize;++idx){
            this->modInvChi_F[this->origonIDs[idx]*this->xLen+idKx] = xDelta[idx];
        }
        break;
    case linearInv::TYPE_OP:
        for(size_t idx=0; idx<matSize;++idx){
            this->modInvSigma_F[this->origonIDs[idx]*this->xLen+idKx] = xDelta[idx];
        }
        break;
    default://linearInv::TYPE_IP
        for(size_t idx=0; idx<matSize;++idx){
            this->modInvChi_F[this->origonIDs[idx]*this->xLen+idKx] = xDelta[idx];
        }
        break;
    }//end Switch
    /*释放内存！！！*/
    delete[] Gmat;
    delete[] obsFkx;
    Amat.resize(0,0);
    alphaVec.resize(0);
    yDelta.resize(0);
    xDelta.resize(0,0);
}//endFunc: inversionKx_multiPara

void emiInv::inversionIP(size_t addStart, size_t addEnd){
    size_t modelSize = this->zLen*this->yLen*this->xLen;
    /*初始化反演结果*/
    for(size_t idx=0; idx<modelSize; ++idx){
        this->modInvSigma_F[idx]=0.0;
    }
    this->genDiracDeltaFunMatrix();
    this->genZeroZoneIndex();
    this->genThicknessMatrix();
    this->genSmoothMatrixDy();
    this->genSmoothMatrixDz();
    this->genDistanceMatrix(); //距离加权矩阵
    // this->genSymmetricMatrix(1400.0);//某一深度的对称矩阵；
    // 之间将距离加权矩阵修正在matThick_D上
    if(this->configration[0]>=10){
        this->matThick_D = this->matDis_W*this->matThick_D;
        // this->matThick_D = this->matDis_W;
        this->matThick_DtD = this->matThick_D.transpose()*this->matThick_D;
        std::cout<<"利用距离加权矩阵修正单元大小矩阵"<<std::endl;
    }
    
    size_t matSize = this->zLen*this->yLen-this->zeroElemNum;
    this->SmatMm =  Eigen::MatrixXd::Identity(matSize,matSize);
    std::cout<<"计算光滑矩阵"<<std::endl;
    this->SmatMy =  Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_D.transpose()*this->matSmoothDy_L.transpose()*this->matSmoothDy_L*this->matThick_D);
    this->SmatMz =  Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_D.transpose()*this->matSmoothDz_L.transpose()*this->matSmoothDz_L*this->matThick_D);
    // this->matSym_WtWSmat = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_D.transpose()*this->matSym_WtW.transpose()*this->matThick_D);
    size_t inversionTYPE =linearInv::TYPE_IP;
    std::cout<<"完成计算光滑矩阵"<<std::endl;

    std::cout<<"计算lambda背景值..."<<std::endl;
    this->base_my=0.0;
    this->base_mi=0.0;
    this->base_mz=0.0;
    // this->base_sym = 0.0;
    for (size_t idx=0; idx<matSize; ++idx){//矩阵迹开根号求F范数
        this->base_mi += this->matThick_DtD.coeff(idx,idx).real();
        this->base_my += this->SmatMy.coeff(idx,idx).real();
        this->base_mz += this->SmatMz.coeff(idx,idx).real();
        // this->base_sym += this->matSym_WtWSmat.coeff(idx,idx).real();
    }
    this->base_mi = std::sqrt(this->base_mi);
    this->base_my = std::sqrt(this->base_my);
    this->base_mz = std::sqrt(this->base_mz);
    this->base_mx = this->base_mi;
    // this->base_sym = std::sqrt(this->base_sym);//F范数

    std::cout<<"base_mx:"<<this->base_mx<<",base_my:"<<this->base_my<<",base_mz:"<<this->base_mz<<",base_mi:"<<this->base_mi<<",base_sym:"<<this->base_sym <<std::endl;

    /*invert in freq domain*/
    /*生成各个频率计算顺序*/
    size_t *invKxID = new size_t[this->xLen]();
    size_t kxNum = 0;
    bool forDir = true;//正向查询标志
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
    /*按照能量排序*/
    double *energe_F = new double[this->xLen]();
    double tempEnerge=0.0;
    for(size_t idx=0;idx<this->xLen;++idx){
        for(size_t idc=0; idc<this->obsDataNc; ++idc){
            tempEnerge += pow(fabs(this->obsDataIP_F[this->obsDataNc*idc +idx]),2.0);
        }
        energe_F[idx] =tempEnerge;
        tempEnerge=0.0;
    }
    size_t maxPosition = 0;
    for(size_t idx=0; idx<this->xLen; ++idx){
        maxPosition = std::max_element(energe_F,energe_F+this->xLen) - energe_F;
        tempEnerge =energe_F[maxPosition];
        invKxID[idx]=maxPosition;
        energe_F[maxPosition] = -1.0;
        // std::cout<<"ID:"<<invKxID[idx]<<"Energe:"<<tempEnerge <<std::endl;
    }

    //按顺序计算
    // size_t invNUM = this->xLen>>1;
    if(addStart<0){addStart=0;}
    if(addEnd>(this->xLen)){addEnd=this->xLen;}
    /*这个部分代码，如果使用if段落，不会反演已经反演过的部分
    反之，另外一个部分，*/
    bool ifReInvKx = true;
    if(ifReInvKx){
        for(size_t idKx=addStart; idKx<addEnd; ++idKx){
            this->inversionKx(invKxID[idKx],inversionTYPE);
        }//endfor
    }else{
        for(size_t idKx=addStart; idKx<addEnd; ++idKx){
            if(!this->isIPInvFinished[idKx]){
                this->inversionKx(invKxID[idKx],inversionTYPE);
                this->isIPInvFinished[idKx]=true;
                }//endif
        }//endfor !this->isIPInvFinished[idKx]
    }//endIF ifReInvKx
    // for(size_t idKx=addStart; idKx<addEnd; ++idKx){
    //     if(!this->isIPInvFinished[idKx]){
    //         this->inversionKx(invKxID[idKx],inversionTYPE);
    //         this->isIPInvFinished[idKx]=true;
    //     }
    // }//endfor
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
    this->SmatMy =  Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_D.transpose()*this->matSmoothDy_L.transpose()*this->matSmoothDy_L*this->matThick_D);
    this->SmatMz =  Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matThick_D.transpose()*this->matSmoothDz_L.transpose()*this->matSmoothDz_L*this->matThick_D);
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
void emiInv::setZeroZone(double ymin, double ymax, double zmin, double zmax){
    if(this->isZeroElem==NULL){/*如果还没new 初始化*/
        size_t sizeArray= this->yLen*this->zLen;
        this->isZeroElem = new bool[sizeArray]();
        this->zeroElemNum=0;
        for(size_t idx=0; idx<sizeArray; ++idx){
            this->isZeroElem[idx]=false;
        }
    }
    /*判断是否在外面*/
    if (ymin>this->ygridArr_Plus1[this->yLen] 
        || ymax<this->ygridArr_Plus1[0] 
        || zmin>this->zgridArr_Plus1[this->zLen] 
        || zmax<this->zgridArr_Plus1[0]){
        std::cout<<"No zeroZone in this range. all cells are active."<<std::endl;
        return;
    }
    size_t yStart = coordIndex(ymin+1e-9, this->ygridArr_Plus1, (this->yLen+1));
    size_t yEnd = coordIndex(ymax-1e-9, this->ygridArr_Plus1, (this->yLen+1));

    size_t zStart =coordIndex(zmin+1e-9, this->zgridArr_Plus1, (this->yLen+1));
    size_t zEnd =coordIndex(zmax+1e-9, this->zgridArr_Plus1, (this->yLen+1));

    this->zeroElemNum += (yEnd-yStart+1)*(zEnd-zStart+1);
    for(size_t idz=zStart; idz<=zEnd; ++idz){/*标记yz截面上这里是zeroZone边界*/
        for(size_t idy=yStart; idy<=yEnd; ++idy){
            this->isZeroElem[idz*this->zLen+idy] =true;
        }
    }
}
void emiInv::genZeroZoneIndex(){
    size_t newSize = this->yLen*this->zLen-this->zeroElemNum;
    if(this->origonIDs!=NULL){/*不为空，更新重新计算*/
        delete[] this->origonIDs;
        this->origonIDs =NULL;
        delete[] this->newIDs;
        this->newIDs =NULL;
    }
    this->origonIDs = new size_t[newSize];
    this->newIDs = new int[this->yLen*this->zLen]; /*-2333为不存在*/
    size_t countID = 0;
    int oldID = 0;
    for(size_t idz=0; idz<this->zLen; ++idz){
        for(size_t idy=0; idy<this->yLen; ++idy){
            oldID = idz*this->yLen+idy;
            if(!this->isZeroElem[oldID]){/*不是0单元则存在，找到其原位置*/
                this->origonIDs[countID] = oldID;
                this->newIDs[oldID] = countID;
                countID++;
            }else{/*为0单元,新位置不存在*/
                this->newIDs[oldID] = linearInv::NOT_EXIST;
            }//endIF
            
        }//endFor
    }//endFor

}//endFunc: genZeroZoneIndex

void emiInv::setError(double c_error, double omega_error, double epsilon_error,double delta_error){
    this->c_error = c_error;
    this->epsilon_error = epsilon_error;
    this->delta_error = delta_error;
    this->omega_error = omega_error;
};

void emiInv::inversionWithPara(Eigen::Map<Eigen::ArrayXd> bList_X,
                        Eigen::Map<Eigen::ArrayXd> aList_X,
                        Eigen::Map<Eigen::ArrayXd> aList_Y,
                        Eigen::Map<Eigen::ArrayXd> aList_Z,
                        size_t addStart, size_t addEnd){
    size_t modelSize = this->zLen*this->yLen*this->xLen;
    /*初始化反演结果*/
    for(size_t idx=0; idx<modelSize; ++idx){
        this->modInvSigma_F[idx]=0.0;
    }
    this->genDiracDeltaFunMatrix();
    this->genZeroZoneIndex();
    this->genThicknessMatrix();
    this->genSmoothMatrixDy();
    this->genSmoothMatrixDz();

    size_t matSize = this->zLen*this->yLen-this->zeroElemNum;
    this->SmatMm =  Eigen::MatrixXd::Identity(matSize,matSize);

    size_t inversionTYPE =linearInv::TYPE_IP;

    /*获得B矩阵[Bx, By.Bz]*/
    this->SmatMx_Dense_B.resize(matSize, matSize);
    this->BmatVec.push_back(&this->SmatMx_Dense_B(0)); //给x插入一个占位,每个频率还要改值的

    Eigen::MatrixXcd tempMat;
    tempMat.resize(matSize,matSize);
    tempMat= (this->matThick_D.transpose()*this->matSmoothDy_L.transpose()*this->matSmoothDy_L*this->matThick_D);
    this->SmatMy_Dense_B.resize(matSize, matSize);//要赋值需要先分配空间
    getPowMatrix(Eigen::Map<Eigen::MatrixXcd>(&this->SmatMy_Dense_B(0), matSize, matSize),Eigen::Map<Eigen::MatrixXcd>(&tempMat(0), matSize, matSize) );
    this->BmatVec.push_back(&tempMat(0));

    tempMat.resize(0,0);
    tempMat.resize(matSize,matSize);
    tempMat = (this->matThick_D.transpose()*this->matSmoothDz_L.transpose()*this->matSmoothDz_L*this->matThick_D);
    this->SmatMz_Dense_B.resize(matSize, matSize);//要赋值需要先分配空间
    getPowMatrix(Eigen::Map<Eigen::MatrixXcd>(&this->SmatMz_Dense_B(0), matSize, matSize),
    Eigen::Map<Eigen::MatrixXcd>(&tempMat(0), matSize, matSize));
    this->BmatVec.push_back(&tempMat(0));
    

    /*invert in freq domain*/
    /*生成各个频率计算顺序*/
    /*这个数组装的是计算顺序，invKxID[0]=5, 表示能量最大的是kx=5的时候，第0个计算他*/
    size_t *invKxID = new size_t[this->xLen]();
    size_t kxNum = 0;
    bool forDir = true;//正向查询标志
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
    /*按照能量排序*/
    double *energe_F = new double[this->xLen]();
    double tempEnerge=0.0;
    for(size_t idx=0;idx<this->xLen;++idx){
        for(size_t idc=0; idc<this->obsDataNc; ++idc){
            tempEnerge += pow(fabs(this->obsDataIP_F[this->obsDataNc*idc +idx]),2.0);
        }
        energe_F[idx] =tempEnerge;
        tempEnerge=0.0;
    }
    size_t maxPosition = 0;
    for(size_t idx=0; idx<this->xLen; ++idx){
        maxPosition = std::max_element(energe_F,energe_F+this->xLen) - energe_F;
        tempEnerge =energe_F[maxPosition];
        invKxID[idx]=maxPosition;
        energe_F[maxPosition] = -1.0;
    }

    //按顺序计算
    // size_t invNUM = this->xLen>>1;
    //记录下计算得到的正则化参数
    if(addStart<0){addStart=0;}
    if(addEnd>(this->xLen)){addEnd=this->xLen;}
    bool ifReInvKx = true;
    std::cout<<"    JintaiLog:准备进入inversionKx_withPara:"<<std::endl;
    size_t aLen = 3;/*x, y, z*/
    if(ifReInvKx){
        for(size_t idKx=addStart; idKx<addEnd; ++idKx){
                this->inversionWithPara_Kx(invKxID[idKx],aList_X[invKxID[idKx]], aList_Y[invKxID[idKx]], aList_Z[invKxID[idKx]], bList_X[invKxID[idKx]], inversionTYPE);
                this->isIPInvFinished[idKx]=true;
        }//endfor
    }else{
        for(size_t idKx=addStart; idKx<addEnd; ++idKx){
            if(!this->isIPInvFinished[idKx]){
                    this->inversionWithPara_Kx(invKxID[idKx],aList_X[invKxID[idKx]], aList_Y[invKxID[idKx]], aList_Z[invKxID[idKx]], bList_X[invKxID[idKx]], inversionTYPE);
                    this->isIPInvFinished[idKx]=true;
                }//endif
        }//endfor !this->isIPInvFinished[idKx]
    }//endIF ifReInvKx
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
    this->SmatMx_Dense_B.resize(0,0);//
    this->SmatMx_Dense_B_const.resize(0,0);//
    this->SmatMy_Dense_B.resize(0,0);//
    this->SmatMz_Dense_B.resize(0,0);//
    this->BmatVec.clear();
}//endFunc InvertionIP_multiPara

void emiInv::inversionWithPara_Kx(size_t idKx, double &alphaX, double &alphaY, double &alphaZ, double &betaX, size_t dataType){
    //gen Gmat for G~(kx,ky)
    size_t matSize = this->zLen*this->yLen -this->zeroElemNum;
    /*数据初始化 init inversion data*/
    COMPLEX128_t* Gmat = new COMPLEX128_t[this->channelLen*matSize]();/*AmatArray*/
    COMPLEX128_t* obsFkx = new COMPLEX128_t[this->channelLen]();/*yDeltaArray*/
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
    this->SmatMx_Dense_B =std::sqrt(this->diracX_F[idKx])*this->SmatMx_Dense_B_const;
    /*cpp数组转化成eigenVector, trans to eigen3*/
    /*Amat*/
    Eigen::Map<Eigen::MatrixXcd> Amat(Gmat, this->channelLen, matSize);
    Eigen::VectorXcd xDelta;
    xDelta.resize(matSize);
    size_t aLen = 3; /*x,y,z*/
    Eigen::VectorXd alphaVec(aLen);
    alphaVec<<alphaX, alphaY, alphaZ;
    Eigen::Map<Eigen::VectorXcd> yDelta(obsFkx, matSize);
    /*step2: slove linSystem (A∗A + βI + ∑l i=1 αiB∗ i Bi )x = A∗yδ*/
    Eigen::MatrixXcd linMat;
    linMat.resize(matSize,matSize);
    Eigen::SparseMatrix<COMPLEX128_t> S_spView;
    Eigen::VectorXcd AtyDelta = Amat.transpose()*yDelta;
    linMat = Amat.transpose()*Amat+ betaX* Eigen::MatrixXcd::Identity(matSize,matSize);
    linMat+= (alphaVec[0]*(this->diracX_F[idKx]*this->diracX_F[idKx]*this->matThick_DtD) +alphaVec[1]*this->SmatMy +alphaVec[2]*this->SmatMz);
    // for(size_t idx=0; idx<aLen; ++idx){
    //     Eigen::Map<Eigen::MatrixXcd> Bmat(this->BmatVec[idx], matSize, matSize);
    //     linMat += alphaVec[idx]*Bmat.transpose()*Bmat;
    //     }
    S_spView = linMat.sparseView();
    MUMPSEigen3(Eigen::Map<Eigen::SparseMatrix<COMPLEX128_t>>(S_spView.rows(),S_spView.cols(), 
                S_spView.nonZeros(), S_spView.outerIndexPtr(), S_spView.innerIndexPtr(), S_spView.valuePtr()),
                Eigen::Map<Eigen::VectorXcd>(&xDelta(0),matSize),
                Eigen::Map<Eigen::VectorXcd>(&AtyDelta(0),matSize),
                true);
    /*slove linSystem in MUMPS end*/
    /*把反演结果组装还原到全局*/
    switch (dataType)
    {
    case linearInv::TYPE_IP:
        for(size_t idx=0; idx<matSize;++idx){
            this->modInvChi_F[this->origonIDs[idx]*this->xLen+idKx] = xDelta[idx];
        }
        break;
    case linearInv::TYPE_OP:
        for(size_t idx=0; idx<matSize;++idx){
            this->modInvSigma_F[this->origonIDs[idx]*this->xLen+idKx] = xDelta[idx];
        }
        break;
    default://linearInv::TYPE_IP
        for(size_t idx=0; idx<matSize;++idx){
            this->modInvChi_F[this->origonIDs[idx]*this->xLen+idKx] = xDelta[idx];
        }
        break;
    }//end Switch
    /*释放内存！！！*/
    delete[] Gmat;
    delete[] obsFkx;
    Amat.resize(0,0);
    alphaVec.resize(0);
    yDelta.resize(0);
    xDelta.resize(0,0);
}//endFunc: inversionKx_multiPara


void linearInv::emiInv::genDistanceMatrix()
{
    double beta = 1.0;/*控制约束程度*/
    double powerR=3.0;
    double G;
    // static const double G = 6.672e-11; //重力常数
    if(this->configration[0]>=10) {
        G = 6.672e-11;
    }else{
        G = 1.0; //电磁法就不管这个了
    }
    size_t matSize = this->zLen*this->yLen-this->zeroElemNum;
    this->matDis_W.resize(matSize,matSize);
    this->matDis_W.reserve(Eigen::VectorXi::Constant(matSize, 15));
    Eigen::SparseMatrix<COMPLEX128_t> cumuDis_W(matSize, matSize);
    Eigen::SparseMatrix<COMPLEX128_t> DepthW(matSize, matSize);
    Eigen::SparseMatrix<COMPLEX128_t> alphaW(matSize, matSize);
    Eigen::SparseMatrix<COMPLEX128_t> negaAlphaW(matSize, matSize);
    Eigen::SparseMatrix<COMPLEX128_t> lineTypeW(matSize, matSize);
    //W_ii 是该单元到所有测点距离的平方的倒数的和 的beta次方
    // assign data
    size_t idNew = 0;
    size_t idOld = 0;
    double cellZ, cellY, sLocY, sLocZ;
    Eigen::VectorXd disVec(this->channelLen);//每个数据通道一个距离
    Eigen::VectorXd disDep(this->channelLen);
    double baseR;
    double zMax = this->zgridArr_Plus1[this->zLen], zEpsilon = 1e-3;
    //统计地表测线和地下测线的数量
    //地表和地下测线总数的权重
    int groundLineNum=0, undergroundLineNum=0;
    double groundNumWeight, undergroundNumWeight, usedTypeWeight;
    for(size_t idC=0;idC<this->channelLen;++idC){
        if (this->sLocz[idC]>100){
            undergroundLineNum++;
        }else{
            groundLineNum++;
        }
    }
    groundNumWeight = (this->channelLen+1)/(1+groundLineNum);
    undergroundNumWeight =  (this->channelLen+1)/(1+undergroundLineNum);
    for(size_t idz=0; idz<this->zLen; ++idz){
        for(size_t idy=0;idy<this->yLen;++idy){
            idOld = idz*this->yLen+idy;
            if(!this->isZeroElem[idOld]){ /*如果不为空单元*/
                idNew = this->newIDs[idOld];
                cellZ = 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]);
                cellY = 0.5*(this->ygridArr_Plus1[idy]+this->ygridArr_Plus1[idy+1]);
                baseR = 0.5*std::sqrt(this->dyChi[idy]*this->dyChi[idy]+this->dzChi[idz]*this->dzChi[idz]);
                for(size_t idC=0;idC<this->channelLen;++idC){
                    sLocY = this->sLocy[idC]-0.5* this->receShift_y[idC];
                    sLocZ = this->sLocz[idC]-0.5* this->receShift_z[idC];
                    double r = 1e-3+ sqrt((cellY-sLocY)*(cellY-sLocY)+(cellZ-sLocZ)*(cellZ-sLocZ));
                    double z = 1e-3+ std::abs(cellZ - sLocZ);
                    if (sLocZ >0) {
                        usedTypeWeight=undergroundNumWeight;
                    }else{
                        usedTypeWeight=groundNumWeight;
                    }
                    disVec.coeffRef(idC) = usedTypeWeight*1.0/std::pow(r, powerR); // 1/r2
                    // disVec.coeffRef(idC) = usedTypeWeight*r; // 1/r2
                    disDep.coeffRef(idC) = usedTypeWeight*std::pow(r*usedTypeWeight, powerR); // r
                }
                this->matDis_W.coeffRef(idNew,idNew) = G*std::pow(disVec.sum(), 1);
                DepthW.coeffRef(idNew,idNew) = G*std::pow(disDep.sum(), 1);
                alphaW.coeffRef(idNew,idNew) = std::pow(cellZ/(zMax+zEpsilon), powerR);
                negaAlphaW.coeffRef(idNew,idNew) = 1.0- std::pow(cellZ/(zMax+zEpsilon),  powerR);
            }//endIF
        }
    }
    double lambda = this->matDis_W.norm()/DepthW.norm(); //F范数比值
    // this->matDis_W = this->matDis_W*negaAlphaW + lambda*alphaW*DepthW;
    //L**2=> LTL
    this->matDis_WtW = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matDis_W.transpose())*this->matDis_W;
}

void emiInv::genSymmetricMatrix(double zTunnelLoc)
{
    size_t matSize = this->zLen*this->yLen-this->zeroElemNum;
    this->matSym_W.resize(matSize,matSize);
    this->matSym_W.reserve(Eigen::VectorXi::Constant(matSize, 15));
    double cellZ, cellY, aimCellZ;
    double zMax = this->zgridArr_Plus1[this->zLen];
    size_t idOld,idNew;
    for(size_t idz=0; idz<this->zLen; ++idz){
        for(size_t idy=0;idy<this->yLen;++idy){
            idOld = idz*this->yLen+idy;
            if(!this->isZeroElem[idOld]){ /*如果不为空单元*/
                idNew = this->newIDs[idOld];
                cellZ = 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]);
                cellY = 0.5*(this->ygridArr_Plus1[idy]+this->ygridArr_Plus1[idy+1]);
                aimCellZ = 2.0*zTunnelLoc-cellZ;
                if (aimCellZ>zMax || aimCellZ<0.0){
                    this->matSym_W.coeffRef(idNew,idNew) = 2;
                }else{
                    size_t idzTarget = coordIndex(aimCellZ, this->zgridArr_Plus1, (this->zLen+1));
                    size_t idSym = this->newIDs[idzTarget*this->yLen+idy];
                    this->matSym_W.coeffRef(idNew,idSym) = 1.0;
                    this->matSym_W.coeffRef(idSym,idNew) = 1.0;
                }
            }//endIF
        }
    }
    this->matSym_WtW = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matSym_W.transpose())*this->matSym_W;
}

}//end namespace 