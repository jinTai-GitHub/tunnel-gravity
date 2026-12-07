#include "/home/jintai/proj/linearInv/module/halfSpaceEMI/linearInv.h"
namespace linearInv {
emiInv::emiInv(){};
emiInv::~emiInv(){};
emiInv::emiInv(double* xgridArr, double* resxGridArr, size_t xLen,
                double* ygridArr, double* resyGridArr, size_t yLen,
                double* zgridArr_Plus1, size_t zLenPlus1,
                double* sHeightArr, size_t sHeightArrLen,
                double sourceI, double sourceS, double sourceFreq, 
                double airSigma){
        //xgrid,ygrid 输入中心坐标, zgrid输入网格节点坐标
        this->sourceI = sourceI;
        this->sourceS =sourceS;
        this->sourceFreq = sourceFreq;
        this->airSigma = airSigma;

        this->xgridArr = xgridArr;
        this->ygridArr = ygridArr;
        this->zgridArr_Plus1 = zgridArr_Plus1;
        this->resxGridArr = resxGridArr;// 测网和参数网格大小相同,以后在调
        this->resyGridArr = resyGridArr;// 测网和参数网格大小相同
        this->xLen = xLen;
        this->yLen = yLen;
        this->zLen = zLenPlus1-1;
        this->sHeight = sHeightArr;
        this->sHeightLen = sHeightArrLen;

        this->dxChi = fabs(xgridArr[1]-xgridArr[0]);
        this->dyChi = fabs(ygridArr[1]-ygridArr[0]);

        this->dzChi = new double[this->zLen];
        for(size_t idz=0; idz<this->zLen; ++idz){
            this->dzChi[idz] = fabs(zgridArr_Plus1[idz+1]-zgridArr_Plus1[idz]);
        }//每一层厚度不同

        this->colNum = this->xLen;
        this->rowNum = this->yLen;

        //new 并且初始化为0
        this->modChi =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modChi_F =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modSigma =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modSigma_F =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        //敏感度矩阵
        this->sensMatH = new COMPLEX128_t[this->sHeightLen*this->zLen* this->rowNum* this->colNum]();
        this->sensMatH_F = new COMPLEX128_t[this->sHeightLen*this->zLen* this->rowNum* this->colNum]();
        this->sensMatE = new COMPLEX128_t[this->sHeightLen*this->zLen* this->rowNum* this->colNum]();
        this->sensMatE_F = new COMPLEX128_t[this->sHeightLen*this->zLen* this->rowNum* this->colNum]();
        //预测值
        this->predDataIP_F = new COMPLEX128_t[this->sHeightLen*this->rowNum* this->colNum]();
        this->predDataIP = new COMPLEX128_t[this->sHeightLen*this->rowNum* this->colNum]();
        this->predDataOP_F = new COMPLEX128_t[this->sHeightLen*this->rowNum* this->colNum]();
        this->predDataOP = new COMPLEX128_t[this->sHeightLen*this->rowNum* this->colNum]();
        //FFT逆变换除以一个数
        this->div_Value = (double) this->rowNum* this->colNum;

        int rank =2;
        int n[] = {(int) this->rowNum, (int)this->colNum};
        int howmanyForSens = this->sHeightLen*this->zLen;
        int howmanyForChi = this->zLen;
        int howmanyForData = this->sHeightLen;
        int idist = n[0]*n[1], odist = n[0]*n[1];
        int istride  = 1, ostride =1; /* array is contiguous in memory */
        int *inembed = n, *onembed = n;
        this->planForwardSensH = fftw_plan_many_dft(rank,  n,  howmanyForSens,
                             reinterpret_cast<fftw_complex*> (&this->sensMatH[0]), inembed,
                              istride,  idist,
                             reinterpret_cast<fftw_complex*> (&this->sensMatH_F[0]), onembed,
                              ostride,  odist,
                             FFTW_FORWARD, FFTW_MEASURE);
        this->planForwardSensE = fftw_plan_many_dft(rank,  n,  howmanyForSens,
                             reinterpret_cast<fftw_complex*> (&this->sensMatE[0]), inembed,
                              istride,  idist,
                             reinterpret_cast<fftw_complex*> (&this->sensMatE_F[0]), onembed,
                              ostride,  odist,
                             FFTW_FORWARD, FFTW_MEASURE);
        this->planForward_chi = fftw_plan_many_dft( rank,  n,  howmanyForChi,
                             reinterpret_cast<fftw_complex*> (&this->modChi[0]), inembed,
                              istride,  idist,
                             reinterpret_cast<fftw_complex*> (&this->modChi_F[0]), onembed,
                              ostride,  odist,
                             FFTW_FORWARD, FFTW_MEASURE);
        this->planForward_sigma = fftw_plan_many_dft( rank,  n,  howmanyForChi,
                             reinterpret_cast<fftw_complex*> (&this->modSigma[0]), inembed,
                              istride,  idist,
                             reinterpret_cast<fftw_complex*> (&this->modSigma_F[0]), onembed,
                              ostride,  odist,
                             FFTW_FORWARD, FFTW_MEASURE);
        this->planBackwardIP = fftw_plan_many_dft( rank,  n,  howmanyForData,
                             reinterpret_cast<fftw_complex*> (&this->predDataIP_F[0]), inembed,
                              istride,  idist,
                             reinterpret_cast<fftw_complex*> (&this->predDataIP[0]), onembed,
                              ostride,  odist,
                             FFTW_BACKWARD, FFTW_MEASURE);

        this->planBackwardOP = fftw_plan_many_dft( rank,  n,  howmanyForData,
                             reinterpret_cast<fftw_complex*> (&this->predDataOP_F[0]), inembed,
                              istride,  idist,
                             reinterpret_cast<fftw_complex*> (&this->predDataOP[0]), onembed,
                              ostride,  odist,
                             FFTW_BACKWARD, FFTW_MEASURE);
        //inverse
        this->lambdax = 1.0;
        this->lambday = 1.0;
        this->lambdaz = 1.0;
        this->modInvChi =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modInvChi_F =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modInvChiToal = new COMPLEX128_t[this->zLen* this->yLen* this->xLen]();

        this->modInvSigma =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modInvSigma_F =  new COMPLEX128_t[this->zLen* this->rowNum* this->colNum]();
        this->modInvSigmaToal = new COMPLEX128_t[this->zLen* this->yLen* this->xLen]();

        this->planBackwardChi = fftw_plan_many_dft( rank,  n,  howmanyForChi,
                             reinterpret_cast<fftw_complex*> (&this->modInvChi_F[0]), inembed, istride,  idist,
                             reinterpret_cast<fftw_complex*> (&this->modInvChi[0]), onembed,
                              ostride,  odist,
                             FFTW_BACKWARD, FFTW_MEASURE);
        this->planBackwardSigma = fftw_plan_many_dft( rank,  n,  howmanyForChi,
                             reinterpret_cast<fftw_complex*> (&this->modInvSigma_F[0]), inembed, istride,  idist,
                             reinterpret_cast<fftw_complex*> (&this->modInvSigma[0]), onembed,
                              ostride,  odist,
                             FFTW_BACKWARD, FFTW_MEASURE);

        this->filt = kong61_2007();
}

COMPLEX128_t emiInv::forwardPt(const double &xTarget, const double &yTarget, const double &zTarget, const size_t &channel){
        COMPLEX128_t resValue =0.;
        for(size_t idz=0; idz<zLen; ++idz){
            for(size_t idy=0; idy<yLen; ++idy){
                for(size_t idx=0; idx<xLen; ++idx){
                    resValue += ( (*(this->modChi+idz*(this->rowNum*this->colNum)+idy*this->colNum+idx))*this->getSensElemH(this->xgridArr[idx]-xTarget, this->ygridArr[idy]-yTarget, 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]), channel));
                }//endfor
            }//endfor
        }//endfor
        return resValue;
}
void emiInv::setConfigration(size_t* configs, size_t configLen){
    this->configration =configs;
}
void emiInv::setReceiverShift(double* shiftx, double* shifty ){
    this->receShift_x = shiftx;
    this->receShift_y = shifty;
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
void emiInv::genSenstiveMatrixIP(){
    double *xgrid = new double[this->colNum]();//初始化为0
    double *ygrid = new double[this->rowNum]();//初始化为0
    // size_t xGridLen = this->xLen; //测网的大小
    // size_t yGridLen = this->yLen;
    for(size_t idx=1; idx<=(this->colNum>>1);++idx){//直接从1开始
        xgrid[this->colNum-idx] = -1.0*idx*this->dxChi;
        xgrid[idx] = idx*this->dxChi;
    }
    for(size_t idy=1; idy<=(this->rowNum>>1);++idy){//直接从1开始
        ygrid[this->rowNum-idy] = -1.0*idy*this->dyChi;
        ygrid[idy] = idy*this->dyChi;
    }
    //leftUp
    for(size_t idC=0; idC<this->sHeightLen; ++idC){
        for(size_t idz = 0; idz<this->zLen; ++idz){
            for(size_t idy = 0; idy<this->rowNum; ++idy){
                for(size_t idx =0; idx<this->colNum;++idx){
                    this->sensMatH[idC*(this->zLen*this->rowNum*this->colNum)+idz*(this->rowNum*this->colNum)+idy*this->colNum+idx] = this->getSensElemH(xgrid[idx], ygrid[idy], 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]), idC);
                }//endfor idx
            }//endfor idy
        }// endfor idz
    }//endfor idC
}
void emiInv::genSenstiveMatrixOP(){
    double *xgrid = new double[this->colNum]();//初始化为0
    double *ygrid = new double[this->rowNum]();//初始化为0
    // size_t xGridLen = this->xLen; //测网的大小
    // size_t yGridLen = this->yLen;
    for(size_t idx=1; idx<=(this->colNum>>1);++idx){//直接从1开始
        xgrid[this->colNum-idx] = -1.0*idx*this->dxChi;
        xgrid[idx] = idx*this->dxChi;
    }
    for(size_t idy=1; idy<=(this->rowNum>>1);++idy){//直接从1开始
        ygrid[this->rowNum-idy] = -1.0*idy*this->dyChi;
        ygrid[idy] = idy*this->dyChi;
    }
    //leftUp
    for(size_t idC=0; idC<this->sHeightLen; ++idC){
        for(size_t idz = 0; idz<this->zLen; ++idz){
            for(size_t idy = 0; idy<this->rowNum; ++idy){
                for(size_t idx =0; idx<this->colNum;++idx){
                    this->sensMatE[idC*(this->zLen*this->rowNum*this->colNum)+idz*(this->rowNum*this->colNum)+idy*this->colNum+idx] = this->getSensElemE(xgrid[idx], ygrid[idy], 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]), idC);
                }//endfor idx
            }//endfor idy
        }// endfor idz
    }//endfor idC
}
void emiInv::reGenSens_OP(size_t mod){
    double *xgrid = new double[this->colNum]();//初始化为0
    double *ygrid = new double[this->rowNum]();//初始化为0
    // size_t xGridLen = this->xLen; //测网的大小
    // size_t yGridLen = this->yLen;
    for(size_t idx=1; idx<=(this->colNum>>1);++idx){//直接从1开始
        xgrid[this->colNum-idx] = -1.0*idx*this->dxChi;
        xgrid[idx] = idx*this->dxChi;
    }
    for(size_t idy=1; idy<=(this->rowNum>>1);++idy){//直接从1开始
        ygrid[this->rowNum-idy] = -1.0*idy*this->dyChi;
        ygrid[idy] = idy*this->dyChi;
    }
    //leftUp
    switch (mod)
    {
    case 1:
        for(size_t idC=0; idC<this->sHeightLen; ++idC){
            for(size_t idz = 0; idz<this->zLen; ++idz){
                for(size_t idy = 0; idy<this->rowNum; ++idy){
                    for(size_t idx =0; idx<this->colNum;++idx){
                        this->sensMatE[idC*(this->zLen*this->rowNum*this->colNum)+idz*(this->rowNum*this->colNum)+idy*this->colNum+idx] = this->getSensElemE(xgrid[idx], ygrid[idy], 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]), idC);
                    }//endfor idx
                }//endfor idy
            }// endfor idz
        }//endfor idC
        break;
    case 2:
        for(size_t idC=0; idC<this->sHeightLen; ++idC){
            for(size_t idz = 0; idz<this->zLen; ++idz){
                for(size_t idy = 0; idy<this->rowNum; ++idy){
                    for(size_t idx =0; idx<this->colNum;++idx){
                        this->sensMatE[idC*(this->zLen*this->rowNum*this->colNum)+idz*(this->rowNum*this->colNum)+idy*this->colNum+idx] = this->getSensElemE_2(xgrid[idx], ygrid[idy], 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]), idC);
                    }//endfor idx
                }//endfor idy
            }// endfor idz
        }//endfor idC
        break;
    case 3:
        for(size_t idC=0; idC<this->sHeightLen; ++idC){
            for(size_t idz = 0; idz<this->zLen; ++idz){
                for(size_t idy = 0; idy<this->rowNum; ++idy){
                    for(size_t idx =0; idx<this->colNum;++idx){
                        this->sensMatE[idC*(this->zLen*this->rowNum*this->colNum)+idz*(this->rowNum*this->colNum)+idy*this->colNum+idx] = this->getSensElemE_3(xgrid[idx], ygrid[idy], 0.5*(this->zgridArr_Plus1[idz]+this->zgridArr_Plus1[idz+1]), idC);
                    }//endfor idx
                }//endfor idy
            }// endfor idz
        }//endfor idC
        break;
    default:
        break;
    }
}
void emiInv::forwardIP(){
    fftw_execute(this->planForwardSensH);
    fftw_execute(this->planForward_chi);
    size_t shiftLayer = this->rowNum*this->colNum;
    size_t shiftChannel = this->zLen*this->rowNum*this->colNum;

    // set as 0.0 avoid error in multi execute this subrountine
    for(size_t idC=0; idC<this->sHeightLen; ++idC){
        for(size_t idy = 0; idy<this->rowNum; ++idy){
            for(size_t idx =0; idx<this->colNum;++idx){
                this->predDataIP_F[idC*shiftLayer+idy*this->colNum+idx] =0.0;
            }
        }
    }
    //dot in frequency domain
    for(size_t idC=0; idC<this->sHeightLen; ++idC){
        for(size_t idz = 0; idz<this->zLen; ++idz){
            for(size_t idy = 0; idy<this->rowNum; ++idy){
                for(size_t idx =0; idx<this->colNum;++idx){
                    this->predDataIP_F[idC*shiftLayer+idy*this->colNum+idx] += this->modChi_F[idz*shiftLayer+idy*this->colNum+idx]*this->sensMatH_F[idC*shiftChannel+idz*shiftLayer+idy*this->colNum+idx];
                }
            }
        }
    }
    //BACKFORWARD
    fftw_execute(this->planBackwardIP);
    size_t sizeData = this->sHeightLen*this->rowNum*this->colNum;
    //revise the data in space domain
    for(size_t idz = 0; idz<sizeData; ++idz){
        this->predDataIP[idz]/=(this->div_Value);
    }
}
void emiInv::forwardOP(){
    fftw_execute(this->planForwardSensE);
    fftw_execute(this->planForward_sigma);

    size_t shiftLayer = this->rowNum*this->colNum;
    size_t shiftChannel = this->zLen*this->rowNum*this->colNum;

    // set as 0.0 avoid error in multi execute this subrountine
    for(size_t idC=0; idC<this->sHeightLen; ++idC){
        for(size_t idy = 0; idy<this->rowNum; ++idy){
            for(size_t idx =0; idx<this->colNum;++idx){
                this->predDataOP_F[idC*shiftLayer+idy*this->colNum+idx] =0.0;
            }
        }
    }
    //dot in frequency domain
    for(size_t idC=0; idC<this->sHeightLen; ++idC){
        for(size_t idz = 0; idz<this->zLen; ++idz){
            for(size_t idy = 0; idy<this->rowNum; ++idy){
                for(size_t idx =0; idx<this->colNum;++idx){
                    this->predDataOP_F[idC*shiftLayer+idy*this->colNum+idx] += this->modSigma_F[idz*shiftLayer+idy*this->colNum+idx]*this->sensMatE_F[idC*shiftChannel+idz*shiftLayer+idy*this->colNum+idx];
                }
            }
        }
    }
    //BACKFORWARD
    fftw_execute(this->planBackwardOP);
    size_t sizeData = this->sHeightLen*this->rowNum*this->colNum;
    //revise the data in space domain
    for(size_t idz = 0; idz<sizeData; ++idz){
        this->predDataOP[idz]/=(this->div_Value);
    }
}

COMPLEX128_t emiInv::getSensElemH(double x, double y, double z, size_t channel){
    size_t idz = coordIndex(z, this->zgridArr_Plus1, (this->zLen+1));
    double dxdydz = this->dxChi*this->dyChi*this->dzChi[idz];
    double sourceHeight = this->sHeight[channel];

    double rela_x = this->receShift_x[channel];
    double rela_y = this->receShift_y[channel];
    double rela_z = 0.0;
    double r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-30){
        r = 1e-30;
    }
    COMPLEX128_t Hp;
    COMPLEX128_t magMom =this->sourceI*this->sourceS;
    // COMPLEX128_t magMom =1.0i*this->sourceFreq*2.0*M_PI*4.0*M_PI*1e-7;// this->sourceI*this->sourceS;
    Hp = -magMom/(4.0*M_PI*pow(r,3.0));

    rela_x = x+0.5*this->receShift_x[channel];
    rela_y = y+0.5*this->receShift_y[channel];
    rela_z = z-sourceHeight;
    r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-30){
        r = 1e-30;
    }
    
    COMPLEX128_t Ht[3];
    magMom =1.0;
    Ht[0] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
    Ht[1] =  3.0*magMom*rela_y*rela_z/(4.0*M_PI*pow(r,5.0));
    Ht[2] = -1.0*magMom/(4.0*M_PI*pow(r,3.0))+3.0*magMom*rela_z*rela_z/(4.0*M_PI*pow(r,5.0));

    magMom =this->sourceI*this->sourceS;//这个i到底是电流还是虚数单位,应该是电流

    rela_x = x-0.5*this->receShift_x[channel];
    rela_y = y-0.5*this->receShift_y[channel];
    r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-30){
        r = 1e-30;
    }
    COMPLEX128_t Hr[3];
    switch (this->configration[channel])
    {
    case linearInv::HCP :
        Hr[0] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
        Hr[1] =  3.0*magMom*rela_y*rela_z/(4.0*M_PI*pow(r,5.0));
        Hr[2] = -magMom/(4.0*M_PI*pow(r,3.0))+3.0*magMom*rela_z*rela_z/(4.0*M_PI*pow(r,5.0));
        break;
    case linearInv::PERPX :
        Hr[0] = 3.0*magMom*rela_x*rela_x/(4.0*M_PI*pow(r,5.0)) -magMom/(4.0*M_PI*pow(r,3.0)) ;
        Hr[1] = 3.0*magMom*rela_x*rela_y/(4.0*M_PI*pow(r,5.0));
        Hr[2] = 3.0*magMom*rela_x*rela_z/(4.0*M_PI*pow(r,5.0));
        break;
    default: //same with linearInv::HCP
        break;
    }
    return -1.0*dxdydz*(Ht[0]*Hr[0]+Ht[1]*Hr[1]+Ht[2]*Hr[2])/fabs(Hp);
}

void emiInv::setObserveData(COMPLEX128_t* obsDataIP, COMPLEX128_t* obsDataOP, size_t channelN, size_t rowN, size_t colN){
    this->obsDataIP = obsDataIP;
    this->obsDataOP = obsDataOP;  
    this->obsData_rowN = rowN;
    this->obsData_colN = colN;
    this->obsData_channelN = channelN;
    this->obsDataIP_F = new COMPLEX128_t[this->obsData_channelN* this->rowNum* this->colNum]();
    this->obsDataOP_F = new COMPLEX128_t[this->obsData_channelN* this->rowNum* this->colNum]();
    //转化到到频率域的傅里叶变换的plan
    int rank =2;
    int n[] = {(int) this->obsData_rowN, (int) this->obsData_colN};
    int howmanyForData =  this->obsData_channelN;
    int idist = n[0]*n[1], odist = n[0]*n[1];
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

void emiInv::genDiracDeltaFunMatrix_1d(){
    //根据内部数据生成矩阵以及矩阵的频率
    this->diracVecExtend_X = new COMPLEX128_t[this->colNum]();//filled zero
    this->diracVecExtend_Xfreq = new COMPLEX128_t[this->colNum]();//filled zero
    this->diracVecExtend_Y = new COMPLEX128_t[this->rowNum]();//filled zero
    this->diracVecExtend_Yfreq = new COMPLEX128_t[this->rowNum]();//filled zero
    // assign data to obsExtend
    *(this->diracVecExtend_X+0) = 1.0;
    *(this->diracVecExtend_X+1) = -1.0;//s(-1)=1
    *(this->diracVecExtend_Y+0) = 1.0;
    *(this->diracVecExtend_Y+1) = -1.0;//s(-1)=1
    // gen Dirac func in freq domain
    fftw_plan planDirac_X = fftw_plan_dft_1d(this->colNum,
                        reinterpret_cast<fftw_complex*> (&this->diracVecExtend_X[0]), reinterpret_cast<fftw_complex*> (&this->diracVecExtend_Xfreq[0]),
                        FFTW_FORWARD,
                        FFTW_ESTIMATE);// FFTW_ESTIMATE. FFTW_MEASURE
    fftw_plan planDirac_Y = fftw_plan_dft_1d(this->rowNum,
                        reinterpret_cast<fftw_complex*> (&this->diracVecExtend_Y[0]), reinterpret_cast<fftw_complex*> (&this->diracVecExtend_Yfreq[0]),
                        FFTW_FORWARD,
                        FFTW_ESTIMATE);// FFTW_ESTIMATE. FFTW_MEASURE
    fftw_execute(planDirac_X);
    fftw_execute(planDirac_Y);
}

void emiInv::genSmoothMatrix_2d(){
    //根据内部数据生成矩阵以及矩阵的频率
    this->matSmooth_LtL = Eigen::MatrixXd::Zero(this->zLen-1, this->zLen);
    // assign data
    for(size_t idrow=0; idrow<this->zLen-1;++idrow){//没有最后一行
        this->matSmooth_LtL(idrow,idrow) = 1.0;
        this->matSmooth_LtL(idrow,idrow+1) = -1.0;
    }
    //L**2=> LTL
    this->matSmooth_LtL = this->matSmooth_LtL.transpose()*this->matSmooth_LtL;
}

void emiInv::genThicknessMatrix_2d(){
    this->matThick_DtD = Eigen::MatrixXd::Zero(this->zLen, this->zLen);
    // this->matThick_DtD.resize(this->zLen, this->zLen);
    // assign data
    for(size_t idrow=0; idrow<this->zLen;++idrow){
        this->matThick_DtD(idrow,idrow) = this->dzChi[idrow];
    }
    //L**2=> LTL
    this->matThick_D = this->matThick_DtD;
    this->matThick_DtD = this->matThick_DtD.transpose()*this->matThick_DtD;
}

void emiInv::setLambda(double lambdax, double lambday, double lambdaz,double lambdam){
    this->lambdax = lambdax;
    this->lambday = lambday;
    this->lambdaz = lambdaz;
    this->lambdam = lambdam;
}

void emiInv::getGmatH(size_t idkRow, size_t idkCol, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN){
    size_t shiftLayer = this->rowNum* this->colNum;
    size_t shiftChannel = this->zLen*this->rowNum* this->colNum;
    for(size_t idC=0; idC<GmatRowN; ++idC){
        for(size_t idz=0; idz<GmatColN; ++idz){
            *(Gmat+idC*GmatColN+ idz) = *(this->sensMatH_F + idC*shiftChannel+idz*shiftLayer+ idkRow*this->colNum+idkCol);
        }//endfor
    }//endfor
}//endfunc getGmatH
void emiInv::getGmatE(size_t idkRow, size_t idkCol, COMPLEX128_t* Gmat, size_t GmatRowN, size_t GmatColN){
    size_t shiftLayer = this->rowNum* this->colNum;
    size_t shiftChannel = this->zLen*this->rowNum* this->colNum;
    for(size_t idC=0; idC<GmatRowN; ++idC){
        for(size_t idz=0; idz<GmatColN; ++idz){
            *(Gmat+idC*GmatColN+ idz) = *(this->sensMatE_F + idC*shiftChannel+idz*shiftLayer+ idkRow*this->colNum+idkCol);
        }//endfor
    }//endfor
}//endfunc getGmatE

void emiInv::inversionKxyIP(size_t idkRow, size_t idkCol){
    //gen Gmat for G~(kx,ky)
    COMPLEX128_t* Gmat = new COMPLEX128_t[this->sHeightLen*this->zLen]();//channelN*layerN
    this->getGmatH(idkRow, idkCol, Gmat, this->sHeightLen, this->zLen);
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> GkxyMat(Gmat,this->sHeightLen, this->zLen);// trans to eigen3
    /*定义单位矩阵 matrix I */
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> Imat = Eigen::MatrixXd::Identity(this->zLen,this->zLen);
    /* evaluate Smat= WtW*/
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> Smat =this->lambdax*this->lambdax*this->diracVecExtend_Xfreq[idkCol]*this->diracVecExtend_Xfreq[idkCol]*this->matThick_DtD \
    +this->lambday*this->lambday*this->diracVecExtend_Yfreq[idkRow]*this->diracVecExtend_Yfreq[idkRow]*this->matThick_DtD \
    +this->lambdaz*this->lambdaz*this->matThick_D.transpose()*this->matSmooth_LtL*this->matThick_D \
    +this->lambdam*this->lambdam*this->matThick_DtD*Imat;

    /* evaluate updata Chi*/
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> invertMat;
    
    // invertMat = (GkxyMat.transpose()*GkxyMat+Smat).ldlt().solve(Imat);
    invertMat = (GkxyMat.transpose()*GkxyMat+Smat).inverse();

    // std::cout<<invertMat*GkxyMat.transpose()<<std::endl;
    // std::cout<<(GkxyMat.transpose()*GkxyMat+Smat).determinant()<<std::endl;
    // std::cout<<Smat<<std::endl;
    COMPLEX128_t* obsKxKy = new COMPLEX128_t[this->sHeightLen]();
    for(size_t idE=0;idE<this->sHeightLen;++idE){
        obsKxKy[idE] = obsDataIP_F[idE*(this->rowNum*this->colNum)+idkRow*this->colNum+idkCol];
    }

    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> obsKxKyMat(obsKxKy,this->sHeightLen, 1);// trans to eigen3

    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> updataChi_freq_kxy = invertMat*GkxyMat.transpose()*obsKxKyMat;
    // Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> updataChi_freq_kxy = (GkxyMat.transpose()*GkxyMat+Smat).bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(GkxyMat.transpose()*obsKxKyMat);
    //update chi in freq
    for(size_t idz=0;idz<this->zLen;++idz){
        *(this->modInvChi_F+idz*this->rowNum*this->colNum+idkRow*this->colNum+idkCol)=updataChi_freq_kxy(idz);
    }
}
void emiInv::inversionKxyOP(size_t idkRow, size_t idkCol){
    //gen Gmat for G~(kx,ky)
    COMPLEX128_t* Gmat = new COMPLEX128_t[this->sHeightLen*this->zLen]();//channelN*layerN
    this->getGmatE(idkRow, idkCol, Gmat, this->sHeightLen, this->zLen);
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> GkxyMat(Gmat,this->sHeightLen, this->zLen);// trans to eigen3

    /* evaluate Smat= WtW*/
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> Imat = Eigen::MatrixXd::Identity(this->zLen,this->zLen);
    
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> Smat =this->lambdax*this->lambdax*this->diracVecExtend_Xfreq[idkCol]*this->diracVecExtend_Xfreq[idkCol]*this->matThick_DtD \
    +this->lambday*this->lambday*this->diracVecExtend_Yfreq[idkRow]*this->diracVecExtend_Yfreq[idkRow]*this->matThick_DtD \
    +this->lambdaz*this->lambdaz*this->matThick_D.transpose()*this->matSmooth_LtL*this->matThick_D\
    +this->lambdam*this->lambdam*this->matThick_DtD*Imat;
    /* evaluate updata Chi*/
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> invertMat;
    // invertMat = (GkxyMat.transpose()*GkxyMat+Smat).ldlt().solve(Imat);
    invertMat = (GkxyMat.transpose()*GkxyMat+Smat).inverse();
    // std::cout<<invertMat*GkxyMat.transpose()<<std::endl;
    // std::cout<<(GkxyMat.transpose()*GkxyMat+Smat).determinant()<<std::endl;
    // std::cout<<Smat<<std::endl;
    COMPLEX128_t* obsKxKy = new COMPLEX128_t[this->sHeightLen]();
    for(size_t idE=0;idE<this->sHeightLen;++idE){
        obsKxKy[idE] = obsDataOP_F[idE*(this->rowNum*this->colNum)+idkRow*this->colNum+idkCol];
    }

    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> obsKxKyMat(obsKxKy,this->sHeightLen, 1);// trans to eigen3

    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> updataSigma_freq_kxy = invertMat*GkxyMat.transpose()*obsKxKyMat;
        
    //update chi in freq
    for(size_t idz=0;idz<this->zLen;++idz){
        *(this->modInvSigma_F+idz*this->rowNum*this->colNum+idkRow*this->colNum+idkCol)=updataSigma_freq_kxy(idz);
    }
}

void emiInv::invertionIP(){
    this->genDiracDeltaFunMatrix_1d();
    this->genSmoothMatrix_2d();
    this->genThicknessMatrix_2d();

    //invert in freq domain
    for(size_t idrow=0; idrow<this->rowNum; ++idrow){
        for(size_t idcol=0; idcol<this->colNum; ++idcol){
            this->inversionKxyIP(idrow,idcol);
        }//endfor
    }//endfor
    //backward
    fftw_execute(this->planBackwardChi);
    //div the size of matrix;
    for(size_t idz =0; idz<this->zLen;++idz){
        for(size_t idy=0; idy<this->yLen;++idy){//并不需要对全部的数据rowNumRevised处理
            for(size_t idx=0;idx<this->xLen; ++idx){
                this->modInvChi[idz*(this->colNum*this->rowNum)+idy*this->colNum+idx]/=this->div_Value;
                this->modInvChiToal[idz*(this->yLen*this->xLen)+idy*this->xLen+idx]= this->modInvChi[idz*(this->colNum*this->rowNum)+idy*this->colNum+idx];
            }//endfor
        }//endfor
    }//endfor

}//endFunc InvertionIP
void emiInv::invertionOP(){
    this->genDiracDeltaFunMatrix_1d();
    this->genSmoothMatrix_2d();
    this->genThicknessMatrix_2d();
    /*invert in freq domain*/
    for(size_t idrow=0; idrow<this->rowNum; ++idrow){
        for(size_t idcol=0; idcol<this->colNum; ++idcol){
            this->inversionKxyOP(idrow,idcol);
        }//endfor
    }//endfor
    /*backward*/
    fftw_execute(this->planBackwardSigma);
    /*div the size of matrix;*/
    for(size_t idz =0; idz<this->zLen;++idz){
        for(size_t idy=0; idy<this->yLen;++idy){//并不需要对全部的数据rowNumRevised处理
            for(size_t idx=0;idx<this->xLen; ++idx){
                this->modInvSigma[idz*(this->colNum*this->rowNum)+idy*this->colNum+idx]/=this->div_Value;
                this->modInvSigmaToal[idz*(this->yLen*this->xLen)+idy*this->xLen+idx]= this->modInvSigma[idz*(this->colNum*this->rowNum)+idy*this->colNum+idx];
            }//endfor
        }//endfor
    }//endfor

}//endFunc InvertionOP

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
    delete modelChi;
}//endFunc
COMPLEX128_t emiInv::getSensElemE(double x, double y, double z, size_t channel){
    //调用半空间公式
    size_t idz = coordIndex(z, this->zgridArr_Plus1, (this->zLen+1));
    double dxdydz = this->dxChi*this->dyChi*this->dzChi[idz];
    double sourceHeight = this->sHeight[channel];
    double omega =this->sourceFreq*2.0*M_PI;
    double Mu0 = 4*M_PI*1e-7;
    COMPLEX128_t Et[3];
    COMPLEX128_t Er[3];

    double xx = x+0.0*this->receShift_x[channel];
    double yy = y+0.0*this->receShift_y[channel];
    double zz = z;
    double sigma0= 0.01;
    EVMDhalfSpace(xx,  yy, zz, Et, this->filt, this->sourceFreq, this->sourceI, this->sourceS, sigma0, sourceHeight);


    xx = x-1.0*this->receShift_x[channel];
    yy = y-1.0*this->receShift_y[channel];
    zz = z;
    switch (this->configration[channel])
    {
    case linearInv::HCP :
        EVMDhalfSpace(xx,  yy, zz, Er, this->filt, this->sourceFreq, this->sourceI, this->sourceS, sigma0, sourceHeight);
        break;
    case linearInv::PERPX:
        EHMDhalfSpace(xx,  yy, zz, Er, this->filt, this->sourceFreq, this->sourceI, this->sourceS, sigma0, sourceHeight);
        break;
    default: //same with linearInv::HCP
        break;
    }
    double offset = sqrt(pow(this->receShift_x[channel],2.0)+pow(this->receShift_y[channel],2.0));
    COMPLEX128_t magMom = this->sourceI*this->sourceS;
    COMPLEX128_t C_sigma = -16.0*M_PI*offset/(omega*Mu0*Mu0*magMom*magMom);
    COMPLEX128_t C_Hs = 1.0/(1.0i*omega*Mu0*magMom);
    // return (dxdydz*(Et[0]*Er[0]+Et[1]*Er[1]+Et[2]*Er[2])*C_Hs).imag();//sens to Field Hs
    return (dxdydz*(Et[0]*Er[0]+Et[1]*Er[1]+Et[2]*Er[2])).real(); //sens to OP data
}
COMPLEX128_t emiInv::getSensElemE_2(double x, double y, double z, size_t channel){
    //全空间公式，k=0
    size_t idz = coordIndex(z, this->zgridArr_Plus1, (this->zLen+1));
    double dxdydz = this->dxChi*this->dyChi*this->dzChi[idz];
    double sourceHeight = this->sHeight[channel];
    double omega =this->sourceFreq*2.0*M_PI;
    double Mu0 = 4*M_PI*1e-7;

    double rela_x = x+0.5*this->receShift_x[channel];
    double rela_y = y+0.5*this->receShift_y[channel];
    double rela_z = z-sourceHeight;
    double r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-15){
        r = 1e-15;
    }
    
    COMPLEX128_t Et[3];
    COMPLEX128_t Er[3];

    double magMom =1.0;
    Et[0] = 1.0I*omega*Mu0*magMom*rela_y/(4.0*M_PI*pow(r,3.0));
    Et[1] = 1.0I*omega*Mu0*magMom*rela_x/(4.0*M_PI*pow(r,3.0));
    Et[2] = 0.0;

    magMom = this->sourceI*this->sourceS;;//这个i到底是电流还是虚数单位,应该是电流
    rela_x = x-0.5*this->receShift_x[channel];
    rela_y = y-0.5*this->receShift_y[channel];
    r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-15){
        r = 1e-15;
    }
    switch (this->configration[channel])
    {
    case linearInv::HCP :
        Er[0] = 1.0I*omega*Mu0*magMom*rela_y/(4.0*M_PI*pow(r,3.0));
        Er[1] = 1.0I*omega*Mu0*magMom*rela_x/(4.0*M_PI*pow(r,3.0));
        Er[2] = 0.0;
        break;
    case linearInv::PERPX :
        Er[0] = 0.0;
        Er[1] = 1.0I*omega*Mu0*magMom*rela_z/(4.0*M_PI*pow(r,3.0));
        Er[2] = 1.0I*omega*Mu0*magMom*rela_y/(4.0*M_PI*pow(r,3.0));
        break;
    default: //same with linearInv::HCP
        break;
    }
    return (dxdydz*(Et[0]*Er[0]+Et[1]*Er[1]+Et[2]*Er[2])).real();
}
COMPLEX128_t emiInv::getSensElemE_3(double x, double y, double z, size_t channel){
    //全空间公式k!=0
    size_t idz = coordIndex(z, this->zgridArr_Plus1, (this->zLen+1));
    double dxdydz = this->dxChi*this->dyChi*this->dzChi[idz];
    double sourceHeight = this->sHeight[channel];
    double omega =this->sourceFreq*2.0*M_PI;
    double Mu0 = 4*M_PI*1e-7;
    double mu= Mu0*1.0;
    double sigma0=0.01;
    double M_epsilon0 = 8.854187816292039e-12;
    COMPLEX128_t k = sqrt(-1i*omega*mu*sigma0*mu -omega*omega *mu *M_epsilon0);
    double rela_x = x+0.5*this->receShift_x[channel];
    double rela_y = y+0.5*this->receShift_y[channel];
    double rela_z = z-sourceHeight;
    double r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-15){
        r = 1e-15;
    }
    COMPLEX128_t Et[3];
    COMPLEX128_t Er[3];
    double magMom =1.0;
    COMPLEX128_t para_expikrE = ( 1i*omega*mu*magMom/(4.0*M_PI*r*r))*( 1i*k*r+1.0)*exp(-1i*k*r);
    Et[0] = para_expikrE*rela_y/r;
    Et[1] = -para_expikrE*rela_x/r;
    Et[2] = 0.0;

    magMom = this->sourceI*this->sourceS;//这个i到底是电流还是虚数单位,应该是电流
    rela_x = x-0.5*this->receShift_x[channel];
    rela_y = y-0.5*this->receShift_y[channel];
    r = sqrt(rela_x*rela_x +rela_y*rela_y+rela_z*rela_z);
    if (r<1e-15){
        r = 1e-15;
    }
    switch (this->configration[channel])
    {
    case linearInv::HCP :
        para_expikrE = ( 1i*omega*mu*magMom/(4.0*M_PI*r*r))*( 1i*k*r+1.0)*exp(-1i*k*r);
        Er[0] = para_expikrE*rela_y/r;
        Er[1] = -para_expikrE*rela_x/r;
        Er[2] = 0.0;
        break;
    case linearInv::PERPX :
        para_expikrE = (1i*omega*mu*magMom/(4.0*M_PI*r*r)) *(1i*k*r+1.0)*exp(-1i*k*r);
        Er[0] = 0.0;
        Er[1] =  para_expikrE*rela_z/r;
        Er[2] = -para_expikrE*rela_y/r;
        break;
    default: //same with linearInv::HCP
        break;
    }
    return (dxdydz*(Et[0]*Er[0]+Et[1]*Er[1]+Et[2]*Er[2])).real();
}

}//end namespace
