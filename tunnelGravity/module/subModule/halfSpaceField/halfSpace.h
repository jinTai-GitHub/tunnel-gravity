#ifndef halfSpace_H
#define halfSpace_H
#include "/home/jintai/proj/linearInv/module/subModule/hankel/filter.h"
#include <complex.h>    /* Standard Library of Complex Numbers */
typedef std::complex<double> COMPLEX128_t;
using namespace std::complex_literals; // i 作为虚数单位

void EVMDhalfSpace(double& xx, double& yy, double& zz, COMPLEX128_t* outF, filter& filt, double& freq, double& sourceI, double& sourceS, double& sigma0, double& sourceH){
    double omega = 2.0*M_PI*freq;
    double mu0 = 4.0*M_PI*1e-7;
    double m = sourceI*sourceS;
    COMPLEX128_t k = sqrt(1.0i*omega*mu0*sigma0);
    COMPLEX128_t u1 = k;
    double x = xx-0;
    double y = yy-0;
    double rho = sqrt(x*x+y*y);
    if(rho<1e-15){
        rho=1e-15;
    }
    COMPLEX128_t sum = 0.0;
    double lambda = 0.0;
    COMPLEX128_t Fn =0.0;
    COMPLEX128_t tVMD=0.0;
    for(size_t idx =0;idx<filt.len;idx++){
        lambda = filt.base[idx]/rho;
        u1 = sqrt(lambda*lambda+1.0i*omega*mu0*sigma0);
        tVMD = 2.0*u1/(lambda+u1);
        Fn = lambda*lambda/u1 *exp(-1.0*lambda*fabs(sourceH))*exp(-1.0*u1*zz)*tVMD;
        sum+=Fn*filt.j1[idx];
    }
    sum = sum/rho;
    outF[0] = (1.0i*omega*mu0*m/4.0/M_PI) *y/rho *sum;
    outF[1] = (-1.0i*omega*mu0*m/4.0/M_PI) *x/rho *sum;
    outF[2] = 0.0;
}
void EHMDhalfSpace(double& xx, double& yy, double& zz, COMPLEX128_t* outF, filter& filt, double& freq, double& sourceI, double& sourceS, double& sigma0, double& sourceH){
    double omega = 2.0*M_PI*freq;
    double mu0 = 4.0*M_PI*1e-7;
    double m = sourceI*sourceS;
    COMPLEX128_t k =sqrt(-1.0i*omega*mu0*sigma0);
    COMPLEX128_t u1 = k;

    double x = xx-0;
    double y = yy-0;
    double rho = sqrt(x*x+y*y);
    if(rho<1e-15){
        rho=1e-15;
    }
    
    double lambda = 0.0;
    COMPLEX128_t tHMD=0.0;
    COMPLEX128_t sumx = 0.0; COMPLEX128_t sumy = 0.0;
    COMPLEX128_t expTerm =0.0;
    COMPLEX128_t outerExJ1 = (1.0i*omega*mu0*m*x*y/M_PI/pow(rho,3.0));
    COMPLEX128_t outerExJ0 = (-1.0i*omega*mu0*m*x*y/(2.0*M_PI)/pow(rho,2.0));

    COMPLEX128_t outerEyJ1 = (1.0i*omega*mu0*m/2.0/M_PI)* (1.0/rho-2.0*x*x/pow(rho,3.0));
    COMPLEX128_t outerEyJ0 = (1.0i*omega*mu0*m/2.0/M_PI)* x*x/pow(rho,2.0);

    for(size_t idx =0;idx<filt.len;idx++){
        lambda = filt.base[idx]/rho;
        u1 = sqrt(lambda*lambda+1.0i*omega*mu0*sigma0);
        tHMD = 2.0*lambda/(lambda+u1);
        expTerm = exp(-1.0*lambda*fabs(sourceH))*exp(-1.0*u1*zz);
        sumx +=outerExJ1*lambda/(lambda+u1)*expTerm*filt.j1[idx] + outerExJ0*lambda*lambda/(lambda+u1)*expTerm*filt.j0[idx];

        sumy +=outerEyJ1*lambda/(lambda+u1)*expTerm*filt.j1[idx] + outerEyJ0*lambda*lambda/(lambda+u1)*expTerm*filt.j0[idx];
    }
    outF[0] =sumx/rho;
    outF[1] =sumy/rho;
    outF[2] = 0.0;
}
void EVMDlayer(double *sourceLocPtr, size_t  sourceLocLen,double *targetLocPtr, size_t  targetLocLen, COMPLEX128_t* outF, filter& filt, double& freq, double& sourceI, double& sourceS, double* sigmaLayerd, double* layerHeight, size_t layerNum){
    double omega =2.0*M_PI*freq;
    double mu0 = 4.0*M_PI*1e-7;
    double m = sourceI*sourceS;
    double sigmaAir =1e-8;
    COMPLEX128_t z0 = 1.0I*omega*mu0;
    double sourceH = sourceLocPtr[2];
    double y = targetLocPtr[1]-sourceLocPtr[1];
    double x = targetLocPtr[0]-sourceLocPtr[0];
    double z = targetLocPtr[2];

    double rho = sqrt(x*x+y*y);
    if(rho<1e-15){
        rho=1e-15;
    }
    COMPLEX128_t sumRho =0.0;
    double lambda = 0.0;
    COMPLEX128_t unTemp1=0.0; COMPLEX128_t unTemp=0.0;COMPLEX128_t un=0.0; COMPLEX128_t u0=0.0;
    COMPLEX128_t rTE=0.0;
    for(size_t idx =0;idx<filt.len;idx++){
        lambda = filt.base[idx]/rho;
        u0 = sqrt(lambda*lambda+1.0i*omega*mu0*sigmaAir);
        unTemp1 = sqrt(lambda*lambda+1.0i*omega*mu0*sigmaLayerd[layerNum-1]);//最后一层的un^
        if(layerNum<=2){
            for(int idz = layerNum-2; idz>=0; idz--){
                un = sqrt(lambda*lambda+1.0i*omega*mu0*sigmaLayerd[idz]);//本层的un
                unTemp = un*(unTemp1+un*exp(-2.0*un*layerHeight[idz]))/(un+unTemp1*exp(-2.0*un*layerHeight[idz]));
                unTemp1= unTemp;
            }//算出u1(第一层)
        }
        rTE = (lambda-un)/(lambda+un);
        sumRho+=(exp(-1.0*u0*(z+abs(sourceH)))+ rTE*exp(u0*(z-abs(sourceH))))*lambda*lambda/u0*filt.j1[idx];
    }
    sumRho*=(-1.0*z0*m)/4.0/M_PI;
    outF[0] =-1.0*(sumRho*y/rho)/rho; //究竟是哪一个取负号？
    outF[1] =(sumRho*x/rho)/rho;
    outF[2] = 0.0;
}
void HVMDlayer(double *sourceLocPtr, size_t  sourceLocLen,double *targetLocPtr, size_t  targetLocLen, COMPLEX128_t* outF, filter& filt, double& freq, double& sourceI, double& sourceS, double* sigmaLayerd, double* layerHeight, size_t layerNum){
    double omega =2.0*M_PI*freq;
    double mu0 = 4.0*M_PI*1e-7;
    double m = sourceI*sourceS;
    double sigmaAir =1e-8;
    // COMPLEX128_t z0 = 1.0I*omega*mu0;
    
    double sourceH = sourceLocPtr[2];
    double y = targetLocPtr[1]-sourceLocPtr[1];
    double x = targetLocPtr[0]-sourceLocPtr[0];
    double z = targetLocPtr[2];

    double rho = sqrt(x*x+y*y);
    if(rho<1e-15){
        rho=1e-15;
    }
    COMPLEX128_t sumRho =0.0;COMPLEX128_t sumZ=0.0;
    double lambda = 0.0;
    COMPLEX128_t unTemp1=0.0; COMPLEX128_t unTemp=0.0;COMPLEX128_t un=0.0; COMPLEX128_t u0=0.0;
    COMPLEX128_t rTE=0.0;
    for(size_t idx =0;idx<filt.len;idx++){
        lambda = filt.base[idx]/rho;
        u0 = sqrt(lambda*lambda+1.0i*omega*mu0*sigmaAir);
        // u0=lambda;
        unTemp = sqrt(lambda*lambda+1.0i*omega*mu0*sigmaLayerd[layerNum-1]);//最后一层的un^
        unTemp1 = unTemp;
        if(layerNum<=2){
            for(int idz = layerNum-2; idz>=0; idz-=1){
                un = sqrt(lambda*lambda+1.0i*omega*mu0*sigmaLayerd[idz]);//本层的un
                unTemp = un*(unTemp1+un*exp(-2.0*un*layerHeight[idz]))/(un+unTemp1*exp(-2.0*un*layerHeight[idz]));
                unTemp1= unTemp;
            }//算出u1(第一层)
        }
        rTE = (lambda-un)/(lambda+un);
        sumRho += (exp(-1.0*u0*(z+abs(sourceH)))- rTE*exp(u0*(z-abs(sourceH))))*pow(lambda,2.0)*filt.j1[idx];
        sumZ += (exp(-1.0*u0*(z+abs(sourceH)))+ rTE*exp(u0*(z-abs(sourceH))))*pow(lambda,3.0)/u0*filt.j0[idx];
    }
    sumRho*= (m/4.0/M_PI);
    sumZ*=(m/4.0/M_PI);
    outF[0] =(sumRho*x/rho)/rho; //究竟是哪一个取负号？
    outF[1] =(sumRho*y/rho)/rho;
    outF[2] = sumZ/rho;
}
void HVMDlayerWithMu(double *sourceLocPtr, size_t  sourceLocLen,double *targetLocPtr, size_t  targetLocLen, COMPLEX128_t* outF, filter& filt, double& freq, double& sourceI, double& sourceS, double* sigmaLayerd, double* murLayerd, double* layerHeight, size_t layerNum){
    double omega =2.0*M_PI*freq;
    double mu0 = 4.0*M_PI*1e-7;
    double m = sourceI*sourceS;
    double sigmaAir =1e-8;
    // COMPLEX128_t z0 = 1.0I*omega*mu0;
    
    double sourceH = sourceLocPtr[2];
    double y = targetLocPtr[1]-sourceLocPtr[1];
    double x = targetLocPtr[0]-sourceLocPtr[0];
    double z = targetLocPtr[2];

    double rho = sqrt(x*x+y*y);
    if(rho<1e-15){
        rho=1e-15;
    }
    COMPLEX128_t sumRho =0.0;COMPLEX128_t sumZ=0.0;
    double lambda = 0.0;
    double epsilon0 = 8.8541878171*1e-12;
    COMPLEX128_t unTemp1=0.0; COMPLEX128_t unTemp=0.0;COMPLEX128_t un=0.0; COMPLEX128_t u0=0.0;
    COMPLEX128_t rTE=0.0;
    COMPLEX128_t znVar = 0.0;
    COMPLEX128_t YnVar = 0.0;COMPLEX128_t YnVarP1 = 0.0;
    COMPLEX128_t Yn = 0.0;COMPLEX128_t Y0 = 0.0;
    for(size_t idx =0;idx<filt.len;idx++){
        lambda = filt.base[idx]/rho;
        u0 = sqrt(lambda*lambda+1.0i*omega*mu0*sigmaAir-omega*omega*mu0*epsilon0);
        Y0 =u0/(1.0i*omega*mu0);
        // u0=lambda;
        un = sqrt(lambda*lambda+1.0i*omega*murLayerd[layerNum-1]*mu0*sigmaLayerd[layerNum-1]-omega*omega*epsilon0*murLayerd[layerNum-1]*mu0);//当层
        znVar = 1.0i*omega*murLayerd[layerNum-1]*mu0;
        Yn = un/znVar;
        YnVarP1 = Yn;
        if(layerNum<=2){
            for(int idz = layerNum-2; idz>=0; idz-=1){
                un = sqrt(lambda*lambda+1.0i*omega*murLayerd[idz]*mu0*sigmaLayerd[idz]-omega*omega*epsilon0*murLayerd[idz]*mu0);//本层的un
                znVar = 1.0i*omega*murLayerd[idz]*mu0;
                Yn = un/znVar;
                YnVar = Yn*(YnVarP1+Yn*exp(-2.0*un*layerHeight[idz]))/(Yn+YnVarP1*exp(-2.0*un*layerHeight[idz]));
                YnVarP1= YnVar;
            }//算出u1(第一层)
        }
        rTE = (Y0-YnVar)/(Y0+YnVar);
        sumRho += (exp(-1.0*u0*(z+abs(sourceH)))- rTE*exp(u0*(z-abs(sourceH))))*pow(lambda,2.0)*filt.j1[idx];
        sumZ += (exp(-1.0*u0*(z+abs(sourceH)))+ rTE*exp(u0*(z-abs(sourceH))))*pow(lambda,3.0)/u0*filt.j0[idx];
    }
    sumRho*= (m/4.0/M_PI);
    sumZ*=(m/4.0/M_PI);
    outF[0] =(sumRho*x/rho)/rho; //究竟是哪一个取负号？
    outF[1] =(sumRho*y/rho)/rho;
    outF[2] = sumZ/rho;
}
#endif