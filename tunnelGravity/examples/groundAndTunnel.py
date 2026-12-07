import sys,os
import time
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
np.random.seed(123)
FILEPATH = os.path.dirname(os.path.abspath(__file__))
sys.path.append(FILEPATH+"/../")
import module.tunGrav as tunGrav
plt.rc('font', family='Times New Roman')
from testGrav import unitConvert,assignCube

configDict={
    'Grav_Uz_simple':10,
    'Ux':11,
    'Uy':12,
    'Uz':13,
    'Uxx':20,
    'Uyy':21,
    'Uzz':22,
    'Uxy':23,
    'Uxz':24,
    'Uyz':25
}

if __name__ == "__main__":
# generate grid
    xSize = 51 #xSize 个单元
    ySize = 50 #ySize 个单元
    zSize = 25 #xSize 个单元
    xCoord = np.linspace(-2500, 2500, xSize)
    yCoord = np.linspace(-2500, 2500, ySize+1)
    # zCoord = np.logspace(np.log10(1), np.log10(2501), zSize+1)-1
    zCoord = np.linspace(0,2500, zSize+1)
    xSizeExpand = xSize*2-1
    xCoordExpand = np.linspace(-5000, 5000, xSizeExpand)
# generate cube && model
    cube1Range = [300, 800, -1500-250, -1500+250, -250, 250]
    cube2Range = [700, 1200, 1500-500, 1500+500,-500, 500]

    gravMod = np.zeros((zSize,ySize,xSize), dtype=np.complex128)
    assignCube(gravMod, cube1Range, zCoord, yCoord, xCoord, 1e3)
    assignCube(gravMod, cube2Range, zCoord, yCoord, xCoord, 1e3)

    gravModExpand = np.zeros((zSize,ySize,xSizeExpand), dtype=np.complex128)
    assignCube(gravModExpand, cube1Range, zCoord, yCoord, xCoordExpand, 1e3)
    assignCube(gravModExpand, cube2Range, zCoord, yCoord, xCoordExpand, 1e3)

## generate data
    groundLineNum = ySize
    tunnelLineNum = 20
    lineNum = groundLineNum + tunnelLineNum
    #每个通道应该有一个config, 一个sLocy,sLocz, 一个sLocx的数组 sLocx===xCoord
    #每个通道应该有一个 offsetX, offsetY, offsetZ, 描述测点偏离中心点的位置
    configNum = lineNum #每个测线一个通道
    configuration = np.zeros(lineNum,dtype=np.uint64)
    sLocy = np.zeros(lineNum,dtype=np.float64)
    sLocz = np.zeros(lineNum,dtype=np.float64)
    sLocx = np.zeros((lineNum, xSizeExpand),dtype=np.float64)
    offsetX = np.zeros(lineNum,dtype=np.float64)
    offsetY = np.zeros(lineNum,dtype=np.float64)
    offsetZ = np.zeros(lineNum,dtype=np.float64)
    #地表面测线信息
    for idy in range(groundLineNum):
        configuration[idy] = configDict['Uz']
        sLocy[idy] = 0.5* yCoord[idy]+ 0.5*yCoord[idy+1]
        sLocz[idy] = 0.0
        sLocx[idy] = xCoordExpand.copy()
        offsetY[idy] = 0.0
        offsetZ[idy] = 0.0
        offsetX[idy] = 0.0
    #隧道测线信息
    tunnelYCoord = np.linspace(-2000, 2000, tunnelLineNum)+5*np.pi
    tunnelZCoord = 1000- 0*np.exp(-tunnelYCoord*tunnelYCoord)
    for idy in range(groundLineNum, lineNum):
        configuration[idy] = configDict['Uz']
        sLocy[idy] = tunnelYCoord[idy-groundLineNum]
        sLocz[idy] = tunnelZCoord[idy-groundLineNum]
        sLocx[idy] = xCoordExpand.copy()
        offsetY[idy] = 0.0
        offsetZ[idy] = 0.0
        offsetX[idy] = 0.0

# generate disWeight
    if True:
        disWeight = np.zeros((ySize, zSize),dtype=np.float64)
        alphaWeight = np.zeros((ySize, zSize),dtype=np.float64)
        DepthWeight = np.zeros((ySize, zSize),dtype=np.float64)
        disVec = np.zeros(lineNum, dtype=np.float64)
        DepthVec = np.zeros(lineNum, dtype=np.float64)
        beta=1.0
        zMax = zCoord[-1]
        rMax = 0.5*np.sqrt((yCoord[-1]-yCoord[0])**2 + (zMax+1e-3)**2)
        for idy in range(ySize):
            ylocCell = 0.5*yCoord[idy]+0.5*yCoord[idy+1]
            for idz in range(zSize):
                zlocCell = 0.5*zCoord[idz]+0.5*zCoord[idz+1]
                for idc in range(lineNum):
                    r = 100+ np.sqrt((sLocy[idc]-ylocCell)**2 + (sLocz[idc]-zlocCell)**2)
                    disVec[idc] = 1/r**3 
                    DepthVec[idc] = np.power(r, 3)
                disWeight[idy, idz] = np.power(np.sum(disVec), beta)
                DepthWeight[idy, idz] = np.power(np.sum(DepthVec), beta)
                alphaWeight[idy, idz] = np.power(zlocCell/(zMax+1e-3), 3)
        lambdaW = np.linalg.norm(disWeight, 'fro')/np.linalg.norm(DepthWeight, 'fro')
        # alphaWeight =0
        disWeight = disWeight*(1-alphaWeight) + lambdaW*DepthWeight*alphaWeight
        plt.figure()
        figMore, axMore = plt.subplots(1, 1, figsize=(3, 3), num='grav gz field', sharex=False, sharey=False, constrained_layout=True)
        figMore.set_dpi(300)
        figMore.subplots_adjust(right=0.9)
        coutourLevel=100
        cmap = cm.get_cmap('RdBu_r',coutourLevel)
        newCmap = cmap(np.linspace(0,1,256))#色标分片
        cmap = mcolors.ListedColormap(newCmap[5:250])#截取(去掉太红太蓝的)
        plotDisWX = 0.5*yCoord[1:]+0.5*yCoord[0:-1]
        plotDisWZ = 0.5*zCoord[1:]+0.5*zCoord[0:-1]
        im = axMore.contourf(plotDisWX, plotDisWZ, np.log10(disWeight).T, coutourLevel,cmap=cmap)
        axMore.set_xlabel('y(m)')
        axMore.set_ylabel('z(m)')
        axMore.invert_yaxis()
        axMore.set_title('disWeight')
        cbar_ax = figMore.add_axes([0.91, 0.15, 0.02, 0.7])
        figMore.colorbar(im, cax=cbar_ax)
        figMore.savefig(os.path.join(FILEPATH, 'outData', 'disWeight.png'), bbox_inches='tight', dpi=300)
        plt.close()
    # exit()
    #generate EMI system
    sysEMI = tunGrav.cyEMI(xCoordExpand,
                        yCoord,
                        zCoord,
                        offsetX = offsetX.flatten(),
                        offsetY = offsetY.flatten(),
                        offsetZ = offsetZ.flatten(),
                        configration =configuration.flatten(),
                        sourceI = 1.0,
                        sourceArea =1.0,
                        sourceFreq =9000,
                        airSigma = 1e-8)
    sysEMI.setChiTotal(gravModExpand)
    sysEMI.setSourceLoc(sLocx, sLocy, sLocz)
    #设置一个不生效的零区
    sysEMI.setZeroZone(yCoord[-1] +10000, yCoord[-1] +20000, xCoord[-1] +10000, xCoord[-1] +20000)
    sysEMI.runPredIP()
    outGrav = np.real(sysEMI.getPreDataIP())
    #生成高斯噪声 3%
    noise = np.random.normal(0, 0.0001, outGrav.shape)
    outGrav = outGrav + outGrav*noise

    #groundData && tunnelData
    groundData = outGrav[0:groundLineNum, :]
    tunnelData = outGrav[groundLineNum:lineNum, :]
    print(f"shape of groundData: {groundData.shape}")
    print(f"shape of tunnelData: {tunnelData.shape}")

# inversion 
    OPdata = outGrav*0.0
    sysEMI.setObsData(outGrav.astype(np.complex128), OPdata.astype(np.complex128))
    sysEMI.setLambda(1e-3, 1e-3, 1e-3, 1e-3)# 完全反演出来；
    # sysEMI.setLambda(2e-14, 2e-14, 2e-14, 0.5e-14)# 完全反演出来；
    # sysEMI.setLambda(2e-22, 2e-22, 2e-22, 0.5e-22)# 完全反演出来；
    # sysEMI.setLambda(2e-12, 2e-12, 2e-12, 0.5e-14)# 完全反演出来；
    # sysEMI.setLambda(2e-12, 2e-12, 2e-12, 0.5e-9)
    maxFreqNum = xCoordExpand.size
    t1=time.time()
    sysEMI.invertionIP(0, maxFreqNum)
    invModel = sysEMI.getInvModChi()
    t2=time.time()
    print('反演耗时: %.4f s' % ((t2-t1)))
    predEMI = tunGrav.cyEMI(xCoordExpand,
                        yCoord,
                        zCoord,
                        offsetX = offsetX.flatten(),
                        offsetY = offsetY.flatten(),
                        offsetZ = offsetZ.flatten(),
                        configration =configuration.flatten(),
                        sourceI = 1.0,
                        sourceArea =1.0,
                        sourceFreq =9000,
                        airSigma = 1e-8)
    predEMI.setChiTotal(invModel)
    predEMI.setSourceLoc(sLocx, sLocy, sLocz)
    predEMI.runPredIP()
    predGrav = np.real(predEMI.getPreDataIP())
    groundDataPred = predGrav[0:groundLineNum, :]
    tunnelDataPred = predGrav[groundLineNum:lineNum, :]

    #plot ourGrav 2d 
    # 创建一个新绘图
    plt.figure()
    fig, ((ax2, ax1), (ax4, ax3)) = plt.subplots(2, 2, figsize=(8, 8), num='grav gz field', sharex=False, sharey=False, constrained_layout=True)
    fig.set_dpi(300)
    fig.subplots_adjust(right=0.9)
    #设置子图之间的间距
    fig.subplots_adjust(wspace=0.3, hspace=0.3)
    skipLen=1
    coutourLevel=100
    cmap = cm.get_cmap('RdBu_r',coutourLevel)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[5:250])#截取(去掉太红太蓝的)

    plotx = xCoordExpand
    ploty = 0.5*yCoord[1:]+0.5*yCoord[:-1]
    valAx1 = unitConvert(groundData, 'std', 'mGal')
    # ax1.contourf(plotx, ploty, plotVal, coutourLevel,cmap=cmap)
    acf_clb = ax1.contourf(ploty, plotx, valAx1.T, coutourLevel,cmap=cmap)
    ax1.set_xlim([ploty[0],ploty[-1]])
    ax1.set_ylim([xCoord[0],xCoord[-1]])
    ax1.set_xlabel('Y(m)')
    ax1.set_ylabel('X(m)')
    ax1.set_title('ground obsData')
    position = fig.add_axes([0.92, 0.55, 0.015, .27 ]) #位置[x, y, Dx,Dy]
    formatter = mpl.ticker.StrMethodFormatter('{x:.1f}')
    cb = fig.colorbar(acf_clb, cax=position,format=formatter, orientation='vertical',)
    cb.ax.tick_params(labelsize=12)  #设置色标刻度字体大小。
    cb.set_label(r'Uz (mGal)',
                fontdict={'family' : 'Times New Roman',
                        'color'  : 'black',
                        'weight' : 'normal',
                        'size'   : 14,}) #设置colorbar的标签字体及其大小
    valAx2 = unitConvert(tunnelData, 'std', 'mGal')
    for idL in range(groundLineNum, lineNum):
        ax2.plot(plotx, valAx2[idL-groundLineNum,:], label=f'y={sLocy[idL]:.0f} m')
    ax2.set_xlim([xCoord[0],xCoord[-1]])
    ax2.set_title('Tunnel obsData (Z= 1000 m)')
    ax2.set_xlabel('X(m)')
    ax2.set_ylabel('Uz (mGal)')
    ax2.legend(frameon=False,fontsize=8)




    plotx = xCoordExpand
    ploty = 0.5*yCoord[1:]+0.5*yCoord[:-1]
    valAx1 = unitConvert(groundDataPred, 'std', 'mGal')
    acf_clb = ax3.contourf(ploty, plotx, valAx1.T, coutourLevel,cmap=cmap)
    ax3.set_xlim([ploty[0],ploty[-1]])
    ax3.set_ylim([xCoord[0],xCoord[-1]])
    ax3.set_xlabel('Y(m)')
    ax3.set_ylabel('X(m)')
    ax3.set_title('ground predData')
    position = fig.add_axes([0.92, 0.15, 0.015, .27 ]) #位置[x, y, Dx,Dy]
    formatter = mpl.ticker.StrMethodFormatter('{x:.1f}')
    cb = fig.colorbar(acf_clb, cax=position,format=formatter, orientation='vertical',)
    cb.ax.tick_params(labelsize=12)  #设置色标刻度字体大小。
    cb.set_label(r'Uz (mGal)',
                fontdict={'family' : 'Times New Roman',
                        'color'  : 'black',
                        'weight' : 'normal',
                        'size'   : 14,}) #设置colorbar的标签字体及其大小
    valAx2 = unitConvert(tunnelDataPred, 'std', 'mGal')
    for idL in range(groundLineNum, lineNum):
        ax4.plot(plotx, valAx2[idL-groundLineNum,:], label=f'y={sLocy[idL]:.0f} m')
    ax4.set_xlim([xCoord[0],xCoord[-1]])
    ax4.set_title('Tunnel predData (Z= 1000 m)')
    ax4.set_xlabel('X(m)')
    ax4.set_ylabel('Uz (mGal)')
    ax4.legend(frameon=False,fontsize=8)

    fig.savefig(os.path.join(FILEPATH, 'outData','groundAndTunnel_ObsData.png'), bbox_inches='tight', dpi=300)

    import pyvista as pv
    spacing = (xCoordExpand[1]-xCoordExpand[0], yCoord[1]-yCoord[0], zCoord[1]-zCoord[0])
    dimensions=(invModel.shape[0]+1, invModel.shape[1]+1, invModel.shape[2]+1)
    print(f"spacing:{spacing}")
    print(f"dimensions:{dimensions}")
    print(f"trueMod Shape:{gravModExpand.shape}")
    print(f"invModel Shape:{invModel.shape}")
    grid = pv.ImageData(dimensions=dimensions,
                        spacing=spacing,
                        origin=(xCoordExpand[0], 
                                yCoord[0]+0.5*(yCoord[1]-yCoord[0]),
                                zCoord[0]+0.5*(zCoord[1]-zCoord[0]))
                        )
    grid['gravModExpand_real'] = np.real(gravModExpand).flatten(order='F')
    grid['inversionModel_real'] =  np.real(invModel).flatten(order='F')
    # grid['gravModExpand_imag'] = np.imag(gravModExpand).flatten(order='F')
    # grid['inversionModel_imag'] =  np.imag(invModel).flatten(order='F')
    grid.save(os.path.join(FILEPATH, 'outData', 'groundAndTunnel.vtk'))
    plt.close()