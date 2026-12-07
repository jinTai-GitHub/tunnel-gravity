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

#定义重力场单位转化的函数
def unitConvert(dataIn, unitIn, unitOut):
    if unitIn == "std": # 标准单位 m/s^2 
        dataSTD = dataIn
    elif unitIn == "Gal": # 高斯单位 1 Gal = 0.01 m/s^2 = 1 cm/s^2
        dataSTD = dataIn*1e-2
    elif unitIn == "mGal":
        dataSTD = dataIn*1e-5
    elif unitIn == "uGal":
        dataSTD = dataIn*1e-8
    elif unitIn == "PPM":
        dataSTD = dataIn*1e-6
    else:
        print("unitIn error")
    if unitOut == "std":
        dataOut = dataSTD
    elif unitOut == "Gal":
        dataOut = dataSTD*1e2
    elif unitOut == "mGal":
        dataOut = dataSTD*1e5
    elif unitOut == "uGal":
        dataOut = dataSTD*1e8
    elif unitOut == "PPM":
        dataOut = dataSTD*1e6
    else:
        print("unitOut error")
    return dataOut

def assignCube(gravMod, cubeRange, zCoord, yCoord, xCoord, cubeValue):
    zSt = np.where(zCoord>=cubeRange[0])[0][0]
    zEd = np.where(zCoord>=cubeRange[1])[0][0]
    ySt = np.where(yCoord>=cubeRange[2])[0][0]
    yEd = np.where(yCoord>=cubeRange[3])[0][0]
    xSt = np.where(xCoord>=cubeRange[4])[0][0]
    xEd = np.where(xCoord>=cubeRange[5])[0][0]
    gravMod[zSt:zEd,ySt:yEd,xSt:xEd] = cubeValue+0.0j
    print(f"range ZYX: {zCoord[zSt]}-{zCoord[zEd]},{yCoord[ySt]}-{yCoord[yEd]},{xCoord[xSt]}-{xCoord[xEd]}")

if __name__ == '__main__':
    print(FILEPATH)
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
    cube2Range = [700, 1200, 1500-500, 1500+500, -500, 500]

    gravMod = np.zeros((zSize,ySize,xSize), dtype=np.complex128)
    assignCube(gravMod, cube1Range, zCoord, yCoord, xCoord, 1e3)
    assignCube(gravMod, cube2Range, zCoord, yCoord, xCoord, 1e3)


    gravModExpand = np.zeros((zSize,ySize,xSizeExpand), dtype=np.complex128)
    assignCube(gravModExpand, cube1Range, zCoord, yCoord, xCoordExpand, 1e3)
    assignCube(gravModExpand, cube2Range, zCoord, yCoord, xCoordExpand, 1e3)

#generate source Infos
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
    #调节测线装置配置
    channelSize = 1
    lineNum = ySize
    configration = np.ones((lineNum, channelSize), dtype= np.uint64)
    configration[:,:] = configration*configDict['Uz']


    offsetX =np.zeros((lineNum, channelSize), dtype= np.double)
    offsetX=offsetX.flatten()
    offsetY = np.zeros(np.shape(offsetX))
    offsetZ = np.zeros(np.shape(offsetX))

    # 设置所有源的位置，lineNum个测线， channelSize个通道，xSize个单元
    sLocx = np.zeros((lineNum*channelSize, xSizeExpand), dtype=np.float64)
    for idC in range(lineNum*channelSize):
        sLocx[idC,:] = xCoordExpand.copy().astype(np.float64)
    # 每个测线的y坐标一致，z坐标一致，所以只有lineNum*channelSize
    sLocz  = np.zeros((lineNum, channelSize),dtype=np.float64)

    sLocy  = np.zeros((lineNum, channelSize),dtype=np.float64)
    # y线放在每个单元中心（可以随意放置）
    for idy in range(lineNum):
        sLocy[idy,:] = 0.5* yCoord[idy]+ 0.5*yCoord[idy+1]

    # 展平？ 应该是为了输入给cyEMI做的数据排序
    sLocy = sLocy.flatten()
    sLocz = sLocz.flatten()
    configration = configration.flatten()

    #装置的源位置
    print(f"sLocy shape: {sLocy.shape}")
    print(f"sLocz shape: {sLocz.shape}")
    print(f"sLocx shape: {sLocx.shape}")

#generate EMI system
    sysEMI = tunGrav.cyEMI(xCoordExpand, yCoord, zCoord,
                        offsetX = offsetX,
                        offsetY = offsetY,
                        offsetZ = offsetZ,
                        configration =configration,
                        sourceI = 1.0,
                        sourceArea =1.0,
                        sourceFreq =9000,
                        airSigma = 1e-8)
    
#run simulation
    sysEMI.setChiTotal(gravModExpand)
    sysEMI.setSourceLoc(sLocx,sLocy,sLocz)
    # sysEMI.setZeroZone(-0.5*tunnelSizeY, 0.5*tunnelSizeY, 5-0.5*tunnelSizeZ, 5+0.5*tunnelSizeZ)
    sysEMI.runPredIP()
    outGrav = np.real(sysEMI.getPreDataIP())
    print(f"outGrac_gz shape: {outGrav.shape}")
    print(f"outGrac_gz max: {np.max(outGrav)}")
    print(f"outGrac_gz min: {np.min(outGrav)}")
    #生成高斯噪声
    noise = np.random.normal(0, 0.03, outGrav.shape)
    outGrav = outGrav + outGrav*noise


#generate plot

#plot ourGrav 2d 
    import matplotlib.pyplot as plt
    import matplotlib as mpl
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    fig, (ax1) = plt.subplots(1, 1, figsize=(3, 3), num='grav gz field', sharex=True, sharey=False, constrained_layout=True)
    fig.set_dpi(300)
    fig.subplots_adjust(right=0.9)
    skipLen=1
    coutourLevel=100
    cmap = cm.get_cmap('RdBu_r',coutourLevel)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[5:250])#截取(去掉太红太蓝的)

    plotx = xCoordExpand
    ploty = 0.5*yCoord[1:]+0.5*yCoord[:-1]
    plotVal = unitConvert(outGrav, 'std', 'mGal')
    print(f"max plotVal: {np.max(plotVal)}")
    # ax1.contourf(plotx, ploty, plotVal, coutourLevel,cmap=cmap)
    acf_clb = ax1.contourf(ploty, plotx, plotVal.T, coutourLevel,cmap=cmap)
    ax1.set_xlim([ploty[0],ploty[-1]])
    ax1.set_ylim([-2500,2500])
    ax1.set_xlabel('Y(m)')
    ax1.set_ylabel('X(m)')

    position = fig.add_axes([0.92, 0.15, 0.015, .67 ]) #位置[x, y, Dx,Dy]
    formatter = mpl.ticker.StrMethodFormatter('{x:.1f}')
    cb = fig.colorbar(acf_clb, cax=position,format=formatter, orientation='vertical',)
    cb.ax.tick_params(labelsize=12)  #设置色标刻度字体大小。
    cb.set_label(r'gz (mGal)',
                fontdict={'family' : 'Times New Roman',
                        'color'  : 'black',
                        'weight' : 'normal',
                        'size'   : 14,}) #设置colorbar的标签字体及其大小
    # # 设置颜色条的刻度
    # cb.set_ticks([0, 1, 2, 3])
    # cb.set_ticklabels(['0', '1', '2', '3'])
    
    fig.savefig(os.path.join(FILEPATH,'outData','outGrav.png'), bbox_inches='tight', dpi=300)