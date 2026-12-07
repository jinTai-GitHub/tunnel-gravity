import sys,os
sys.path.append(".")
import time
import numpy as np
import myColor
from turtle import color
sys.path.append("/home/jintai/proj/linearInv/module")
import module.moduleTunnel.lineEMI as homoEMI

def runData():
    saveDataName ='outData/data_noise.npz'
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    csvTrueMod = 'outData/trueMod3d.csv'
    csvTrueMod = os.path.split(os.path.realpath(__file__))[0]+'/'+csvTrueMod
    csvInvMod = 'outData/invMod3d.csv'
    csvInvMod = os.path.split(os.path.realpath(__file__))[0]+'/'+csvInvMod

    # runFigFile = 'exp31_plotDataVer1_IPC.py'
    # runFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+runFigFile
    print("start calculation...")

    #网格参数
    xSize = 151 #xSize 个单元
    ySize = 60 #ySize 个单元
    zSize = 60 #xSize 个单元
    # 间隔 0.1m
    xCoord = np.linspace(-15, 15, xSize) # 
    yCoord = np.linspace(-15, 15, (ySize+1))
    zCoord = np.linspace(-10, 20, (zSize+1))

    zCoord2 = np.logspace(np.log10(10),np.log10(15),11)
    zCoord1 = np.linspace(0, 10, 41)
    zCoord = np.concatenate((-1*zCoord2[1:][::-1]+10, zCoord1, zCoord2[1:]))

    yCoord1 = np.linspace(-5, 5, 41)
    yCoord2 = np.logspace(np.log10(5),np.log10(10),11)
    yCoord = np.concatenate((-1*yCoord2[1:][::-1], yCoord1, yCoord2[1:]))
    print(np.size(yCoord))
    print(np.size(zCoord))


    #调节测线装置配置
    #装置参数
    lineNum = 40# 20 上下, 20左右
    lineGroupNum= 4
    channelSize = 4
    configration = np.zeros((lineNum, channelSize), dtype= np.uint64)
    configration[0:int(lineNum/2), [1,3]]=1 # 前半为水平 13 PREPx
    configration[int(lineNum/2):lineNum, [0,2]]=2 #后半为垂直 02 HCP
    configration[int(lineNum/2):lineNum, [1,3]]=3 #后半为垂直 13 PREPx
    configration = configration.flatten()

    offsetX =np.zeros((lineNum, channelSize), dtype= np.double)
    for idx in range(lineNum):
        offsetX[idx,:] = np.array([1., 1.1, 2., 2.1],dtype=np.double)
    offsetX=offsetX.flatten()
    offsetY = np.zeros(np.shape(offsetX))
    offsetZ = np.zeros(np.shape(offsetX))


    #装置的源位置，y,z
    #测线参数
    sLocx = np.zeros((lineNum*channelSize, xSize), dtype=np.double)
    for idC in range(lineNum*channelSize):
        sLocx[idC,:] = xCoord.copy()
    tunnelSizeY = 4
    tunnelSizeZ = 4
    sourceHeight = 0.2
    ptYRange = 0.5*tunnelSizeY-sourceHeight
    ptZRange = 0.5*tunnelSizeZ-sourceHeight
    #为每条测线channelSize个通道设置y位置
    sLocy  = np.zeros((lineNum, channelSize),dtype=np.double)
    for idL in range(int(lineNum/lineGroupNum)):
        for idhL in range(int(lineGroupNum/2)):
            sLocy[idL+idhL*int(lineNum/lineGroupNum),:] = np.linspace(-ptYRange, ptYRange,int(lineNum/lineGroupNum))[idL]
            sLocy[idL+(int(lineGroupNum/2)+idhL)*int(lineNum/lineGroupNum),:] = np.linspace(-ptYRange, ptYRange,int(lineGroupNum/2))[idhL]
    sLocy = sLocy.flatten()
    print(sLocy[::4])
    #为每条测线channelSize个通道设置z位置
    sLocz  = np.zeros((lineNum, channelSize),dtype=np.double)
    for idL in range(int(lineNum/lineGroupNum)):
        for idhL in range(int(lineGroupNum/2)):
            sLocz[idL+idhL*int(lineNum/lineGroupNum),:] = np.linspace(5-ptZRange, 5+ptZRange,int(lineGroupNum/2))[idhL]
            sLocz[idL+(int(lineGroupNum/2)+idhL)*int(lineNum/lineGroupNum),:] = np.linspace(5-ptZRange, 5+ptZRange,int(lineNum/lineGroupNum))[idL]
    sLocz = sLocz.flatten()
    print(sLocz[::4])

    ##############################################################
    #异常体位置
    chiTrue = np.zeros((zSize,ySize,xSize),dtype= np.complex128)+0.1
    cuList=[]
    # 右边的
    cube1 = [27, 33, 42, 48, 60, 70]
    cuList.append(cube1)
    cube2 = [27, 33, 42, 48, 80, 90]
    cuList.append(cube2)
    # 上边的
    cube3 = [12, 18, 27, 33, 60, 70]
    cuList.append(cube3)
    cube4 = [12, 18, 27, 33, 80, 90]
    cuList.append(cube4)
    #角落的
    cube5 = [12, 18, 42, 48, 60, 70]
    cuList.append(cube5)
    cube6 = [12, 18, 42, 48, 80, 90]
    cuList.append(cube6)
    anomalousValue = [0.15, 0.05,
                    0.05, 0.15,
                    0.15, 0.05,]
    colorValue = [myColor.colorGroup1[0].hex, myColor.colorGroup1[-1].hex,
                    myColor.colorGroup1[0].hex, myColor.colorGroup1[-1].hex,
                    myColor.colorGroup1[-1].hex, myColor.colorGroup1[0].hex,]
    for id in range(4):
        chiTrue[cuList[id][0]:cuList[id][1],
                cuList[id][2]:cuList[id][3],
                cuList[id][4]:cuList[id][5]] = anomalousValue[id]
        print(f'obj: Z:{zCoord[cuList[id][0]], zCoord[cuList[id][1]]},Y:{yCoord[cuList[id][2]],yCoord[cuList[id][3]]},X:{xCoord[cuList[id][4]],xCoord[cuList[id][5]]}')

    ##############################################################
    #生成系统并赋予初始的磁化率
    sysEMI = homoEMI.cyEMI(xCoord,yCoord,zCoord,
                        offsetX = offsetX,offsetY = offsetY,offsetZ=offsetZ,
                        configration =configration,
                        sourceI = 1.0,
                        sourceArea =1.0,
                        sourceFreq =9000,
                        airSigma = 1e-8)
    sysEMI.setChiTotal(chiTrue)
    sysEMI.setSourceLoc(sLocx,sLocy,sLocz)
    sysEMI.setZeroZone(-0.5*tunnelSizeY, 0.5*tunnelSizeY, 5-0.5*tunnelSizeZ, 5+0.5*tunnelSizeZ)
    bgEMI = homoEMI.cyEMI(xCoord,yCoord,zCoord,
                        offsetX = offsetX,offsetY = offsetY,offsetZ=offsetZ,
                        configration =configration,
                        sourceI = 1.0,
                        sourceArea =1.0,
                        sourceFreq =9000,
                        airSigma = 1e-8)
    bgEMI.setChiTotal(chiTrue*0+0.1)
    bgEMI.setSourceLoc(sLocx,sLocy,sLocz)
    bgEMI.setZeroZone(-0.5*tunnelSizeY, 0.5*tunnelSizeY, 5-0.5*tunnelSizeZ, 5+0.5*tunnelSizeZ)

    noiseEMI = homoEMI.cyEMI(xCoord,yCoord,zCoord,
                        offsetX = offsetX,offsetY = offsetY,offsetZ=offsetZ,
                        configration =configration,
                        sourceI = 1.0,
                        sourceArea =1.0,
                        sourceFreq =9000,
                        airSigma = 1e-8)
    # for idx in range(len(noiseChi)):
    import random
    random.seed(123)
    np.random.seed(123)
    noiseChi = np.random.normal(size=np.shape(chiTrue), loc=0., scale=0.05*1e-3).astype(np.complex128)
    noiseEMI.setChiTotal(noiseChi)
    noiseEMI.setSourceLoc(sLocx,sLocy,sLocz)
    noiseEMI.setZeroZone(-0.5*tunnelSizeY, 0.5*tunnelSizeY, 5-0.5*tunnelSizeZ, 5+0.5*tunnelSizeZ)

    ##############################################################
    #正演，获得正演数据
    sysEMI.runPredIP()
    bgEMI.runPredIP()
    noiseEMI.runPredIP()
    outIP = np.real(sysEMI.getPreDataIP())
    ##############################################################
    #反演的部分，设置数据
    obsData = sysEMI.getPreDataIP()
    bgData = bgEMI.getPreDataIP()
    noiseIP = noiseEMI.getPreDataIP()
    subData = obsData-bgData
    # noise = 1e-6*(np.random.random(np.shape(obsData))*40.0-20.0)
    IPdata = subData+noiseIP

    OPdata = subData*0.0
    sysEMI.setObsData(IPdata, OPdata)
    # sysEMI.setLambda(2.5, 2.5, 2.5, 0.5)
    sysEMI.setLambda(2, 2, 2, 0.5)
    ##############################################################
    #反演的部分，设置数据
    # t1 = time.time()
    # maxFreqNum = 151
    # sysEMI.invertionIP(0, maxFreqNum)
    # invModel = sysEMI.getInvModChi()
    # t2=time.time()
    # print('反演耗时: %.4f s' % ((t2-t1)))
    # predEMI = homoEMI.cyEMI(xCoord,yCoord,zCoord,
    #                     offsetX = offsetX,offsetY = offsetY,offsetZ=offsetZ,
    #                     configration =configration,
    #                     sourceI = 1.0,
    #                     sourceArea =1.0,
    #                     sourceFreq =9000,
    #                     airSigma = 1e-8)
    # predEMI.setChiTotal(invModel)
    # predEMI.setSourceLoc(sLocx,sLocy,sLocz)
    # predEMI.setZeroZone(-0.5*tunnelSizeY, 0.5*tunnelSizeY, 5-0.5*tunnelSizeZ, 5+0.5*tunnelSizeZ)
    # predEMI.runPredIP()
    # predIP = np.real(predEMI.getPreDataIP())
    predIP=np.zeros(np.shape(obsData))
    invModel = np.zeros(np.shape(chiTrue))
    ##############################################################
    np.savez(saveDataName, 
            xCoord=xCoord,yCoord=yCoord,zCoord=zCoord,
            xSize =xSize, ySize=ySize, zSize=zSize,
            saveBgIP=bgData,
            saveIP=obsData,
            noiseIP=noiseIP,
            noiseChi = noiseChi,
            predIP = predIP,
            saveChiTrue=chiTrue,
            invMod = invModel,
            allow_pickle=True)
    # np.savetxt(csvInvMod, np.real(sysEMI.getInvModChi()).reshape((xSize*(ySize)*(zSize),-1)), delimiter = ',')
    # np.savetxt(csvTrueMod, np.real(chiTrue).reshape((xSize*(ySize)*(zSize),-1)), delimiter = ',')
    # ##############################################################
    # #
    # os.system('python '+ os.path.split(os.path.realpath(__file__))[0]+'/expOut_InvSlices.py')
    # os.system('python '+ os.path.split(os.path.realpath(__file__))[0]+'/expOut_IPslices.py')

def plotData():
    import sys, os
    sys.path.append(".") 
    import time
    import numpy as np
    import myColor
    from tkinter import Scale
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    import matplotlib
    plt.rc('font', family='Times New Roman')

    saveDataName ='outData/data_noise.npz'
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    saveFigFile = 'outData/IPslices_revised.png'
    saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+saveFigFile
    # saveInvSlices = 'outData/dataInv.png'
    # saveInvSlices = os.path.split(os.path.realpath(__file__))[0]+'/'+saveInvSlices

    file = np.load(saveDataName, allow_pickle=True)

    sysData = file['saveIP']
    bgData = file['saveBgIP']
    trueChi = file['saveChiTrue']-0.1
    invChi = file['invMod']
    predData = file['predIP']
    noiseIP=file['noiseIP'],
    lineNum = 40
    sideLNum =int(lineNum/4)
    plotDataList=[]
    #trueData
    print(f"{np.shape(sysData)},{np.shape(bgData)}, {np.shape(noiseIP)} ")
    forData = sysData-bgData+noiseIP[0]
    for idx in range(4):
        tempData = forData[idx::4,:]*1e6
        # print(np.shape(tempData))
        addData = np.zeros(np.shape(tempData))
        addData[0:sideLNum,:]=np.real(tempData[0:sideLNum,:])
        addData[sideLNum:sideLNum*2,:]=np.real(tempData[sideLNum*3:sideLNum*4,:])
        addData[sideLNum*2:sideLNum*3,:]= np.real(tempData[sideLNum*2-1:sideLNum-1:-1,:])
        addData[sideLNum*3:sideLNum*4,:]= np.real(tempData[sideLNum*3-1:sideLNum*2-1:-1,:])
        plotDataList.append(addData.T)
        print(np.max(addData.T))
    #predData
    for idx in range(4):
        tempData = predData[idx::4,:]*1e6
        # print(np.shape(tempData))
        addData = np.zeros(np.shape(tempData))
        addData[0:sideLNum,:]=np.real(tempData[0:sideLNum,:])
        addData[sideLNum:sideLNum*2,:]=np.real(tempData[sideLNum*3:sideLNum*4,:])
        addData[sideLNum*2:sideLNum*3,:]= np.real(tempData[sideLNum*2-1:sideLNum-1:-1,:])
        addData[sideLNum*3:sideLNum*4,:]= np.real(tempData[sideLNum*3-1:sideLNum*2-1:-1,:])
        plotDataList.append(addData.T)
    ########################################################
    from turtle import color
    import module.moduleTunnel.lineEMI as homoEMI
    #网格参数
    xSize = 151 #xSize 个单元
    ySize = 60 #ySize 个单元
    zSize = 60 #xSize 个单元
    # 间隔 0.1m
    xCoord = np.linspace(-15, 15, xSize) # 
    yCoord = np.linspace(-15, 15, (ySize+1))
    zCoord = np.linspace(-10, 20, (zSize+1))

    zCoord2 = np.logspace(np.log10(10),np.log10(15),11)
    zCoord1 = np.linspace(0, 10, 41)
    zCoord = np.concatenate((-1*zCoord2[1:][::-1]+10, zCoord1, zCoord2[1:]))

    yCoord1 = np.linspace(-5, 5, 41)
    yCoord2 = np.logspace(np.log10(5),np.log10(10),11)
    yCoord = np.concatenate((-1*yCoord2[1:][::-1], yCoord1, yCoord2[1:]))
    ########################################################

    import matplotlib.pyplot as plt
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    import matplotlib as mpl
    from matplotlib.colors import Normalize
    ########################################################
    ###plot
    ########################################################
    levelsN= 100
    lNumber = np.arange(lineNum)
    lPlotGrid, xPlotGrid= np.meshgrid(lNumber, xCoord)
    # norm = matplotlib.colors.Normalize(vmin=-3000, vmax=3000)
    levels =20
    boxPara={'facecolor': '#000000', #填充色
                'edgecolor':'b',#外框色
                'alpha': 0, #框透明度
                'pad': 2,#本文与框周围距离 
                }

    fig = plt.figure(figsize=(13,6),dpi=600)
    gridShape = (8, 16)
    subFigLocList = []
    subFigSpanList = []
    FigName = ['(a) HCP1.0','(b) PERPx1.1','(c) HCP2.0','(d) PERPx2.1',
            '(e) HCP1.0','(f) PERPx1.1','(g) HCP2.0', '(h) PERPx2.1']
    titles=['Observed IP','Observed IP','Observed IP','Observed IP',
            'Reconstruced IP','Reconstruced IP','Reconstruced IP','Reconstruced IP']
    FigSubNameLoc = (-14, 34.5)
    for idRow in range(2):
        for idCol in range(4):
            subFigLocList.append((idRow*4, idCol*4))
            subFigSpanList.append([3,3])
    #===========================================
    #figure 0
    #===========================================
    idFig=0
    ax1 = plt.subplot2grid(shape=gridShape, loc= subFigLocList[idFig], 
                            rowspan=subFigSpanList[idFig][0], 
                            colspan=subFigSpanList[idFig][1], )
    vals = plotDataList[idFig]
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    acf1 = ax1.contourf(xPlotGrid,lPlotGrid, vals, levels=levelsN,cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title('          IP(ppm)',fontdict={'fontsize': 10})
    ax1.annotate(FigName[idFig], FigSubNameLoc, color='k',size=14,)
    ax1.set_ylabel("lineNumber", labelpad = -1.,size=12,)
    ax1.set_xlabel("X(m)", labelpad = -1.,size=12,)
    ax1.set_title(titles[idFig])
    #===========================================
    #figure 1
    #===========================================
    idFig+=1
    ax1 = plt.subplot2grid(shape=gridShape, loc= subFigLocList[idFig], 
                            rowspan=subFigSpanList[idFig][0], 
                            colspan=subFigSpanList[idFig][1], )
    vals = plotDataList[idFig]
    acf1 = ax1.contourf(xPlotGrid,lPlotGrid, vals, levels=levelsN,cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title('          IP(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel("lineNumber", labelpad = -1.,size=12,)
    ax1.set_xlabel("X(m)", labelpad = -1.,size=12,)
    ax1.set_title(titles[idFig])
    ax1.annotate(FigName[idFig], FigSubNameLoc, color='k',size=14,)#===========================================
    #figure 2
    #===========================================
    idFig+=1
    ax1 = plt.subplot2grid(shape=gridShape, loc= subFigLocList[idFig], 
                            rowspan=subFigSpanList[idFig][0], 
                            colspan=subFigSpanList[idFig][1], )
    vals = plotDataList[idFig]
    acf1 = ax1.contourf(xPlotGrid,lPlotGrid, vals, levels=levelsN, cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title('          IP(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel("lineNumber", labelpad = -1.,size=12,)
    ax1.set_xlabel("X(m)", labelpad = -1.,size=12,)
    ax1.set_title(titles[idFig])
    ax1.annotate(FigName[idFig], FigSubNameLoc, color='k',size=14,)#===========================================
    #figure 3
    #===========================================
    idFig+=1
    ax1 = plt.subplot2grid(shape=gridShape, loc= subFigLocList[idFig], 
                            rowspan=subFigSpanList[idFig][0], 
                            colspan=subFigSpanList[idFig][1], )
    vals = plotDataList[idFig]
    acf1 = ax1.contourf(xPlotGrid,lPlotGrid, vals, levels=levelsN,cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title('          IP(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel("lineNumber", labelpad = -1.,size=12,)
    ax1.set_xlabel("X(m)", labelpad = -1.,size=12,)
    ax1.set_title(titles[idFig])
    ax1.annotate(FigName[idFig], FigSubNameLoc, color='k',size=14,)#===========================================
    #figure 4
    #===========================================
    idFig+=1
    ax1 = plt.subplot2grid(shape=gridShape, loc= subFigLocList[idFig], 
                            rowspan=subFigSpanList[idFig][0], 
                            colspan=subFigSpanList[idFig][1], )
    vals = plotDataList[idFig]
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    acf1 = ax1.contourf(xPlotGrid,lPlotGrid, vals, levels=levelsN,cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title('          IP(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel("lineNumber", labelpad = -1.,size=12,)
    ax1.set_xlabel("X(m)", labelpad = -1.,size=12,)
    ax1.set_title(titles[idFig])
    ax1.annotate(FigName[idFig], FigSubNameLoc, color='k',size=14,)#===========================================
    #figure 5
    #===========================================
    idFig+=1
    ax1 = plt.subplot2grid(shape=gridShape, loc= subFigLocList[idFig], 
                            rowspan=subFigSpanList[idFig][0], 
                            colspan=subFigSpanList[idFig][1], )
    vals = plotDataList[idFig]
    acf1 = ax1.contourf(xPlotGrid,lPlotGrid, vals, levels=levelsN,cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title('          IP(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel("lineNumber", labelpad = -1.,size=12,)
    ax1.set_xlabel("X(m)", labelpad = -1.,size=12,)
    ax1.set_title(titles[idFig])
    ax1.annotate(FigName[idFig], FigSubNameLoc, color='k',size=14,)#===========================================
    #figure 6
    #===========================================
    idFig+=1
    ax1 = plt.subplot2grid(shape=gridShape, loc= subFigLocList[idFig], 
                            rowspan=subFigSpanList[idFig][0], 
                            colspan=subFigSpanList[idFig][1], )
    vals = plotDataList[idFig]
    acf1 = ax1.contourf(xPlotGrid,lPlotGrid, vals, levels=levelsN, cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title('          IP(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel("lineNumber", labelpad = -1.,size=12,)
    ax1.set_xlabel("X(m)", labelpad = -1.,size=12,)
    ax1.set_title(titles[idFig])
    ax1.annotate(FigName[idFig], FigSubNameLoc, color='k',size=14,)#===========================================
    #figure 7
    #===========================================
    idFig+=1
    ax1 = plt.subplot2grid(shape=gridShape, loc= subFigLocList[idFig], 
                            rowspan=subFigSpanList[idFig][0], 
                            colspan=subFigSpanList[idFig][1], )
    vals = plotDataList[idFig]
    acf1 = ax1.contourf(xPlotGrid,lPlotGrid, vals, levels=levelsN,cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title('          IP(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel("lineNumber", labelpad = -1.,size=12,)
    ax1.set_xlabel("X(m)", labelpad = -1.,size=12,)
    ax1.set_title(titles[idFig])
    ax1.annotate(FigName[idFig], FigSubNameLoc, color='k',size=14,)
    #===========================================
    plt.savefig(saveFigFile, bbox_inches = 'tight')
    plt.show()

if __name__ == '__main__':
    plotData()