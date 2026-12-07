# -*- coding: utf-8 -*-
# 实验5 仅仅使用地表数据+井数据
import mkl
mkl.get_max_threads()
import sys,os
import time
import pickle
import pyvista as pv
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
from experiments00_func import *

if __name__ == "__main__":
    outDataPrefix = "EXP05_"
    isPlotDisWeight = True
    isOnlyPlotFigure = False
    isSTRUCTURED_GRID = True #结构化网格
    saveDataFile = os.path.join(FILEPATH, 'outData', outDataPrefix+"plotData.pkl")
    saveVtkFile  = os.path.join(FILEPATH, 'outData', outDataPrefix+'ground.vtk')
    saveObsFigureFile = os.path.join(FILEPATH, 'outData', outDataPrefix+'obsData.png')
    saveErrorFile = os.path.join(FILEPATH, 'outData', outDataPrefix+'obsError.png')
    saveDisWeightFile = os.path.join(FILEPATH, 'outData', outDataPrefix+'disWeight.png')
    saveInvModFigure = os.path.join(FILEPATH, 'outData', outDataPrefix+'invMod.png')
    saveModFigure = os.path.join(FILEPATH, 'outData', outDataPrefix+'trueMod.png')
# generate grid
    xSize = 51 #xSize 个单元
    xCoord = np.linspace(-2500, 2500, xSize)
    if isSTRUCTURED_GRID:
        ySize = 50 #ySize 个单元
        zSize = 25 #xSize 个单元
        yCoord = np.linspace(-2500, 2500, ySize+1)
        zCoord = np.linspace(0,2500, zSize+1)
    else:# unstructured grid y and z
        yCoord_01 = np.linspace(-2500, -2000, 2+1)
        yCoord_02 = np.linspace(-2000, -1000, 20+1)
        yCoord_03 = np.linspace(-1000, 1000, 10+1)
        yCoord_04 = np.linspace(1000, 2000, 20+1)
        yCoord_05 = np.linspace(2000, 2500, 2+1)
        yCoord = np.concatenate((yCoord_01, yCoord_02[1:], yCoord_03[1:], yCoord_04[1:], yCoord_05[1:]))
        ySize = len(yCoord)-1
        # zCoord = np.logspace(np.log(10), np.log(2510), 25+1)-10
        # zSize = len(zCoord)-1
        zCoord_01 = np.linspace(0, 500, 10+1)
        zCoord_02 = np.linspace(500, 1500, 10+1)
        zCoord_03 = np.linspace(1500, 2500, 5+1)
        zCoord = np.concatenate((zCoord_01, zCoord_02[1:], zCoord_03[1:]))
        zSize = len(zCoord)-1
    # zCoord = np.logspace(np.log10(1), np.log10(2501), zSize+1)-1
    
    xSizeExpand = xSize*2-1
    xCoordExpand = np.linspace(-5000, 5000, xSizeExpand)
# generate cube && model
    cube1Range = np.array([200, 700, -300, 300, -300, 300]) # Zmin,Zmax, Ymin,Ymax, Xmin,Xmax
    cube2Range = np.array([1300, 1800, -300, 300, -300, 300])
    #eval From cube Range
    plotXIds = np.array([2, 3, 3,2,2])
    plotYIds = np.array([0,0,1,1,0])
    plotXList = [cube1Range[plotXIds], cube2Range[plotXIds]]
    plotYList = [cube1Range[plotYIds], cube2Range[plotYIds]]

    gravMod = np.zeros((zSize,ySize,xSize), dtype=np.complex128)
    assignCube(gravMod, cube1Range, zCoord, yCoord, xCoord, 1e3)
    assignCube(gravMod, cube2Range, zCoord, yCoord, xCoord, -1e3)

    gravModExpand = np.zeros((zSize,ySize,xSizeExpand), dtype=np.complex128)
    assignCube(gravModExpand, cube1Range, zCoord, yCoord, xCoordExpand, 1e3)
    assignCube(gravModExpand, cube2Range, zCoord, yCoord, xCoordExpand, -1e3)


## generate data
    groundLineNum = ySize
    tunnelLineNumBase = 6
    tunnelLineNum = 6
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
    groundYCoord = np.linspace(-2500, 2500, groundLineNum)+0.1*np.pi
    for idy in range(groundLineNum):
        configuration[idy] = configDict['Uz']
        sLocy[idy] = groundYCoord[idy]
        sLocz[idy] = 0.0
        sLocx[idy] = xCoordExpand.copy()
        offsetY[idy] = 0.0
        offsetZ[idy] = 0.0
        offsetX[idy] = 0.0
    #隧道测线信息
    # tunnelYCoord = np.linspace(500, 2000, 5)+1e-3
    # tunnelZCoord = np.linspace(500, 2500, 5)+1e-3
    # tunnelYCoord = np.concatenate([tunnelYCoord[::-1]*-1,tunnelYCoord ])
    # tunnelZCoord = np.concatenate([tunnelZCoord, tunnelZCoord[::-1]])
    # tunnelYCoord = np.array([-800, 800, ])+1e-3
    # tunnelZCoord = np.array([1000, 1000, ])+1e-3
    tunnelYCoord = np.linspace(-1000, 1000, tunnelLineNum)+1e-3
    tunnelZCoord = 0*np.linspace(-2000, 2000, tunnelLineNum)+1e-3+1000
    for idy in range(groundLineNum, lineNum):
        configuration[idy] = configDict['Uz']
        sLocy[idy] = tunnelYCoord[(idy-groundLineNum)% tunnelLineNumBase]
        sLocz[idy] = tunnelZCoord[(idy-groundLineNum)% tunnelLineNumBase]
        sLocx[idy] = xCoordExpand.copy()
        offsetY[idy] = 0.0
        offsetZ[idy] = 0.0
        offsetX[idy] = 0.0
    print(f"tunnelYCoord = {tunnelYCoord}")
    print(f"sLocy = {sLocy}")
    print(f"sLocz = {sLocz}")

# generate disWeight
    if isPlotDisWeight:
        plotDisWeight(yCoord, zCoord, sLocy, sLocz,  saveDisWeightFile)

    if isOnlyPlotFigure:
        print(f"load data from {saveDataFile}")
        xCoordExpand, yCoord, zCoord, sLocx, sLocy, sLocz, configuration,offsetX,offsetY,offsetZ, groundData, tunnelData, groundDataPred, tunnelDataPred, gravModExpand,invModel = pickle.load(open(saveDataFile, 'rb'))
        loadData = pickle.load(open(saveDataFile, 'rb'))
        plotx = xCoordExpand
        ploty = 0.5*yCoord[1:]+0.5*yCoord[:-1]
        plotz = 0.5*zCoord[1:]+0.5*zCoord[:-1]
        valAx1 = unitConvert(groundData, 'std', 'mGal').T
        valAx2 = unitConvert(groundDataPred, 'std', 'mGal').T
        plotObsData(plotx, ploty, valAx1,valAx2, saveObsFigureFile)
        plotRelError(plotx, ploty, valAx1, valAx2, saveErrorFile)
        saveVTKFile(xCoordExpand, yCoord, zCoord, gravModExpand, invModel, saveVtkFile)
        plotInvModSlice(yCoord, zCoord, plotXList, plotYList, 1e-3*np.real(invModel[:,:, int(xSizeExpand/2)]), saveInvModFigure)
        print(f"this call only plot figure, now finished and would exit...")
        exit()
    else:
        print(f"this call would generate obsdata and recostructed data and save to {saveDataFile}")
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
    noise = np.abs(0.03*outGrav)
    noiseData = np.random.normal(0, noise, outGrav.shape)
    outGrav = outGrav + noiseData

    #groundData && tunnelData
    groundData = outGrav[0:groundLineNum, :]
    tunnelData = outGrav[groundLineNum:lineNum, :]
    print(f"shape of groundData: {groundData.shape}")
    print(f"shape of tunnelData: {tunnelData.shape}")

# inversion 
    OPdata = outGrav*0.0
    sysEMI.setObsData(outGrav.astype(np.complex128), OPdata.astype(np.complex128))
    # sysEMI.setLambda(1e-8, 1e-8, 1e-8, 1e-8)# 完全反演出来；
    # sysEMI.setLambda(5e3, 5e3, 5e3, 0.0)# 完全反演出来；
    sysEMI.setLambda(5e2, 5e-1, 5e-1, 5e2)# 完全反演出来；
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

    #save data
    pickle.dump([xCoordExpand, yCoord, zCoord, sLocx, sLocy, sLocz, configuration,offsetX,offsetY,offsetZ, groundData, tunnelData, groundDataPred, tunnelDataPred, gravModExpand,invModel], open(saveDataFile, 'wb'))
    print(f"save data to {saveDataFile}")
    plotx = xCoordExpand
    ploty = groundYCoord
    valAx1 = unitConvert(groundData, 'std', 'mGal').T
    valAx2 = unitConvert(groundDataPred, 'std', 'mGal').T
    plotObsData(plotx, ploty, valAx1,valAx2, saveObsFigureFile)
    plotRelError(plotx, ploty, valAx1, valAx2, saveErrorFile)
    
    #save vtk file
    saveVTKFile(xCoordExpand, yCoord, zCoord, gravModExpand, invModel, saveVtkFile)

    #plot invMod
    ploty = 0.5*yCoord[1:]+0.5*yCoord[:-1]
    plotz = 0.5*zCoord[1:]+0.5*zCoord[:-1]
    plotInvModSlice(yCoord, zCoord, plotXList, plotYList, 1e-3*np.real(invModel[:,:, int(xSizeExpand/2)]), saveInvModFigure)