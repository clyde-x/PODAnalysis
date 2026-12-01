# -*- coding: utf-8 -*-
# FAST              : Flexible And Swift Toolkit for GNSS Data
# multipath         : Calculate multipath of GNSS observation data
# Author            : Chang Chuntao chuntaochang@whu.edu.cn
# Copyright(C)      : The GNSS Center, Wuhan University
# Creation Date     : 2023.10.16
# Latest Version    : 2023.10.16


from .gnssParameter import getBandFreq, CLIGHT, obsFreq
import numpy as np

from ..timebase import TICKS

def multipath(obsHead, obsData, sat_epochs, steps, arc_breaks):
    """Run the FAST calculation on selected observation epochs."""
    obsType = obsHead['OBS TYPES']
    bandChoose = {}
    for gSys in obsType:
        if gSys not in bandChoose:
            bandChoose[gSys] = {}
        for band in obsType[gSys]:
            if 'C' == band[0] or 'P' == band[0]:
                if band[1] not in bandChoose[gSys]:
                    bandChoose[gSys][band[1]] = []
                bandChoose[gSys][band[1]].append(band)
    mpBandChoose = {}

    satList = obsHead['prn']


    for gSys in obsType:
        if len(bandChoose[gSys]) < 2 or gSys not in obsFreq:
            continue
        if gSys not in mpBandChoose :
            mpBandChoose[gSys] = {}
        for band in obsType[gSys]:
            if 'C' == band[0] or 'P' == band[0]:
                if band in bandChoose[gSys][list(bandChoose[gSys])[0]]:
                    band2 = bandChoose[gSys][list(bandChoose[gSys])[1]][0]
                else:
                    band2 = bandChoose[gSys][list(bandChoose[gSys])[0]][0]
                
                bandL = 'L' + band[1:]
                band2L = 'L' + band2[1:]
                if bandL not in obsType[gSys] or band2 not in obsType[gSys] or band2L not in obsType[gSys]:
                    continue

                band1freq = getBandFreq(gSys, band)
                if band1freq is None:
                    continue
                band1freq = band1freq* 1.e6
                band2freq = getBandFreq(gSys, band2)
                if band2freq is None:
                    continue
                band2freq = band2freq* 1.e6
                mpBandChoose[gSys][band] = {}
                mpBandChoose[gSys][band]['band1C'] = band
                mpBandChoose[gSys][band]['band2C'] = band2
                mpBandChoose[gSys][band]['band1L'] = bandL
                mpBandChoose[gSys][band]['band2L'] = band2L
                band1lamda = CLIGHT / band1freq
                mpBandChoose[gSys][band]['band1freq'] = band1freq
                mpBandChoose[gSys][band]['band1lambda'] = band1lamda

                band2lamda = CLIGHT / band2freq
                mpBandChoose[gSys][band]['band2freq'] = band2freq
                mpBandChoose[gSys][band]['band2lambda'] = band2lamda
                
                mpBandChoose[gSys][band]['COEFL1'] = -(band1freq * band1freq + band2freq*band2freq)/(band1freq*band1freq - band2freq*band2freq)
                mpBandChoose[gSys][band]['COEFL2'] = 2*band2freq*band2freq/(band1freq*band1freq - band2freq*band2freq)

                
                # mpBandChoose[gSys][band]['COEFL1'] = band1freq * band1freq / (band1freq * band1freq - band2freq * band2freq)
                # mpBandChoose[gSys][band]['COEFL2'] = band2freq * band2freq / (band1freq * band1freq - band2freq * band2freq)

                lamdaW = CLIGHT / (band1freq - band2freq)
                mpBandChoose[gSys][band]['lamdaW'] = lamdaW

    mpData = {}

    prnIndex = 0
    for prn in satList:
        gSys = prn[0]
        if gSys not in obsFreq:
            continue
        if gSys not in mpBandChoose:
            continue


        for band in mpBandChoose[gSys]:
            bandEpochList = []
            mpList = []
            band1L = mpBandChoose[gSys][band]['band1L']
            band2L = mpBandChoose[gSys][band]['band2L']
            band1C = mpBandChoose[gSys][band]['band1C']
            band2C = mpBandChoose[gSys][band]['band2C']
            freq1 = mpBandChoose[gSys][band]['band1freq']
            freq2 = mpBandChoose[gSys][band]['band2freq']
            lamda1 = mpBandChoose[gSys][band]['band1lambda']
            lamda2 = mpBandChoose[gSys][band]['band2lambda']
            lamdaW = mpBandChoose[gSys][band]['lamdaW']
            COEFL1 = mpBandChoose[gSys][band]['COEFL1']
            COEFL2 = mpBandChoose[gSys][band]['COEFL2']
            for epoch in sat_epochs[prn]:

                if gSys not in mpBandChoose:
                    continue

                L1 = obsData[epoch][prn].get(band1L)
                L2 = obsData[epoch][prn].get(band2L)
                P1 = obsData[epoch][prn].get(band1C)
                P2 = obsData[epoch][prn].get(band2C)
                if L1 is None or L2 is None or P1 is None or P2 is None:
                    continue
                # if abs(P2 - P1) > 100: 
                #     continue
                
                N_MW = L1 - L2 - (freq1 * P1 + freq2 * P2) / (freq1 + freq2) / lamdaW
                L_GF = lamda1 * L1 - lamda2 * L2
                P_GF = P2 - P1
                nowMP = P1 + COEFL1 * CLIGHT / freq1 * L1 + COEFL2 * CLIGHT/freq2 * L2
                # nowMP = (P1*COEFL1 - P2*COEFL2) - (L1*COEFL1*lamda1 - L2*COEFL2*lamda2)
                        
                MW_CLIP = False
                GF_CLIP = False
                if bandEpochList == []:
                    bandEpochList = [epoch]
                    N_MW_list = [[N_MW]]
                    MEAN_MW_list = [[N_MW]]
                    SIGMA_list = [[0.3]]
                    L_GF_list = [[L_GF]]
                    P_GF_list = [[P_GF]]
                    slipList = [0]
                    mpList = [[nowMP]]
                    continue
                if epoch in arc_breaks or abs((epoch - bandEpochList[-1]) / TICKS - steps[epoch]) > 0.0001:
                    bandEpochList.append(epoch)
                    N_MW_list.append([N_MW])
                    MEAN_MW_list.append([N_MW])
                    SIGMA_list = [[0.3]]
                    L_GF_list.append([L_GF])
                    P_GF_list.append([P_GF])
                    slipList.append(0)
                    meanMP_N = sum(mpList[-1]) / len(mpList[-1])
                    mpList[-1] = [element - meanMP_N for element in mpList[-1]]
                    mpList.append([nowMP])
                    continue

                if len(N_MW_list[-1]) < 2 :
                    SIGMA_I_BACK = 0.15
                else:
                    SIGMA_I_BACK = SIGMA_list[-1][-1]

                N_MW_MEAN_BACK = MEAN_MW_list[-1][-1]
                N_MW_MEAN = N_MW_MEAN_BACK + (N_MW - N_MW_MEAN_BACK)/(len(MEAN_MW_list[-1]) + 1)
                SIGMA2 = SIGMA_I_BACK * SIGMA_I_BACK + ((N_MW - N_MW_MEAN_BACK) ** 2 - SIGMA_I_BACK*SIGMA_I_BACK) / (len(MEAN_MW_list[-1]) + 1)
                SIGMA = np.sqrt(SIGMA2)
                if abs(N_MW - N_MW_MEAN) >= 4 * SIGMA_I_BACK:
                    MW_CLIP = True

                # GF-CHECK
                if not MW_CLIP and len(L_GF_list[-1]) > 1:
                    if abs(L_GF - L_GF_list[-1][-1]) > 0.15:
                        GF_CLIP = True

                if MW_CLIP or GF_CLIP:
                    bandEpochList.append(epoch)
                    N_MW_list.append([N_MW])
                    MEAN_MW_list.append([N_MW])
                    SIGMA_list.append([0.15])
                    L_GF_list.append([L_GF])
                    P_GF_list.append([P_GF])
                    slipList.append(1)
                    meanMP_N = sum(mpList[-1]) / len(mpList[-1])
                    mpList[-1] = [element - meanMP_N for element in mpList[-1]]
                    mpList.append([nowMP])
                else:
                    bandEpochList.append(epoch)
                    N_MW_list[-1].append(N_MW)
                    MEAN_MW_list[-1].append(N_MW_MEAN)
                    L_GF_list[-1].append(L_GF)
                    SIGMA_list[-1].append(SIGMA)
                    P_GF_list[-1].append(P_GF)
                    slipList.append(0)
                    mpList[-1].append(nowMP)
            if mpList != []:
                meanMP_N = sum(mpList[-1]) / len(mpList[-1])
                mpList[-1] = [element - meanMP_N for element in mpList[-1]]
            if gSys not in mpData:
                mpData[gSys] = {}
            if prn not in mpData[gSys]:
                mpData[gSys][prn] = {}
            mpData[gSys][prn][band] = {}
            mpData[gSys][prn][band]['epoch'] = bandEpochList
            mpData[gSys][prn][band]['mp'] = [item for sublist in mpList for item in sublist]
        prnIndex += 1

    return mpData
