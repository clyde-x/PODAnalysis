# -*- coding: utf-8 -*-
# FAST              : Flexible And Swift Toolkit for GNSS Data
# noise             : Analyzes noise using the third-order time difference of the GF combination
# Author            : Chang Chuntao chuntaochang@whu.edu.cn
# Copyright(C)      : The GNSS Center, Wuhan University
# Creation Date     : 2023.10.16
# Latest Version    : 2023.10.16


from .gnssParameter import getBandFreq, CLIGHT, obsFreq
import numpy as np

from ..timebase import TICKS

def culHighOrderDiff(epochOrderData):
    diffCount = len(epochOrderData)
    backDiff = epochOrderData
    while diffCount > 1:
        updateDiff = []
        for diffIndex in range(len(backDiff) - 1, 0, -1):
            updateDiff.append(backDiff[diffIndex] - backDiff[diffIndex-1])
        backDiff = updateDiff[::-1]
        diffCount += -1
    return backDiff[0]

def phaseNoise(obsHead, obsData, sat_epochs, steps, arc_breaks):
    """Evaluate third differences of each unique GF carrier pair, divided by sqrt(40)."""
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
    iodBandChoose = {}

    satList = obsHead['prn']


    for gSys in obsType:
        if len(bandChoose[gSys]) < 2 or gSys not in obsFreq:
            continue
        if gSys not in iodBandChoose :
            iodBandChoose[gSys] = {}
        used_pairs = set()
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

                pair = tuple(sorted((bandL, band2L)))
                if pair in used_pairs:
                    continue
                if bandL != pair[0]:
                    band, band2 = band2, band
                    bandL, band2L = band2L, bandL
                combination = "-".join(pair)

                band1freq = getBandFreq(gSys, band)
                band2freq = getBandFreq(gSys, band2)
                if band1freq is None or band2freq is None:
                    continue

                used_pairs.add(pair)
                band1freq = band1freq * 1.e6
                band1lamda = CLIGHT / band1freq

                band2freq = band2freq * 1.e6
                band2lamda = CLIGHT / band2freq

                iodBandChoose[gSys][combination] = {}
                iodBandChoose[gSys][combination]['band1freq'] = band1freq
                iodBandChoose[gSys][combination]['band1lambda'] = band1lamda
                iodBandChoose[gSys][combination]['band2freq'] = band2freq
                iodBandChoose[gSys][combination]['band2lambda'] = band2lamda
                iodBandChoose[gSys][combination]['band1C'] = band
                iodBandChoose[gSys][combination]['band2C'] = band2
                iodBandChoose[gSys][combination]['band1L'] = bandL
                iodBandChoose[gSys][combination]['band2L'] = band2L
                
                iodBandChoose[gSys][combination]['COEFL1'] = -(band1freq * band1freq + band2freq*band2freq)/(band1freq*band1freq - band2freq*band2freq)
                iodBandChoose[gSys][combination]['COEFL2'] = 2*band2freq*band2freq/(band1freq*band1freq - band2freq*band2freq)

                lamdaW = CLIGHT / (band1freq - band2freq)
                iodBandChoose[gSys][combination]['lamdaW'] = lamdaW

    phaseNoiseData = {}

    prnIndex = 0
    for prn in satList:
        gSys = prn[0]
        if gSys not in obsFreq:
            continue
        if gSys not in iodBandChoose:
            continue


        for band in iodBandChoose[gSys]:
            bandEpochList = []
            iodList = []
            epochGoodList = []
            iodGoodList = []
            band1L = iodBandChoose[gSys][band]['band1L']
            band2L = iodBandChoose[gSys][band]['band2L']
            band1C = iodBandChoose[gSys][band]['band1C']
            band2C = iodBandChoose[gSys][band]['band2C']
            freq1 = iodBandChoose[gSys][band]['band1freq']
            freq2 = iodBandChoose[gSys][band]['band2freq']
            lamda1 = iodBandChoose[gSys][band]['band1lambda']
            lamda2 = iodBandChoose[gSys][band]['band2lambda']
            lamdaW = iodBandChoose[gSys][band]['lamdaW']
            for epoch in sat_epochs[prn]:

                if gSys not in iodBandChoose:
                    continue

                L1 = obsData[epoch][prn].get(band1L)
                L2 = obsData[epoch][prn].get(band2L)
                P1 = obsData[epoch][prn].get(band1C)
                P2 = obsData[epoch][prn].get(band2C)
                if L1 is None or L2 is None or P1 is None or P2 is None:
                    continue
                
                if abs(P2 - P1) > 100: 
                    continue
                
                N_MW = L1 - L2 - (freq1 * P1 + freq2 * P2) / (freq1 + freq2) / lamdaW
                L_GF = lamda1 * L1 - lamda2 * L2
                P_GF = P2 - P1
                nowGF = L_GF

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
                    iodList = [[nowGF]]
                    continue
                if epoch in arc_breaks or abs((epoch - bandEpochList[-1]) / TICKS - steps[epoch]) > 0.0001:
                    bandEpochList.append(epoch)
                    N_MW_list.append([N_MW])
                    MEAN_MW_list.append([N_MW])
                    SIGMA_list = [[0.3]]
                    L_GF_list.append([L_GF])
                    P_GF_list.append([P_GF])
                    slipList.append(0)
                    iodList.append([nowGF])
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
                    iodList.append([nowGF])
                else:
                    bandEpochList.append(epoch)
                    N_MW_list[-1].append(N_MW)
                    MEAN_MW_list[-1].append(N_MW_MEAN)
                    L_GF_list[-1].append(L_GF)
                    SIGMA_list[-1].append(SIGMA)
                    P_GF_list[-1].append(P_GF)
                    iodList[-1].append(nowGF)
                    slipList.append(0)
                    if len(iodList[-1]) > 3:
                        epochGoodList.append(epoch)
                        nowDiff = culHighOrderDiff(iodList[-1][-4:])/np.sqrt(40)
                        iodGoodList.append(nowDiff)

            if gSys not in phaseNoiseData:
                phaseNoiseData[gSys] = {}
            if prn not in phaseNoiseData[gSys]:
                phaseNoiseData[gSys][prn] = {}
            phaseNoiseData[gSys][prn][band] = {}
            phaseNoiseData[gSys][prn][band]['epoch'] = epochGoodList
            phaseNoiseData[gSys][prn][band]['phaseNoise'] = iodGoodList
        prnIndex += 1

    return phaseNoiseData
