# -*- coding: utf-8 -*-
# FAST              : Flexible And Swift Toolkit for GNSS Data
# cycleSlip         : Calculate cycle slips ratio of GNSS observation data
# Author            : Chang Chuntao chuntaochang@whu.edu.cn
# Copyright(C)      : The GNSS Center, Wuhan University
# Creation Date     : 2023.10.16
# Latest Version    : 2023.10.16

from .gnssParameter import getBandFreq, CLIGHT, bandComb
import numpy as np

from ..timebase import TICKS

def turboedit(obsHead, obsData, sat_epochs, steps, arc_breaks, with_cause=False):
    """Run the FAST calculation on selected observation epochs.

    with_cause=True 时额外返回按系统聚合的 MW/GF 触发次数。MW 判据优先，
    GF 仅在 MW 未触发时检查，因此每个周跳只归入一种原因。
    """

    satList = obsHead['prn']

    obsType = obsHead['OBS TYPES']
    bandChoose = {}
    for gSys in obsType:
        if gSys not in bandChoose:
            bandChoose[gSys] = {}
        for band in obsType[gSys]:
            if 'L' == band[0]:
                if band[1] not in bandChoose[gSys]:
                    bandChoose[gSys][band[1]] = []
                bandC = 'C' + band[1:]
                if bandC in obsType[gSys]:
                    bandChoose[gSys][band[1]].append(band)
                elif 'P' + band[1:] in obsType[gSys]:
                    bandChoose[gSys][band[1]].append(band)
    cycleSlipBandChoose = {}
    for gSys in bandComb:
        if gSys in bandChoose:
            for comb in bandComb[gSys]:
                band1 = str(comb[0])
                band2 = str(comb[1])
                if band1 in bandChoose[gSys] and band2 in bandChoose[gSys]:
                    if len(bandChoose[gSys][band1]) == 0  or len(bandChoose[gSys][band2]) == 0:
                        continue
                    if bandChoose[gSys][band1][0] is None or bandChoose[gSys][band2][0] is None:
                        continue
                    freq1 = getBandFreq(gSys, bandChoose[gSys][band1][0])
                    freq2 = getBandFreq(gSys, bandChoose[gSys][band2][0])
                    if freq1 is None or freq2 is None:
                        continue
                    cycleSlipBandChoose[gSys] = {}
                    freq1 = freq1 * 1.e6
                    freq2 = freq2 * 1.e6
                    cycleSlipBandChoose[gSys][bandChoose[gSys][band1][0]] = {}
                    cycleSlipBandChoose[gSys][bandChoose[gSys][band2][0]] = {}
                    cycleSlipBandChoose[gSys][bandChoose[gSys][band1][0]]['freq'] = freq1
                    cycleSlipBandChoose[gSys][bandChoose[gSys][band2][0]]['freq'] = freq2
                    cycleSlipBandChoose[gSys][bandChoose[gSys][band1][0]]['lambda'] = CLIGHT / freq1
                    cycleSlipBandChoose[gSys][bandChoose[gSys][band2][0]]['lambda'] = CLIGHT / freq2
                    cycleSlipBandChoose[gSys]['lambdaW'] = CLIGHT / (freq1 - freq2)
                    break
    
    slipData = {}

    prnData = []
    prn_times = []
    prn_cause_lists = []
    prnIndex = 0
    for prn in satList:
        slipList = []
        causeList = []
        prnEpochList = []
        for epoch in sat_epochs[prn]:

            gSys = prn[0]
            if gSys not in cycleSlipBandChoose:
                continue

            band1L = list(cycleSlipBandChoose[gSys])[0]
            band2L = list(cycleSlipBandChoose[gSys])[1]
            band1C = 'C' + band1L[1:]
            band2C = 'C' + band2L[1:]
            if band1C not in obsData[epoch][prn]:
                band1C = 'P' + band1L[1:]
            if band2C not in obsData[epoch][prn]:
                band2C = 'P' + band2L[1:]
            L1 = obsData[epoch][prn].get(band1L)
            L2 = obsData[epoch][prn].get(band2L)
            P1 = obsData[epoch][prn].get(band1C)
            P2 = obsData[epoch][prn].get(band2C)
            if L1 is None or L2 is None or P1 is None or P2 is None:
                continue

            freq1 = cycleSlipBandChoose[gSys][band1L]['freq']
            freq2 = cycleSlipBandChoose[gSys][band2L]['freq']
            lambdaW = cycleSlipBandChoose[gSys]['lambdaW']
            lambda1 = cycleSlipBandChoose[gSys][band1L]['lambda']
            lambda2 = cycleSlipBandChoose[gSys][band2L]['lambda']
            N_MW = L1 - L2 - (freq1 * P1 + freq2 * P2) / (freq1 + freq2) / lambdaW
            L_GF = lambda1 * L1 - lambda2 * L2
            P_GF = P2 - P1

            MW_CLIP = False
            GF_CLIP = False
            if prnEpochList == []:
                prnEpochList = [epoch]
                prn_N_MW_list = [[N_MW]]
                prn_M_MW_list = [[N_MW]]
                SIGMA_list = [[0.3]]
                L_GF_list = [[L_GF]]
                P_GF_list = [[P_GF]]
                slipList = [0]
                causeList = [None]
                continue
            if epoch in arc_breaks or abs((epoch - prnEpochList[-1]) / TICKS - steps[epoch]) > 0.0001:
                prnEpochList.append(epoch)
                prn_N_MW_list.append([N_MW])
                prn_M_MW_list.append([N_MW])
                SIGMA_list.append([0.3])
                L_GF_list.append([L_GF])
                P_GF_list.append([P_GF])
                slipList.append(0)
                causeList.append(None)
                continue
            
            if len(prn_N_MW_list[-1]) < 2 :
                SIGMA_I_BACK = 0.15
            else:
                SIGMA_I_BACK = SIGMA_list[-1][-1]

            N_MW_MEAN_BACK = prn_M_MW_list[-1][-1]
            N_MW_MEAN = N_MW_MEAN_BACK + (N_MW - N_MW_MEAN_BACK)/(len(prn_M_MW_list[-1]) + 1)
            SIGMA2 = SIGMA_I_BACK * SIGMA_I_BACK + ((N_MW - N_MW_MEAN_BACK) ** 2 - SIGMA_I_BACK*SIGMA_I_BACK) / (len(prn_M_MW_list[-1]) + 1)
            SIGMA = np.sqrt(SIGMA2)
            if abs(N_MW - N_MW_MEAN) >= 4 * SIGMA_I_BACK:
                MW_CLIP = True

            # GF-CHECK
            if not MW_CLIP and len(L_GF_list[-1]) > 1:
                if abs(L_GF - L_GF_list[-1][-1]) > 0.15:
                    GF_CLIP = True

            if MW_CLIP or GF_CLIP:
                prnEpochList.append(epoch)
                prn_N_MW_list.append([N_MW])
                prn_M_MW_list.append([N_MW])
                SIGMA_list.append([0.15])
                L_GF_list.append([L_GF])
                P_GF_list.append([P_GF])
                slipList.append(1)
                causeList.append("MW" if MW_CLIP else "GF")
            else:
                prnEpochList.append(epoch)
                prn_N_MW_list[-1].append(N_MW)
                prn_M_MW_list[-1].append(N_MW_MEAN)
                L_GF_list[-1].append(L_GF)
                SIGMA_list[-1].append(SIGMA)
                P_GF_list[-1].append(P_GF)
                slipList.append(0)
                causeList.append(None)
        prnData.append(slipList)
        prn_times.append(prnEpochList)
        prn_cause_lists.append(causeList)
        prnIndex += 1

    cause_data = {}
    for prn, result, times, causes in zip(satList, prnData, prn_times, prn_cause_lists):
        if result == []:
            continue
        gnssSys = prn[0]
        if gnssSys not in slipData:
            slipData[gnssSys] = {}
        slipData[gnssSys][prn] = (times, result)
        if with_cause:
            tally = cause_data.setdefault(gnssSys, {"MW": 0, "GF": 0})
            for reason in causes:
                if reason:
                    tally[reason] += 1

    if with_cause:
        return slipData, cause_data
    return slipData
