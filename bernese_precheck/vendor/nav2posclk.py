# -*- coding: utf-8 -*-
# nav2posclk     : get GNSS pos/clk in NAV file
# Author         : Chang Chuntao
# Copyright(C)   : The GNSS Center, Wuhan University 
# Latest Version : 3.00.03
# Creation Date  : 2023.10.06 - Version 3.00.00
# Date           : 2025.06.03 - Version 3.00.03

import numpy as np
from numpy import arctan2, cos, sin, sqrt


def getGME(gnssSys):
    """
    2023.10.06 :    Returns the Earth's gravitational constant (GME) for a specified GNSS system.
                    by ChangChuntao
    
    The gravitational constant is a fundamental parameter used in GNSS calculations,
    representing the product of the gravitational constant and the Earth's mass.

    Parameters:
        gnssSys (str): A single character representing the GNSS system:
                       'G' for GPS, 'E' for Galileo, 'C' for BDS, 'J' for QZSS, 'R' for GLONASS.

    Returns:
        float: The Earth's gravitational constant (GME) in m^3/s^2 for the specified GNSS system.
    """
    if gnssSys == 'G':
        GMEARTH = 3.986005E14
    elif gnssSys == 'E':
        GMEARTH = 3.986004418E14
    elif gnssSys == 'C':
        GMEARTH = 3.986004418E14
    elif gnssSys == 'J':
        GMEARTH = 3.986005E14
    elif gnssSys == 'R':
        GMEARTH = 3.9860044E14
    else:
        GMEARTH = 3.986004415E14
    return GMEARTH

def getEarthRot(gnssSys):
    """
    2023.10.06 :    Returns the Earth's rotation rate for a specified GNSS system.
                    by ChangChuntao
    
    The Earth's rotation rate is a fundamental parameter used in GNSS calculations,
    representing the angular velocity of the Earth's rotation. 

    Parameters:
        gnssSys (str): A single character representing the GNSS system

    Returns:
        float: The Earth's rotation rate in radians per second (rad/s) for the specified GNSS system.

    Note:
        The default value is used for GNSS systems not explicitly listed ('G' or 'E' are most commonly used).
    """
    if gnssSys == 'G':
        EARTH_ROTATE = 7.2921151467E-5
    elif gnssSys == 'E':
        EARTH_ROTATE = 7.2921151467E-5
    elif gnssSys == 'C':
        EARTH_ROTATE = 7.2921150E-5
    elif gnssSys == 'J':
        EARTH_ROTATE = 7.2921150E-5
    elif gnssSys == 'R':
        EARTH_ROTATE = 7.292115E-5
    else:
        EARTH_ROTATE = 7.2921151467E-5
    return EARTH_ROTATE
    

def kepler_position(roota, GME, DeltaN, tk, M0, e, omega, cuc, cus, crc, crs, cic, cis, i0, IDOT, OMEGA_DOT, E_ROTATE, toe, OMEGA0, geo=False):
    """Return FAST broadcast positions for a vector of elapsed seconds from Toe."""
    ak = roota * roota
    n0 = sqrt(GME / (ak ** 3))
    nk = n0 + DeltaN
    mk = M0 + nk * tk
    ek = mk
    for _ in range(12):
        ek_new = mk + e * sin(ek)
        if np.all(abs(ek - ek_new) < 1e-10):  # 收敛条件
            ek = ek_new
            break
        ek = ek_new
    fk = arctan2(sqrt(1-e**2)*sin(ek),cos(ek)-e)
    # 纬度幅角
    phik = fk + omega
    # 摄动改正项 for 纬度幅角uk 矢径rk 轨道倾角ik
    sin_2_phi = sin(2.0 * phik)
    cos_2_phi = cos(2.0 * phik)
    du = cuc * cos_2_phi + cus * sin_2_phi
    dr = crc * cos_2_phi + crs * sin_2_phi
    di = cic * cos_2_phi + cis * sin_2_phi
    # 改正后的纬度幅角uk 矢径rk 轨道倾角ik
    uk = phik + du
    rk = ak * (1.e0 - e * cos(ek)) + dr # + epochDict['rdot'] * tk
    ik = i0 + di + IDOT * tk
    # 轨道平面坐标系
    xk = rk * cos(uk)
    yk = rk * sin(uk)
    omegaDot = OMEGA_DOT if geo else OMEGA_DOT - E_ROTATE
    omegak = OMEGA0 + omegaDot * tk -  E_ROTATE * toe
    #### 地固系
    # 坐标
    x = xk * cos(omegak) - yk * cos(ik) * sin(omegak)
    y = xk * sin(omegak) + yk * cos(ik) * cos(omegak)
    z = yk * sin(ik)


    # BeiDou GEO uses the additional rotation about the tilted orbit frame.
    if geo:
        angle = E_ROTATE * tk
        tilt = np.deg2rad(-5)
        x, y, z = (x*cos(angle) + y*sin(angle)*cos(tilt) + z*sin(angle)*sin(tilt),
                   -x*sin(angle) + y*cos(angle)*cos(tilt) + z*cos(angle)*sin(tilt),
                   -y*sin(tilt) + z*cos(tilt))
    return np.column_stack((x, y, z))
