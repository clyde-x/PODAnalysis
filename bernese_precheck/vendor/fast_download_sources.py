"""FAST product templates from fast/download/ftpSrc.py."""

FTP_S = {'GCRE_CNAV_brdm': ['ftp://igs.gnsswhu.cn/pub/gps/data/daily/<YEAR>/<DOY>/<YY>p/BRDM00DLR_S_<YEAR><DOY>0000_01D_MN.rnx.gz',
                    '--ftp-user anonymous --ftp-password fast@whu.edu.com '
                    'ftps://gdc.cddis.eosdis.nasa.gov/gnss/data/daily/<YEAR>/<DOY>/<YY>p/BRDM00DLR_S_<YEAR><DOY>0000_01D_MN.rnx.gz',
                    '--ftp-user anonymous --ftp-password fast@whu.edu.com '
                    'ftps://gdc.cddis.eosdis.nasa.gov/gnss/data/daily/<YEAR>/<DOY>/<YY>p/BRDM00DLR_R_<YEAR><DOY>0000_01D_MN.rnx.gz'],
 'GCRE_COD_F_sp3': ['--ftp-user anonymous --ftp-password fast@whu.edu.com '
                    'ftps://gdc.cddis.eosdis.nasa.gov/gnss/products/<GPSW>/COD0MGXFIN_<YYYY><DOY>0000_01D_05M_ORB.SP3.gz',
                    '--ftp-user anonymous --ftp-password fast@whu.edu.com '
                    'ftps://gdc.cddis.eosdis.nasa.gov/gps/products/mgex/<GPSW>/COD0MGXFIN_<YYYY><DOY>0000_01D_05M_ORB.SP3.gz',
                    'ftp://igs.ign.fr/pub/igs/products/mgex/<GPSW>/COD0MGXFIN_<YYYY><DOY>0000_01D_05M_ORB.SP3.gz'],
 'GCRE_brdc': ['ftp://igs.gnsswhu.cn/pub/gps/data/daily/<YEAR>/<DOY>/<YY>p/BRDC00IGS_R_<YEAR><DOY>0000_01D_MN.rnx.gz',
               '--ftp-user anonymous --ftp-password fast@whu.edu.com '
               'ftps://gdc.cddis.eosdis.nasa.gov/gnss/data/daily/<YEAR>/<DOY>/<YY>p/BRDC00IGS_R_<YEAR><DOY>0000_01D_MN.rnx.gz'],
 'GPS_brdc': ['ftp://igs.gnsswhu.cn//pub/gps/data/daily/<YEAR>/<DOY>/<YY>n/brdc<DOY>0.<YY>n.gz',
              'ftp://igs.gnsswhu.cn//pub/gps/data/daily/<YEAR>/<DOY>/<YY>n/brdc<DOY>0.<YY>n.Z',
              'ftp://nfs.kasi.re.kr/gps/data/daily/<YEAR>/<DOY>/<YY>n/brdc<DOY>0.<YY>n.Z',
              'ftp://nfs.kasi.re.kr/gps/data/daily/<YEAR>/<DOY>/<YY>n/brdc<DOY>0.<YY>n.gz'],
 'GRE_COD_R_sp3': ['http://ftp.aiub.unibe.ch/CODE/COD0OPSRAP_<YYYY><DOY>0000_01D_05M_ORB.SP3',
                   'http://ftp.aiub.unibe.ch/CODE/<YYYY>_M/COD<GPSWD>.EPH_M.Z']}
