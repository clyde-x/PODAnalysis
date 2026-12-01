"""DOP geometry calculation from MyTools/lib/DOPTool.py."""

import numpy as np

def calculate_dop(receiver_ecef: np.ndarray, satellite_ecef: list[np.ndarray],
                  ecef_to_rtn: np.ndarray | None = None) -> dict[str, float] | None:
    """Calculate GDOP/PDOP/TDOP and optional RTN directional DOP.

    ``None`` is returned for fewer than four satellites or a rank-deficient
    geometry matrix. The returned DOP values are dimensionless.
    """
    if len(satellite_ecef) < 4:
        return None
    offsets = np.asarray(satellite_ecef) - receiver_ecef
    distances = np.linalg.norm(offsets, axis=1)
    if not np.isfinite(distances).all() or np.any(distances == 0):
        return None
    los = offsets / distances[:, None]
    design = np.column_stack((-los, np.ones(len(los))))
    normal = design.T @ design
    if np.linalg.matrix_rank(normal) < 4:
        return None
    try:
        covariance = np.linalg.inv(normal)
    except np.linalg.LinAlgError:
        return None
    position_covariance = covariance[:3, :3]
    result = {"gdop": float(np.sqrt(np.trace(covariance))), "pdop": float(np.sqrt(np.trace(position_covariance))),
              "tdop": float(np.sqrt(covariance[3, 3]))}
    if ecef_to_rtn is None:
        result.update(rdop=np.nan, adop=np.nan, cdop=np.nan)
    else:
        rtn_covariance = ecef_to_rtn @ position_covariance @ ecef_to_rtn.T
        result.update(rdop=float(np.sqrt(rtn_covariance[0, 0])), adop=float(np.sqrt(rtn_covariance[1, 1])),
                      cdop=float(np.sqrt(rtn_covariance[2, 2])))
    return result
