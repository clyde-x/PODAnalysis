"""Date substitutions used by the FAST GNSS product templates."""
from datetime import datetime


def ReplaceTimeWildcard(template, epoch):
    gps_days = (epoch - datetime(1980, 1, 6)).days
    week, day = divmod(gps_days, 7)
    substitutions = {
        "<GPSW>": f"{week:04d}", "<GPSWD>": f"{week:04d}{day}",
        "<YEAR>": f"{epoch.year:04d}", "<YYYY>": f"{epoch.year:04d}",
        "<YY>": f"{epoch.year % 100:02d}", "<DOY>": epoch.strftime("%j"),
    }
    for token, value in substitutions.items():
        template = template.replace(token, value)
    return template
