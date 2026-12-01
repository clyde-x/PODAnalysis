"""Convert declared GNSS time systems to integer GPS ticks (100 ns)."""

from datetime import date, datetime, timedelta, timezone
from decimal import Decimal
from functools import lru_cache
import re

from astropy.time import Time

TICKS = 10_000_000
DAY = 86400 * TICKS
GPS_EPOCH = date(1980, 1, 6)


@lru_cache(maxsize=4096)
def utc_midnight(day):
    return round(Time(day.isoformat(), scale="utc").gps) * TICKS


def calendar_ticks(year, month, day, hour, minute, second, scale):
    day = date(int(year), int(month), int(day))
    within = (3600 * int(hour) + 60 * int(minute)) * TICKS
    within += round(Decimal(str(second)) * TICKS)
    scale = scale.upper()
    if scale in {"UTC", "GLO"}:
        return utc_midnight(day) + within
    base = (day - GPS_EPOCH).days * DAY
    offsets = {"GPS": 0, "GAL": 0, "QZS": 0, "IRN": 0, "BDT": 14, "BDS": 14, "TAI": -19}
    if scale not in offsets:
        raise ValueError(f"Unsupported time system {scale!r}")
    return base + within + offsets[scale] * TICKS


def csv_utc_ticks(value):
    date_part, time_part = value.strip().replace("T", " ").removesuffix("Z").split()
    return calendar_ticks(*date_part.split("-"), *time_part.split(":"), "UTC")


def config_ticks(value):
    fraction = re.search(r"T\d{2}:\d{2}:\d{2}[.,](\d+)", value, flags=re.I)
    extra = 0
    if fraction:
        extra = round(Decimal("0." + fraction[1]) * TICKS) - int(fraction[1][:6].ljust(6, "0")) * 10
    parsed = datetime.fromisoformat(value[:-1] + "+00:00" if value.endswith("Z") else value)
    if parsed.utcoffset() is None:
        raise ValueError("Time limits must include a UTC offset, e.g. 2026-11-04T06:48:16Z")
    return csv_utc_ticks(parsed.astimezone(timezone.utc).isoformat().removesuffix("+00:00")) + extra


def gps_date(tick):
    return GPS_EPOCH + timedelta(days=int(tick) // DAY)


def gps_datetime(tick):
    return datetime(1980, 1, 6) + timedelta(microseconds=tick // 10)


def utc_day_and_ticks(tick):
    day = gps_date(tick)
    if tick < utc_midnight(day):
        day -= timedelta(days=1)
    return day, int(tick) - utc_midnight(day)


@lru_cache(maxsize=150_000)
def utc_text(tick):
    day, elapsed = utc_day_and_ticks(tick)
    second, fraction = divmod(elapsed, TICKS)
    if second >= 86400:
        clock = "23:59:60"
    else:
        hour, within = divmod(second, 3600)
        minute, seconds = divmod(within, 60)
        clock = f"{hour:02}:{minute:02}:{seconds:02}"
    return f"{day.isoformat()}T{clock}.{fraction:07}Z"


def utc_datetime(tick):
    day, elapsed = utc_day_and_ticks(tick)
    return datetime.combine(day, datetime.min.time(), tzinfo=timezone.utc) + timedelta(
        microseconds=min(elapsed, DAY - 1) // 10
    )

