"""Optional. Download NOAA Integrated Surface Database reports for the 43 stations, 2003-2025, 05-11 UTC.

The result is already supplied as data/input/isd_reports_05_11utc_2003_2025.csv.gz. Run this script only to refresh it.
"""
import io, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
from indices import INP

KEEP = ['STATION', 'DATE', 'REPORT_TYPE', 'TMP', 'DEW']
sites = sorted(pd.read_csv(INP / 'station_attributes.csv').site)


def get(job):
    s, y = job
    url = f'https://noaa-global-hourly-pds.s3.amazonaws.com/{y}/{s.replace("-", "")}.csv'
    try:
        d = pd.read_csv(io.BytesIO(urllib.request.urlopen(url, timeout=60).read()), dtype=str, low_memory=False)
    except urllib.error.HTTPError as e:
        if e.code in (403, 404): return None          # no file for this station and year
        raise
    return d.loc[d.DATE.str[11:13].astype(int).between(5, 11), KEEP]


with ThreadPoolExecutor(8) as ex:
    frames = [f for f in ex.map(get, [(s, y) for s in sites for y in range(2003, 2026)]) if f is not None]
pd.concat(frames).to_csv(INP / 'isd_reports_05_11utc_2003_2025.csv.gz', index=False)
