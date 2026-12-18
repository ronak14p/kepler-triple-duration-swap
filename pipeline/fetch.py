import csv, datetime, hashlib, json, urllib.parse, urllib.request
from pathlib import Path

url = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
query = """select kepid,kepoi_name,koi_pdisposition,koi_disposition,koi_score,koi_period,koi_duration,koi_duration_err1,koi_duration_err2,koi_ror,koi_model_snr,koi_dicco_msky,koi_dicco_msky_err,koi_srad,koi_smass from q1_q17_dr25_koi where koi_pdisposition='CANDIDATE' order by kepid,koi_period"""
params = dict(query=query, format='csv')
now = lambda: datetime.datetime.now(datetime.timezone.utc).isoformat()
start = now()
raw = urllib.request.urlopen(url+'?'+urllib.parse.urlencode(params),timeout=100).read()
end = now()
rows = list(csv.DictReader(raw.decode().splitlines()))
assert rows and 'kepid' in rows[0],raw[:500]
Path('data/dr25.csv').write_bytes(raw)
Path('provenance.json').write_text(json.dumps(dict(endpoint=url,method='GET',params=params,
    start=start,finish=end,rows=len(rows),sha256=hashlib.sha256(raw).hexdigest(),
    catalog='Kepler Q1-Q17 DR25 original KOI activity table',reference='https://arxiv.org/abs/1710.06758'),indent=2)+'\n')
