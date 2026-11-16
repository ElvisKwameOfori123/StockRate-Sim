"""Cache public official sources. Existing snapshots are never overwritten.

Normal preparation uses the cache and needs no network after first acquisition.
To update a vintage, archive the cache deliberately and rerun this fetch script.
"""
from pathlib import Path
import urllib.request
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, sha256, write_json

URLS = {c+'.json': 'https://ws.cso.ie/public/api.restful/PxStat.Data.Cube_API.ReadDataset/'+c+'/JSON-stat/2.0/en'
        for c in ['CPA01','AHA01','AHA02','AHA03','AHA04','AHA05']}
URLS['Ireland-NID-2026.pdf'] = 'https://www.epa.ie/publications/monitoring--assessment/climate-change/air-emissions/Ireland-NID-2026.pdf'
for name in ['Annex-3.1-3.5-Ireland-NID-2026.zip','IRL-CRT-2026-V1.0.zip']:
    URLS[name]='https://www.epa.ie/publications/monitoring--assessment/climate-change/air-emissions/'+name


def main():
    folder=ROOT/'data/external/official_downloads'
    folder.mkdir(parents=True,exist_ok=True)
    records=[]
    for name,url in URLS.items():
        path=folder/name
        if not path.exists():
            request=urllib.request.Request(url,headers={'User-Agent':'StockRateSim academic research source verification'})
            with urllib.request.urlopen(request,timeout=60) as response: content=response.read()
            magic=b'%PDF' if name.endswith('.pdf') else b'PK' if name.endswith('.zip') else b'{'
            assert content and content.lstrip().startswith(magic)
            path.write_bytes(content)
        records.append(dict(file=str(path.relative_to(ROOT)),source_url=url,
            sha256=sha256(path),bytes=path.stat().st_size,first_acquisition_date='2026-10-29'))
    write_json(folder/'source_manifest.json',records)
    print(f'{len(records)} official source snapshots present and hashed; no existing file overwritten.')


if __name__=='__main__':main()
