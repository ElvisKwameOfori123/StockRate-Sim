"""Record (and, if missing, download) the public CSO and EPA sources in the inputs folder.

The sources ship in inputs/, so a normal run needs no network. Existing files are never
overwritten; their SHA-256 hashes go to outputs/checks/source_manifest.json.
"""
from pathlib import Path
import urllib.request
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # code/: common.py
from common import ROOT, INPUTS, sha256, write_json

# Where each source sits under inputs/, and where it came from.
EPA='https://www.epa.ie/publications/monitoring--assessment/climate-change/air-emissions/'
URLS = {f'cso/pxstat/{c}/{c}.json': 'https://ws.cso.ie/public/api.restful/PxStat.Data.Cube_API.ReadDataset/'+c+'/JSON-stat/2.0/en'
        for c in ['CPA01','AHA01','AHA02','AHA03','AHA04','AHA05']}
URLS['reports/epa/nid/EPA_2026_NID_Ireland_1990-2024.pdf'] = EPA+'Ireland-NID-2026.pdf'
URLS['epa/nid_2026/Annex-3.1-3.5-Ireland-NID-2026.zip'] = EPA+'Annex-3.1-3.5-Ireland-NID-2026.zip'
URLS['epa/crt_2026/IRL-CRT-2026-V1.0.zip'] = EPA+'IRL-CRT-2026-V1.0.zip'


def main():
    folder=ROOT/'data/external/official_downloads'
    folder.mkdir(parents=True,exist_ok=True)
    records=[]
    for name,url in URLS.items():
        path=INPUTS/name
        if not path.exists():
            path.parent.mkdir(parents=True,exist_ok=True)
            request=urllib.request.Request(url,headers={'User-Agent':'StockRateSim academic research source verification'})
            with urllib.request.urlopen(request,timeout=60) as response: content=response.read()
            magic=b'%PDF' if name.endswith('.pdf') else b'PK' if name.endswith('.zip') else b'{'
            assert content and content.lstrip().startswith(magic)
            path.write_bytes(content)
        records.append(dict(file='inputs/'+name,source_url=url,
            sha256=sha256(path),bytes=path.stat().st_size,first_acquisition_date='2026-10-29'))
    write_json(ROOT/'outputs/checks/source_manifest.json',records)
    print(f'{len(records)} official source snapshots present and hashed; no existing file overwritten.')


if __name__=='__main__':main()
