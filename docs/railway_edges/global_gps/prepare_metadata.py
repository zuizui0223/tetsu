"""Rebuild descriptive metadata required by clean.py using the locked public inventory."""
import csv,json,shutil
from pathlib import Path
here=Path(__file__).resolve().parent
w=Path('work/world_bird_gps');w.mkdir(exist_ok=True,parents=True)
with (here/'file_inventory.csv').open(encoding='utf-8',newline='') as f:
    records=[{'file':r['uuid'],'study':r['package_id'],'name':r['file']} for r in csv.DictReader(f)]
(w/'files.json').write_text(json.dumps(records))
(w/'extra_files.json').write_text('[]')
shutil.copyfile(here/'selected.json',w/'selected.json')
