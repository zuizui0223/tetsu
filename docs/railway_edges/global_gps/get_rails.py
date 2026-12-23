import concurrent.futures,subprocess,time
from pathlib import Path
w=Path('work/world_bird_gps/rail')
def get(i):
 name=f'tetsu-v357-rail-geometry-{i}'
 target=w/name
 if list(target.glob('*.parquet')):return
 for k in range(6):
  p=subprocess.run(['gh','run','download','45342573085','--repo','zuizui0223/tetsu','--name',name,'--dir',str(target)],capture_output=True)
  if p.returncode==0:return
  time.sleep(4*(k+1))
 raise IOError(name)
with concurrent.futures.ThreadPoolExecutor(5) as e:list(e.map(get,range(16)))
