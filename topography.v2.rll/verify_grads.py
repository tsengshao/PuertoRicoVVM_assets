"""Open and read every generated descriptor using installed OpenGrADS."""
import argparse
import json
import re
import subprocess
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
from src.grads import write_ctl
from src.sources import save_json

def main(argv=None):
    parser=argparse.ArgumentParser()
    parser.add_argument('--grads',default='/opt/opengrads-2.2.1.oga.1/Contents/opengrads')
    parser.add_argument('--output-dir',type=Path,default=Path('outputs/grads_validation'))
    parser.add_argument('directories',nargs='*',default=['data/master','outputs'])
    args=parser.parse_args(argv);root=Path(__file__).parent
    files=sorted({p.resolve() for d in args.directories for p in
                  ([root/d] if (root/d).is_file() else (root/d).rglob('*.nc'))})
    commands=[];count=0;values={};points=[]
    for i,p in enumerate(files):
        ctl=write_ctl(p)
        with Dataset(p) as ds:
            name=next((n for n in ('height','elevation_land_mean_m','land_fraction') if n in ds.variables),None)
            field=np.asarray(ds[name][:]) if name else None
            if name=='height' and 'sea_land_ice_mask' in ds.variables:
                land=np.asarray(ds['sea_land_ice_mask'][:])==1
                if land.any():field=np.where(land,field,-np.inf)
            j,x=np.unravel_index(np.argmax(field),field.shape) if name else (0,0)
            points.append({'file':str(p),'x_index':int(x)+1,'y_index':int(j)+1})
        commands += [f"'open {ctl}'",f"say 'FILE_{i}_OPEN_RC='rc", f"'set x {x+1}'", f"'set y {j+1}'", "'set z 1'", "'set gxout print'", "'set prnopts %16.9g 1 1'"]
        lines=ctl.read_text().splitlines();start=next(k for k,l in enumerate(lines) if l.startswith('VARS '))
        with Dataset(p) as ds:
            for line in lines[start+1:]:
                if line=='ENDVARS':break
                alias=line.split()[0].split('=>')[-1]
                raw=line.split()[0].split('=>')[0]
                v=ds[raw]
                index=(int(j),int(x))
                if v.ndim==3:
                    plane=0 if v.dimensions[0]=='nz' else int(line.split()[2].split(',')[0])
                    index=(plane,*index)
                marker=f'VALUE_{i}_{alias}_BEGIN'
                values[marker]=float(v[index])
                commands += [f"say '{marker}'",f"'d {alias}'","say result",f"say 'FILE_{i}_{alias}_READ_RC='rc"]
                count+=1
        commands += ["'close 1'"]
    commands += ["'quit'"]
    directory=root/args.output_dir;directory.mkdir(parents=True,exist_ok=True)
    script=directory/'check_all.gs';script.write_text('\n'.join(commands)+'\n')
    run=subprocess.run([args.grads,'-blc',f'run {script.resolve()}'],text=True,capture_output=True,timeout=600)
    output=run.stdout+run.stderr;(directory/'grads.log').write_text(output)
    results=[l for l in output.splitlines() if l.startswith('FILE_') and '_RC=' in l]
    failures=[l for l in results if not l.endswith('=0')]
    if len(results)!=count+len(files):failures.append('Missing OpenGrADS completion markers')
    if 'Open Error:' in output or 'DISPLAY error:' in output or 'NetCDF error' in output:failures.append('OpenGrADS reported an I/O error')
    compared=0
    for marker,expected in values.items():
        match=re.search(re.escape(marker)+r'\nPrinting Grid[^\n]*\n\s*([-+\d.eE]+)',output)
        if not match:failures.append(f'{marker}: no printed value');continue
        actual=float(match.group(1));compared+=1
        if not np.isclose(actual,expected,rtol=2e-6,atol=1e-9):failures.append(f'{marker}: GrADS {actual} != NC {expected}')
    report={'files_checked':len(files),'variables_read':count,'values_compared':compared,'passed':not failures,'failures':failures,'sample_points':points,'files':[str(p) for p in files]}
    save_json(directory/'result.json',report)
    print(json.dumps({k:v for k,v in report.items() if k not in ('files','sample_points')},indent=2))
    if failures:raise SystemExit(1)

if __name__=='__main__':main()
