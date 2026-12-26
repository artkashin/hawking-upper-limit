"""Run from the root with python -m experiments.phase24.batch."""
import subprocess
import tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1]/'results'/'phase24'
INPUT = np.genfromtxt(HERE/'inputs.csv', names=True, delimiter=',')
BASE = dict(Q=20.99766247, D=-60., a=.25, b=-1/12, c=10., f=1/(8*np.sqrt(2)*np.pi))
VAR = dict(weak=dict(D=-45.), strong=dict(D=-75.), a=dict(a=.27,D=-64.8),
           b=dict(b=-.09), c=dict(c=12.), no_chi=dict(f=0.), profile=dict(ps=0.),
           farther=dict(Q=25.,ps=0.))


def cases():
    for mass in (10,12,14):
        for step in (2,1,.5,.25) if mass==10 else (2,1,.5):
            yield f'm{mass}_{step}',mass,step,100,{}
    for name, changes in VAR.items():
        yield name,10,1,100,changes
    for end in (500,1000,2000):
        yield f'long{end}',10,1,end,{}
    for step in (1,2):
        yield f'scaled{step}',10,step,1800,{}
    for step in (2,4):
        yield f'increment{step}',10,step,3000,{}
    yield 'target10',10,10,40000,{}
    for step in (10,5,2):
        yield f'refinedTarget{step}',10,step,40000,{}
    for end in (500,1000,2000):
        yield f'refined{end}',10,.5,end,{}


def launch(binary, item):
    name,M,step,end,change=item
    par = BASE | dict(ps=INPUT[INPUT['M']==M]['ps1e5'][0]*1e-5) | change
    args = list(map(str,[M,step,end]+[par[k] for k in ('Q','ps','D','a','b','c','f')]))
    if end>100:
        args.append('refined' if name.startswith('refined') else
                    'increment' if name.startswith(('increment','target')) else
                    'scaled' if name.startswith('scaled') else 'adaptive')
    result = subprocess.run([binary,*args],capture_output=True)
    if result.returncode not in (0,1,3,4) or not result.stdout.startswith(b'u,w,'):
        raise RuntimeError(result.stderr)
    (OUT/(name+'.csv.gz')).write_bytes(gzip.compress(result.stdout,mtime=0))
    log = dict(args=args,exit=result.returncode,diagnostic=result.stderr.decode().strip())
    (OUT/(name+'.json')).write_text(json.dumps(log,indent=2)+'\n')
    print(name,log['diagnostic'],flush=True)


def front_check(binary):
    rows=['step,refined,r,A,mMS']
    for step in (10,5,2,1):
        for flag in ('q','f'):
            args=[10,step,40000,BASE['Q'],-3.1251e-5,BASE['D'],BASE['a'],BASE['b'],BASE['c'],BASE['f'],flag]
            result=subprocess.check_output([binary,*map(str,args)],text=True)
            rows.append(f'{step},{int(flag=="f")},'+result.strip())
    (OUT/'front.csv').write_text('\n'.join(rows)+'\n')


if __name__=='__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    subprocess.run([sys.executable,HERE/'generate.py'],check=True)
    with tempfile.TemporaryDirectory() as work:
        binary=Path(work)/'evolve'
        subprocess.run(['g++','-std=c++17','-O3','-fno-math-errno',HERE/'evolve.cpp','-o',binary],check=True)
        gauge=Path(work)/'gauge'
        subprocess.run(['g++','-std=c++17','-O3','-fno-math-errno',HERE/'gauge.cpp','-o',gauge],check=True)
        (OUT/'gauge.csv').write_bytes(subprocess.check_output([gauge]))
        front_check(binary)
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(lambda job: launch(binary,job),cases()))
