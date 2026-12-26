"""Secondary evidence only. Read the vector paths in the v1 source tarball."""
import hashlib
import io
import sys
import tarfile
from pathlib import Path
import fitz
import numpy as np
from .batch import OUT

data=Path(sys.argv[1]).read_bytes()
if hashlib.sha256(data).hexdigest()!='0b78a334fc1379f303f25bdab55ff22b3c852cea9bf8ac169dd0fda809e2dc6d':
    raise ValueError('Expected arXiv v1 source')
archive=tarfile.open(fileobj=io.BytesIO(data))
def paths(name):
    with fitz.open(stream=archive.extractfile(name+'.pdf').read(),filetype='pdf') as pdf:
        return pdf[0].get_drawings()

def points(path):
    lines=path['items']
    assert all(line[0]=='l' for line in lines)
    return np.array([lines[0][1]]+[line[2] for line in lines]).T

def ticks(d,i,j,k):
    return [d[n]['items'][0][1][k] for n in (i,j)]

d=paths('horizon')
x0,x120=ticks(d,2,14,0)
y14,y28=ticks(d,56,70,1)
for M,i in zip((10,12,14),(126,127,128)):
    x,y=points(d[i])
    T=120000*(x-x0)/(x120-x0)
    r=14+14*(y-y14)/(y28-y14)
    print(M,T[r.argmin()],r.min())
    np.savetxt(OUT/f'figure_horizon{M}.csv',np.c_[T,r],delimiter=',',header='T,rH')
d=paths('flux')
x0,x14=ticks(d,2,16,0)
y4,y2=ticks(d,19,25,1)
x,y=points(d[74])
m=14*(x-x0)/(x14-x0)
L=10**(-4+2*(y-y4)/(y2-y4))
np.savetxt(OUT/'figure_flux14.csv',np.c_[m,L],delimiter=',',header='m,L')
print('M14 endpoint',m[-1],L[-1])
