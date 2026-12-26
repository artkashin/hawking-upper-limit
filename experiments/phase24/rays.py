"""Group by completed row, never by rounded u. Save all sign brackets."""
import numpy as np


def classify(x,end,step):
    boundary=np.flatnonzero(x.w==end)+1
    counts={}
    examples={}
    highest=0.
    for i,(l,r) in enumerate(zip(np.r_[0,boundary[:-1]],boundary)):
        y=x[l:r]
        idx=np.where(np.diff(np.sign(y.rw))!=0)[0]
        if not len(idx):
            continue
        key=''.join('+' if v>0 else '-' if v<0 else '0' for v in y.rw[np.r_[0,idx+1]])
        counts[key]=counts.get(key,0)+1
        exact=np.diff(y.w)[idx]<=step*1.001
        if not exact.all():
            continue
        highest=max(highest,float(y.r[idx].max()))
        examples[key]=dict(row=i,brackets=[[y.w[j],y.w[j+1]] for j in idx],
            radius=y.r[idx].tolist(),ru=y.ru[idx].tolist(),ruw=y.ruw[idx].tolist(),
            final_radius=y.r[-1],affine_end=y.affine[-1])
    return dict(counts=counts,last_examples=examples,highest_sample=highest)
