#!/usr/bin/env python3
import sys, subprocess, os
import numpy as np
from scipy.spatial import cKDTree
from scipy.cluster.hierarchy import linkage, fcluster

WORKERS = 1

def pair_distances(a, i, j, batch=100000):
    result=np.empty(len(i), dtype=np.float64)
    for start in range(0,len(i),batch):
        end=min(start+batch,len(i))
        diff=a[i[start:end]]-a[j[start:end]]
        result[start:end]=np.sqrt(np.einsum("ij,ij->i",diff,diff))
    return result

def cluster(X,C,L):
    n=len(L)
    # Start with longer contigs, whose individual composition estimates are reliable.
    seed=np.flatnonzero(L>=5000)
    if len(seed)<2: seed=np.arange(n)
    xs=X[seed]; cs=C[seed]; ls=L[seed]; m=len(seed)
    # Projection is used for neighbor discovery only; all 136 components are
    # retained when checking whether two candidate clusters can be merged.
    sample=xs if m<=30000 else xs[np.random.default_rng(7).choice(m,30000,replace=False)]
    gram=sample.T@sample/max(len(sample),1)
    w,v=np.linalg.eigh(gram); pc=v[:,-min(6,len(w)):]
    zz=np.hstack((cs, xs@pc*2))
    k=min(30,m)
    if m==1: return np.zeros(n,dtype=int)
    tree=cKDTree(zz)
    _,near=tree.query(zz,k=k,workers=WORKERS)
    ii=np.repeat(np.arange(m),k-1); jj=near[:,1:].reshape(-1)
    keep=ii<jj; ii=ii[keep];jj=jj[keep]
    dc=pair_distances(cs,ii,jj)
    dx=pair_distances(xs,ii,jj)
    limit=.14+np.sqrt(100/ls[ii]+100/ls[jj])
    keep=(dc<.42)&(dx<limit)
    ii=ii[keep];jj=jj[keep];dc=dc[keep];dx=dx[keep];limit=limit[keep]
    order=np.argsort(dc/.35+dx/limit)
    parent=np.arange(m); mass=ls.astype(float).copy(); xc=xs.copy(); cc=cs.copy()
    def find(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for e in order:
        i=find(ii[e]); j=find(jj[e])
        if i==j: continue
        # Cluster centroids must also agree; this prevents chains of gradually
        # shifting neighbors from combining distinct populations.
        if np.linalg.norm(cc[i]-cc[j])>.31: continue
        if np.linalg.norm(xc[i]-xc[j])>.14+np.sqrt(100/mass[i]+100/mass[j]): continue
        if mass[i]<mass[j]: i,j=j,i
        tot=mass[i]+mass[j]; frac=mass[j]/tot
        xc[i]+=(xc[j]-xc[i])*frac; cc[i]+=(cc[j]-cc[i])*frac
        mass[i]=tot;parent[j]=i
    roots=np.array([find(i) for i in range(m)])
    unique,assignment=np.unique(roots,return_inverse=True)
    xc=xc[unique];cc=cc[unique];mass=mass[unique]; q=len(unique)
    # The first graph can split a genome into regions with distinct local
    # composition. Reconcile cores with nearly identical coverage profiles.
    if q>1:
        kt=min(20,q)
        _,nb=cKDTree(cc).query(cc,k=kt,workers=WORKERS)
        ai=np.repeat(np.arange(q),kt-1); aj=np.asarray(nb)[:,1:].reshape(-1)
        keep=ai<aj; ai=ai[keep];aj=aj[keep]
        dd=pair_distances(cc,ai,aj)
        xx=pair_distances(xc,ai,aj)
        ci=np.sum(np.expm1(cc[ai]),axis=1); cj=np.sum(np.expm1(cc[aj]),axis=1)
        threshold=.28 if C.shape[1]>1 else .25
        keep=(dd<.10)&(xx<threshold)&(np.minimum(ci,cj)>1.0)
        ai=ai[keep];aj=aj[keep];dd=dd[keep];xx=xx[keep]
        parent2=np.arange(q)
        def root2(i):
            while parent2[i]!=i:
                parent2[i]=parent2[parent2[i]];i=parent2[i]
            return i
        for e in np.argsort(dd/.1+xx/threshold):
            i=root2(ai[e]);j=root2(aj[e])
            if i==j: continue
            if np.linalg.norm(cc[i]-cc[j])>.10: continue
            limit=threshold if min(mass[i],mass[j])<500000 else min(threshold,.22)
            if np.linalg.norm(xc[i]-xc[j])>limit: continue
            if mass[i]<mass[j]:i,j=j,i
            total=mass[i]+mass[j]; frac=mass[j]/total
            xc[i]+=(xc[j]-xc[i])*frac; cc[i]+=(cc[j]-cc[i])*frac
            mass[i]=total;parent2[j]=i
        r=np.array([root2(i) for i in range(q)])
        unique2,remap=np.unique(r,return_inverse=True)
        assignment=remap[assignment];xc=xc[unique2];cc=cc[unique2];mass=mass[unique2];q=len(unique2)
    # Match all contigs to the closest aggregate centroid.  Tree candidates
    # are searched in the same compressed representation as above.
    zcent=np.hstack((cc,xc@pc*2)); zall=np.hstack((C,X@pc*2))
    t=cKDTree(zcent); kn=min(12,q)
    _,cand=t.query(zall,k=kn,workers=WORKERS)
    cand=np.asarray(cand).reshape(n,kn)
    best=np.full(n,-1,dtype=int); bestscore=np.full(n,np.inf)
    for j in range(kn):
        idx=cand[:,j]; dx=np.linalg.norm(X-xc[idx],axis=1); dc=np.linalg.norm(C-cc[idx],axis=1)
        lim=.16+np.sqrt(120/L+120/mass[idx])
        score=dc/.35+dx/lim
        valid=(dc<.55)&(dx<lim*1.35)
        update=valid&(score<bestscore);bestscore[update]=score[update];best[update]=idx[update]
    # Preserve each core's membership even if another centroid is nearer.
    best[seed]=assignment
    # Unmatched contigs remain separate; they cannot introduce contamination.
    missing=np.flatnonzero(best<0);best[missing]=q+np.arange(len(missing))
    return best

def main():
    global WORKERS
    fasta, depth, manifest, out, threads=sys.argv[1:]
    WORKERS=max(1,int(threads))
    cov={}; width=None
    with open(depth) as f:
        next(f,None)
        for line in f:
            a=line.rstrip().split('\t')
            if len(a)>=4:
                try:
                    c=np.maximum(np.nan_to_num(np.array([float(x) for x in a[3::2]],dtype=float)),0)
                    if width is None: width=len(c)
                    if len(c)==width: cov[a[0]]=c
                except ValueError: continue
    names=[]; lens=[]; comp=[]; depths=[]
    p=subprocess.Popen([os.path.join(os.path.dirname(__file__),'features'),fasta],stdout=subprocess.PIPE,text=True,bufsize=1024*1024)
    for line in p.stdout:
        a=line.rstrip().split('\t'); name=a[0]; n=int(a[1])
        if n < 1000 or name not in cov: continue
        names.append(name);lens.append(n);comp.append(np.array(a[2:],dtype=np.float64));depths.append(cov[name])
    if p.wait(): raise RuntimeError('feature extraction failed')
    if not names:
        open(out,'w').close(); return
    X=np.array(comp); X/=np.maximum(X.sum(axis=1,keepdims=True),1)
    C=np.log1p(np.array(depths)); L=np.array(lens)
    mean=np.maximum(np.average(X,axis=0,weights=np.minimum(L,100000)),1e-5)
    X=(X-mean)/np.sqrt(mean)
    labels=cluster(X,C,L)
    counts=np.bincount(labels,weights=L)
    keep=counts>=20000
    if not np.any(keep): keep[np.argmax(counts)]=True
    with open(out,'w') as f:
        for name,b in zip(names,labels):
            if keep[b]: f.write(f'{name}\tbin{b}\n')
if __name__=='__main__': main()
