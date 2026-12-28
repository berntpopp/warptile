"""Simulated cohort with LD (a coalescent tree per block of 50 kb) and planted runs of homozygosity."""
import numpy as np
LEN=100_000_000
CLASSES=[(.5,.9),(1.,1.5),(2.,3.),(5.,15.)]
def tree_sites(r,anc,k,minmaf):
    """k sites on a random coalescent tree of anc leaves: bool (k, anc)"""
    sets=[1<<i for i in range(anc)]; br=[];
    n=anc; birth=[0.]*anc; t=0.
    while n>1:
        t+=r.exponential(2/(n*(n-1)))
        i,j=r.choice(n,2,replace=False); i,j=max(i,j),min(i,j)
        for x in(i,j): br.append((sets[x],t-birth[x]))
        s=sets[i]|sets[j]
        for x in(i,j): sets.pop(x);birth.pop(x)
        sets.append(s);birth.append(t); n-=1
    M=np.array([[s>>b&1 for b in range(anc)] for s,_ in br],dtype=bool); w=np.array([l for _,l in br])
    f=M.mean(1); ok=np.minimum(f,1-f)>=minmaf
    if not ok.any(): ok[:]=True
    w=w*ok; return M[r.choice(len(w),k,p=w/w.sum())]
def simulate(seed,sites=20000,err=.001,n=200,anc=100,spacing='even',minmaf=0.,miss=.005,share=.5,block=50_000,free=False):
    r=np.random.default_rng(seed)
    if spacing=='even': pos=np.unique(r.integers(1,LEN,sites))
    else: # genes: clusters of sites within 1-60 kb, gene deserts between
        g=r.gamma(.5,2,100_000); st=np.cumsum(g/g.mean()*(LEN/(sites/8)))
        st=st[st<LEN-100_000]; p=[s+r.uniform(0,r.uniform(1e3,6e4),r.geometric(1/8)) for s in st]
        pos=np.unique(np.concatenate(p).astype(int))+1
    H=np.zeros((len(pos),2*n),dtype=np.int8); b=pos//block
    copy=r.integers(0,anc,2*n)
    for x in range(b.max()+1):
        sw=r.random(2*n)<.5; copy=np.where(sw,r.integers(0,anc,2*n),copy)
        i=np.flatnonzero(b==x)
        if len(i): 
            M=tree_sites(r,anc,len(i),minmaf); 
            flip=r.random(len(i))<.1 if free else np.zeros(len(i),bool)
            H[i]=(M[:,copy]^flip[:,None])
    truth=[]
    for p in range(n):
        got=[]
        for c in(3,2,1,0):
            if r.random()>=share: continue
            L=int(r.uniform(*CLASSES[c])*1e6)
            while True:
                s=int(r.integers(1,LEN-L))
                if all(s+L+3e5<a or s>e+3e5 for a,e in got): break
            got.append((s,s+L)); truth.append((p,s,s+L,c))
            i,j=np.searchsorted(pos,[s,s+L]); H[i:j,2*p+1]=H[i:j,2*p]
    G=H[:,::2]+H[:,1::2]
    e=r.random(G.shape)<err; G=np.where(e,np.where(G==1,2*r.integers(0,2,G.shape),1),G).astype(np.int8)
    G[r.random(G.shape)<miss]=-1
    return pos,G,sorted(truth)
def write_vcf(path,pos,G,mode='all'):
    n=G.shape[1]; s=np.array(['0/0','0/1','1/1','./.'])
    with open(path,'w') as f:
        f.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="G">\n')
        f.write('\t'.join('#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT'.split()+[f'S{i:04d}' for i in range(n)])+'\n')
        for p,g in zip(pos,G):
            if mode=='carriers': g=np.where(g==0,-1,g)
            if (g>0).any(): f.write(f'chr1\t{p}\t.\tA\tG\t.\tPASS\t.\tGT\t'+'\t'.join(s[g])+'\n')
def score(runs,truth,minlen=1e6,n=None,cls=1):
    """runs: person,start,end; found/correct in %, by class, F ratio"""
    runs=[x for x in runs if x[2]-x[1]+1>=minlen]
    by={}
    for p,s,e in runs: by.setdefault(p,[]).append((s,e))
    ov=lambda p,s,e:sum(max(0,min(e,b)-max(s,a)) for a,b in by.get(p,[]))
    cov=np.zeros(4);tot=np.zeros(4);right=0
    for p,s,e,c in truth: o=ov(p,s,e);cov[c]+=o;tot[c]+=e-s;right+=o
    rep=sum(e-s for _,s,e in runs)
    m=tot>0
    c100=np.where(m,100*cov/np.maximum(tot,1),0)
    out=dict(found=100*cov[cls:].sum()/tot[cls:].sum(),correct=100*right/max(rep,1),cls=c100.round(1))
    if n:
        t=np.zeros(n);q=np.zeros(n)
        for p,s,e,c in truth:
            if c>=cls:t[p]+=(e-s)/LEN
        for p,s,e in runs:q[p]+=(e-s)/LEN
        out.update(F=(100*t.mean(),100*q.mean()),rmse=100*np.sqrt(((t-q)**2).mean()),r=np.corrcoef(t,q)[0,1])
    return out
def show(name,o): print(f"{name:34s} found {o['found']:5.1f} correct {o['correct']:5.1f} cls {o['cls']}"+(f" F {o['F'][0]:.2f}->{o['F'][1]:.2f} rmse {o['rmse']:.3f} r {o['r']:.4f}" if 'F' in o else ''),flush=True)
if __name__=='__main__':
    # roh_cohort.py write SEED SITES ERROR PEOPLE all|carriers VCF TRUTH ; roh_cohort.py score TRUTH RUNS (person start end, tab separated)
    import sys
    if sys.argv[1]=='write':
        seed,sites,n=int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[5])
        pos,G,truth=simulate(seed,sites=sites,err=float(sys.argv[4]),n=n)
        write_vcf(sys.argv[7],pos,G,sys.argv[6])
        with open(sys.argv[8],'w') as f:
            for p,s,e,c in truth: f.write(f'S{p:04d}\t{s}\t{e}\t{c}\n')
    else:
        truth=[(p,int(s),int(e),int(c)) for p,s,e,c in (l.split() for l in open(sys.argv[2]))]
        runs=[(p,int(s),int(e)) for p,s,e in (l.split() for l in open(sys.argv[3]))]
        show('runs from 1 Mb on',score(runs,truth))
