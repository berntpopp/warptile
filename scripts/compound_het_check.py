"""Independent check of `warptile compound-het`: random families, everything recomputed from the VCF.

    python3 scripts/compound_het_check.py WARPTILE FOLDER FIRST_SEED LAST_SEED [keep]

Builds one small store per seed in FOLDER. Definitions are those of docs/spec/compound-het.md. The last
line is the number of seeds with differences; the exit status is 1 if there are any."""
import random,subprocess,sys,os,shutil,itertools,collections,json
W=sys.argv[1]; D=sys.argv[2]; seeds=range(int(sys.argv[3]),int(sys.argv[4])); KEEP=len(sys.argv)>5
PROFILES=['clinical-dual','biobank-dual','locus-bcf','locus-gt']
IMP=['HIGH','MODERATE','LOW','MODIFIER']
def run(*c):
    x=subprocess.run([W,*c],capture_output=True,text=True)
    if x.returncode: raise SystemExit(' '.join(c)+'\n'+x.stderr[-1500:])
    return x
def trim(p,r,a):
    while len(r)>1 and len(a)>1 and r[-1]==a[-1]: r,a=r[:-1],a[:-1]
    while len(r)>1 and len(a)>1 and r[0]==a[0]: p,r,a=p+1,r[1:],a[1:]
    return p,r,a
def haploid(sex,c,p):
    if c=='chrX' and sex=='M' and not(10001<=p<=2781479 or 155701383<=p<=156030895): return True
    return False
def one(seed):
    R=random.Random(seed); t=f'{D}/{seed}'; shutil.rmtree(t,ignore_errors=True); os.makedirs(t)
    prof=R.choice(PROFILES); ps=R.random()<.6; single=R.random()<.35 ; hasgq=prof!='locus-gt' and R.random()<.5
    phased_p=R.choice([0,.3,.8,1]); table=R.random()<.3
    groups=R.random()<.4; words=ps and R.random()<.2
    # persons
    people=[]; ped={}
    for f in range(R.randint(1,2) if single else R.randint(4,14)):
        kind=R.choice(['trio','trio','quad','duo','one','absent'])
        fa,mo=f'F{f}',f'M{f}'
        kids=[f'K{f}'] + ([f'L{f}'] if kind=='quad' else [])
        if kind in('trio','quad'): people+=[(fa,'M'),(mo,'F')]; par=(fa,mo)
        elif kind=='duo':
            if R.random()<.5: people+=[(fa,'M')]; par=(fa,R.choice(['0','NOBODY']))
            else: people+=[(mo,'F')]; par=('0',mo)
        elif kind=='one': par=('0','0')
        else: par=('GONE1','GONE2')
        for k in kids: people.append((k,R.choice('MFMFU'))); ped[k]=par
    R.shuffle(people); names=[p[0] for p in people]; sex=dict(people)
    # sites
    recs=[]
    for c,start in (('chr1',5000),('chr1',400000),('chrX',2781300),('chrX',50000000),('chrM',300)):
        p=start
        for _ in range(R.randint(2,12)):
            p+=R.choice([1,1,2,3,10,45,60,200,70000 if c!='chrM' else 9])
            ref=''.join(R.choice('ACGT') for _ in range(R.choice([1,1,1,2,3,5])))
            alts=set()
            for _ in range(R.choice([1,1,1,2,3])):
                k=R.random(); o=[b for b in 'ACGT' if b!=ref[0]]
                if k<.5: a=R.choice(o)+ref[1:]
                elif k<.65: a=ref[0]+ref[1:][:0] if len(ref)>1 else ref+'T'*R.randint(1,2)
                elif k<.8: a=ref[0]+'G'*R.randint(1,3)+ref[1:]
                elif k<.9: a='*'
                else: a=''.join(R.choice('ACGT') for _ in ref)
                if a!=ref: alts.add(a)
            alts=sorted(alts)
            if set(alts)<={'*'}: alts=[R.choice([b for b in 'ACGT' if b!=ref[0]])+ref[1:]]
            R.shuffle(alts); recs.append((c,p,ref,alts))
    # an allele written twice, or two records whose trimmed alleles share a position, are not for here
    seen=set(); out=[]
    for r in recs:
        tr={(r[0],)+trim(r[1],r[2],a) for a in r[3] if a!='*'}
        ps_=({(x[0],x[1]) for x in tr}|{(r[0],r[1])})
        if ps_&seen: continue
        seen|=ps_; out.append(r)
    recs=sorted(out,key=lambda r:(['chr1','chrX','chrM'].index(r[0]),r[1]))
    # genotypes: strings per record per person
    freq={i:[R.choice([.05,.2,.4]) for _ in r[3]] for i,r in enumerate(recs)}
    G=[]
    for i,(c,p,ref,alts) in enumerate(recs):
        def hap():
            for a,f in enumerate(freq[i]):
                if R.random()<f: return a+1
            return 0
        H={n:[hap(),hap()] for n in names}
        for k,(fa,mo) in ped.items():
            h=[]
            for q in (fa,mo): h.append(R.choice(H[q]) if q in H else hap())
            if R.random()<.05: h[0]=hap()
            H[k]=h
        row={}
        for n in names:
            a,b=H[n]; hp=haploid(sex[n],c,p) or c=='chrM'
            if hp:
                k=R.random()
                g=[a] if k<.6 else [a,a] if k<.85 else [a,b] if k<.95 else [None,a] if c!='chrM' else [a]
                if n in ped and k<.6: g=[b]
            else:
                g=[a,b] if R.random()<.97 else [a]
                if R.random()<.05 and len(g)==2: g[R.randint(0,1)]=None
            if R.random()<.05: g=[None]*len(g)
            sep='|' if R.random()<phased_p else '/'
            if sep=='|' and R.random()<.5: g=g[::-1]
            q=R.choice(['.',5,12,19,20,25,29,30,60,99]) if hasgq else None
            s=R.choice(['.',str(recs[max(0,i-R.randint(0,2))][1]),'7']) if ps else None
            if words and s=='7': s='a:b'.replace(':','%3A') if R.random()<.5 else 'left'
            near=recs[max(0,i-R.randint(0,1))]
            pid=R.choice([f'{near[1]}_{near[2]}_{near[3][0].replace("*","A")}']*3+['x1','.']) if groups else '.'
            pgt=R.choice(['0|1','0|1','1|0','1|1','.']) if groups else '.'
            row[n]=(g,sep,s if sep=='|' else '.',q,pgt,pid)
        G.append(row)
    def cell(x):
        g,sep,s,q,pgt,pid=x
        v=[sep.join('.' if a is None else str(a) for a in g)]
        if hasgq: v.append(str(q))
        if groups: v+=[pgt,pid]
        if ps: v.append(s)
        return ':'.join(v)
    fmt='GT'+(':GQ' if hasgq else '')+(':PGT:PID' if groups else '')+(':PS' if ps else '')
    head='##fileformat=VCFv4.'+('2' if words else '3')+'\n##contig=<ID=chr1,length=248956422>\n##contig=<ID=chrX,length=156040895>\n##contig=<ID=chrM,length=16569>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'+('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n' if hasgq else '')+(f'##FORMAT=<ID=PS,Number=1,Type={"String" if words else "Integer"},Description="p">\n' if ps else '')+('##FORMAT=<ID=PGT,Number=1,Type=String,Description="h">\n##FORMAT=<ID=PID,Number=1,Type=String,Description="i">\n' if groups else '')
    def vcf(path,who,drop=0):
        with open(path,'w') as f:
            f.write(head+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(who)+'\n')
            for i,(c,p,ref,alts) in enumerate(recs):
                if drop and R.random()<drop and not any(d==c and j!=i and q<=p<q+len(r) for j,(d,q,r,_) in enumerate(recs)):  # a line that spans the site also tells the genotype
                    for n in who: G[i][n]=([None,None],'/','.',None,'.','.')
                    continue
                f.write(f'{c}\t{p}\t.\t{ref}\t{",".join(alts)}\t.\tPASS\t.\t{fmt}\t'+'\t'.join(cell(G[i][n]) for n in who)+'\n')
    st=t+'/s'; run('init','--plaintext','--store',st,'--coord-system','grch38','--profile',prof)
    if single:
        for i,n in enumerate(names):
            vcf(f'{t}/{n}.vcf',[n],.1)
            run('ingest','--plaintext','--store',st,'--input',f'{t}/{n}.vcf','--callset-id',str(i+1),'--subject-id',str(i+1),'--karyotype',{'M':'xy','F':'xx','U':'unknown'}[sex[n]])
    else:
        vcf(t+'/c.vcf',names)
        open(t+'/map.tsv','w').write('sample\tsubject_id\tsex\n'+''.join(f'{n}\t{i+1}\t{ {"U":"unknown"}.get(sex[n],sex[n])}\n' for i,n in enumerate(names)))
        run('ingest','--plaintext','--store',st,'--input',t+'/c.vcf','--samples',t+'/map.tsv',*(['--bulk-load'] if R.random()<.5 else []))
    # annotation: genes g0..g5 in blocks that overlap
    ann=collections.defaultdict(dict); rows=[]
    for i,(c,p,ref,alts) in enumerate(recs):
        for a in alts:
            if a=='*': continue
            base=0 if c=='chr1' else 3
            for g in R.sample(range(base,base+3),R.choice([0,1,1,2])):
                im=R.choice(IMP[:3]); 
                if R.random()<.6: im='HIGH'
                rows.append(f'{c}\t{p}\t{ref}\t{a}\tG{g}\tE{g}\t{im}\tx\n')
                if im in('HIGH','MODERATE'): ann[(c,)+trim(p,ref,a)][g]=1
    open(t+'/a.tsv','w').write('CHROM\tPOS\tREF\tALT\tGENE\tGENE_ID\tIMPACT\tCONSEQUENCE\n'+''.join(rows))
    if not rows: return 'no rows'
    run('annotate','--plaintext','--store',st,'--input',t+'/a.tsv')
    open(t+'/p.ped','w').write(''.join(f'f {k} {a} {b} 0 0\n' for k,(a,b) in ped.items()))
    if table:
        open(t+'/sam.tsv','w').write('sample\tfather\tmother\n'+''.join(f'{k}\t{a}\t{b}\n' for k,(a,b) in ped.items()))
        run('samples','--plaintext','--store',st,'--input',t+'/sam.tsv')
    mingq=R.choice([0,20,30]) if hasgq else 0
    only=R.sample(names,max(1,len(names)//2)) if R.random()<.3 else names
    o=['compound-het','--plaintext','--store',st,'--where','impact >= MODERATE','--out',t+'/o.tsv','--pairs',t+'/pairs.tsv','--genes',t+'/genes.tsv','--cis']
    if not table: o+=['--pedigree',t+'/p.ped']
    if mingq: o+=['--min-gq',str(mingq)]
    if only is not names: o+=['--samples',','.join(only)]
    x=run(*o); status=json.loads(x.stdout)
    # ---- expected
    def gt(i,n):
        g,sep,s,q=G[i][n][:4]
        if q not in(None,'.') and q<mingq: return [None]*len(g),sep,s
        return g,sep,s
    lines=prof in('clinical-dual','biobank-dual')
    def parent(i,k,n):
        if n not in names: return '?'
        g,_,_=gt(i,n)
        raw=G[i][n][0]; alts=recs[i][3]
        # the store keeps no quality of a genotype whose only ALT is `*`
        if None not in raw and '*' in alts and alts.index('*')+1 in raw and set(raw)<={0,alts.index('*')+1}: return 'no'
        c,p=recs[i][0],recs[i][1]
        if k in g:
            called=[a for a in g if a is not None]
            if haploid(sex[n],c,p): return 'all' if set(called)=={k} else 'has'
            if len(g)==1 or g==[k,k]: return 'all'
            return 'has'
        if None in g: return '?'
        return 'no'
    def origin(i,k,n):
        f,m=(parent(i,k,q) for q in ped.get(n,('0','0')))
        if f in('has','all') and m=='no' or f=='all' and m in('has','?'): return 'father'
        if m in('has','all') and f=='no' or m=='all' and f in('has','?'): return 'mother'
        return {('no','no'):'new',('has','has'):'either',('all','all'):'either',('no','?'):'not_father',('?','no'):'not_mother',('has','?'):'perhaps_father',('?','has'):'perhaps_mother',('?','?'):'het'}[f,m]
    persons={}; pairs={}; impossible=0
    for n in only:
        for g in range(6):
            hom=[];hemi=[];het=[]
            for i,(c,p,ref,alts) in enumerate(recs):
                if c=='chrM': continue
                v,sep,s=gt(i,n)
                for k,a in enumerate(alts,1):
                    if a=='*' or k not in v or g not in ann.get((c,)+trim(p,ref,a),{}): continue
                    al=trim(p,ref,a)
                    called=[x for x in v if x is not None]
                    if haploid(sex[n],c,p):
                        if set(called)=={k}: hemi.append((al,i,k))
                        else: impossible+=1
                    elif len(v)==1: hemi.append((al,i,k))
                    elif v==[k,k]: hom.append((al,i,k))
                    else:
                        ph=None
                        if sep=='|':
                            if not ps and not groups: ph=('all',v[0]==k)
                            elif lines: ph=(s if s not in(None,'.') else 'pid '+G[i][n][5] if G[i][n][5]!='.' else 'all',v[0]==k)
                        elif lines and groups and G[i][n][5]!='.' and G[i][n][4] in('0|1','1|0') and len(v)==2 and None not in v and 0 in v:
                            ph=('pid '+G[i][n][5],G[i][n][4]=='1|0')
                        star='*' in alts and alts.index('*')+1 in v
                        het.append(dict(al=al,i=i,k=k,o=origin(i,k,n),ph=ph,star=star))
            if not(hom or hemi or len(het)>1): continue
            side={}
            for h in het:
                if h['ph'] and h['o'] in('father','mother'):
                    x=h['o'] if h['ph'][1] else {'father':'mother','mother':'father'}[h['o']]
                    side.setdefault(h['ph'][0],set()).add(x)
            def sd(h):
                if h['o'] in('father','mother'): return h['o']
                if h['ph'] and len(side.get(h['ph'][0],()))==1:
                    x=next(iter(side[h['ph'][0]]))
                    return x if h['ph'][1] else {'father':'mother','mother':'father'}[x]
            def differ(a,b):
                (p1,r1,a1),(p2,r2,a2)=a['al'],b['al']
                def bases(p,r,a):
                    if len(r)!=len(a): 
                        # what is behind the shared start, as in `AT>GCC`
                        return {}
                    lo=0
                    while r[lo]==a[lo]: lo+=1
                    hi=len(r)
                    while r[hi-1]==a[hi-1]: hi-=1
                    return {p+j:a[j] for j in range(lo,hi)}
                x,y=bases(p1,r1,a1),bases(p2,r2,a2)
                if any(q in y and y[q]!=x[q] for q in x): return True
                for (p,r,al),other in ((a['al'],b),(b['al'],a)):
                    if other['star'] and len(al)==1 and len(r)>1 and r[0]==al and p<other['al'][0]<p+len(r): return True
                return False
            cnt=collections.Counter(); ev=set()
            het.sort(key=lambda h:h['al'][0])
            for a,b in itertools.combinations(het,2):
                if a['i']==b['i'] and lines or differ(a,b): r=('trans','genotype')
                elif a['o'] in('father','mother') and b['o'] in('father','mother'): r=('trans' if a['o']!=b['o'] else 'cis','parents')
                elif a['ph'] and b['ph'] and a['ph'][0]==b['ph'][0]: r=('trans' if a['ph'][1]!=b['ph'][1] else 'cis','phase')
                elif sd(a) and sd(b): r=('trans' if sd(a)!=sd(b) else 'cis','phase+parents')
                else: r=('possible','.')
                cnt[r[0]]+=1
                if r[0]=='trans': ev.add(r[1])
                pairs[(n,g,frozenset([a['al']+(a['o'],),b['al']+(b['o'],)]))]=r
            cl='hom' if hom else 'hemi' if hemi else 'trans' if cnt['trans'] else 'possible' if cnt['possible'] else 'cis'
            vs=frozenset([a[0]+('hom',) for a in hom]+[a[0]+('hemi',) for a in hemi]+[h['al']+(h['o'],) for h in het])
            persons[(n,g)]=(cl,frozenset(ev),len(hom),len(hemi),len(het),cnt['trans'],cnt['possible'],cnt['cis'],vs)
    got={}
    for l in list(open(t+'/o.tsv'))[1:]:
        f=l.rstrip('\n').split('\t')
        vs=[(int(v.split(':')[0]),*v.split(':')[1:]) for v in f[14].split(',')]
        assert int(f[4])==min(v[0] for v in vs) and int(f[5])==max(v[0] for v in vs)
        got[(f[0],int(f[1][1:]))]=(f[6],frozenset(f[7].split(','))-{'.'},*map(int,f[8:14]),frozenset(vs))
    gp={}
    for l in list(open(t+'/pairs.tsv'))[1:]:
        f=l.rstrip('\n').split('\t')
        gp[(f[0],int(f[1][1:]),frozenset([(int(f[4]),*f[5:8]),(int(f[8]),*f[9:12])]))]=(f[12],f[13])
    genes={}
    for l in list(open(t+'/genes.tsv'))[1:]:
        f=l.rstrip('\n').split('\t'); genes[int(f[0][1:])]=tuple(map(int,f[6:11]))
    eg={g:(len(only),*(sum(1 for (n,h),v in persons.items() if h==g and v[0]==c) for c in('hom','hemi','trans','possible'))) for g in genes}
    bad=[]
    for what,e,a in (('person',persons,got),('pair',pairs,gp),('gene',eg,genes)):
        for k in sorted(set(e)|set(a),key=str):
            if e.get(k)!=a.get(k): bad.append(f'{what} {k}\n   expected {e.get(k)}\n   got      {a.get(k)}')
    info=f'{prof} ps={ps} pid={groups} single={single} gq={mingq} n={len(names)} persons={len(persons)} pairs={len(pairs)} {dict(collections.Counter(v for v in pairs.values()))}'
    if bad: return f'BAD {info}\n'+'\n'.join(bad[:6])+f'\n{len(bad)} differences'
    if not KEEP: shutil.rmtree(t)
    return 'ok '+info
nbad=0
for s in seeds:
    r=one(s); nbad+=not r.startswith('ok')
    print(s,r,flush=True)
print('bad',nbad)
sys.exit(min(nbad,1))
