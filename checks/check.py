import sys,re,glob,os
import numpy as np
class DF:
    def __init__(s,cols,a): s.columns=cols; s.a=a
    def __len__(s): return len(s.a)
    def __getitem__(s,c): return s.a[:,s.columns.index(c)]
# usage: check.py <unzipped-logs-dir> <d4|rbcl|rsv|h3n2> <path-to-mixture_data/real>
X=sys.argv[1]; D=sys.argv[3]
def load(f,burn=0.1):
    rows=[];cols=None
    for l in open(f):
        if l.startswith('#') or not l.strip(): continue
        t=l.rstrip('\n').split('\t')
        if cols is None: cols=[c for c in t if c!='']; keep=[i for i,c in enumerate(cols) if not re.match(r'(rates?|r|branchRates?|uRates|acRates|rawRates?)[.\[]',c) ]; continue
        try: rows.append([float(t[i]) if t[i] not in ('','true','false') else (1.0 if t[i]=='true' else 0.0) for i in keep])
        except (ValueError,IndexError): continue
    a=np.array(rows); return DF([cols[i] for i in keep],a[int(len(a)*burn):])
def col(df,pat):
    c=[c for c in df.columns if re.search(pat,c)]
    assert len(c)==1,(pat,c); return df[c[0]]
def hpd(x,w=None,p=0.95):
    x=np.asarray(x); o=np.argsort(x); x=x[o]
    w=np.ones(len(x)) if w is None else np.asarray(w)[o]; cw=np.cumsum(w)/w.sum()
    best=(np.inf,0,0); j=0
    lo=np.concatenate([[0],cw[:-1]])
    for i in range(len(x)):
        while j<len(x)-1 and cw[j]-lo[i]<p: j+=1
        if cw[j]-lo[i]>=p and x[j]-x[i]<best[0]: best=(x[j]-x[i],x[i],x[j])
    return best[1],best[2]
def wq(x,w,q=0.5):
    o=np.argsort(x); cw=np.cumsum(np.asarray(w)[o])/np.sum(w); return np.asarray(x)[o][np.searchsorted(cw,q)]
def probs(df):
    return [col(df,r'pStrict$').mean(),col(df,r'pRelaxUC$').mean(),col(df,r'pRelaxAC$').mean()]
def ess(x):
    x=np.asarray(x,float)-np.mean(x); n=len(x)
    if x.std()==0: return float('nan')
    f=np.fft.rfft(x,2*n); ac=np.fft.irfft(f*np.conj(f))[:n]; ac/=ac[0]
    s=0
    for k in range(1,n-1,2):
        t=ac[k]+ac[k+1]
        if t<0: break
        s+=t
    return n/(1+2*s)
which=sys.argv[2]
if which=='d4':
    df=load(f'{D}/D4/mixture/D4.log'); print('D4.log n=%d'%len(df),'P(S,UC,AC)=%.3f %.3f %.3f'%tuple(probs(df)),'ESS pStrict %.0f'%ess(col(df,'pStrict$')), 'i_relax freq %.3f'%col(df,'^i_relax$').mean())
    print('  clockRate mean %.3e  height mean %.2f'%(col(df,'^clockRate$').mean(),col(df,'^Tree.height$').mean()))
    R=[]
    for i in range(20):
        d=load(f'{X}/d4/mixture-{i}.log'); p=probs(d); R.append(p); print('  rep %2d n=%d  %.3f %.3f %.3f  last sample %d'%(i,len(d),*p,d['Sample'][-1]))
    R=np.array(R); print('reps mean',R.mean(0).round(3),'sd',R.std(0,ddof=1).round(3),'min',R.min(0).round(3),'max',R.max(0).round(3)); print('strict ranked first in',(R.argmax(1)==0).sum(),'of 20; order S>UC>AC in',((R[:,0]>R[:,1])&(R[:,1]>R[:,2])).sum())
if which=='rbcl':
    for f in ['31rbcl.log','31rbcl_OBAMA.log']:
        df=load(f'{D}/rbcl/{f}'); print(f,'n=%d'%len(df),'P(S,UC,AC)= %.3g %.3f %.3f'%tuple(probs(df)),'ESS pUC %.0f'%ess(col(df,'pRelaxUC$')),'i_relax mean %.3f'%col(df,'^i_relax$').mean(), 'height mean %.3f TL mean %.3f'%(col(df,'^Tree.height$').mean(),col(df,'^Tree.treeLength$').mean()))
if which=='rsv':
    df=load(f'{D}/RSV2/RSV2mixture.log'); print('RSV n=%d'%len(df),'P(S,UC,AC)= %.3g %.4f %.4g'%tuple(probs(df)))
    r=col(df,'^clockRate$'); h=col(df,'^Tree.height$'); s=col(df,'^ucldStdev$'); w=col(df,'pRelaxUC$')
    print('  rate mean %.3e HPD %.3e %.3e'%(r.mean(),*hpd(r))); print('  height mean %.1f HPD %.1f %.1f -> root date %.1f (%.1f, %.1f)'%(h.mean(),*hpd(h),2002-h.mean(),2002-hpd(h)[1],2002-hpd(h)[0]))
    print('  ucldStdev weighted mean %.3f, weighted HPD %.2f %.2f; unweighted mean %.3f HPD %.2f %.2f'%(np.average(s,weights=w),*hpd(s,w),s.mean(),*hpd(s)))
if which=='h3n2':
    df=load(f'{X}/h3n2/H3N2_245.log'); print('cols:',[c for c in df.columns if not re.search(r'h3n2_with_type|rates?\.|^r\.',c)][:60])
    P=probs(df); print('H3N2 n=%d'%len(df),'P(S,UC,AC)= %.3f %.3f %.3f'%tuple(P),'ESS pS %.0f pUC %.0f'%(ess(col(df,'pStrict$')),ess(col(df,'pRelaxUC$'))))
    h=col(df,'^treeHeight'); print('  root age median %.3f HPD %.2f %.2f'%(np.median(h),*hpd(h)))
    for k in range(3):
        x=col(df,r'\.popSize_%d$'%k); print('  popSize_%d median %.2f HPD %.2f %.2f'%(k,np.median(x),*hpd(x)))
    rc=[c for c in df.columns if re.search(r'(?i)clockrate|meanrate|rate\.mean|mu',c) and 'rateMatrix' not in c]; print('  rate-like cols',rc)
    for c in rc:
        x=df[c]; print('  %s median %.4e HPD %.3e %.3e'%(c,np.median(x),*hpd(x)))
        for nm,pat in [('S','pStrict$'),('UC','pRelaxUC$'),('AC','pRelaxAC$')]:
            w=col(df,pat); print('     | %s: w.mean %.3e w.median %.3e wHPD %.3e %.3e'%(nm,np.average(x,weights=w),wq(x,w),*hpd(x,w)))
