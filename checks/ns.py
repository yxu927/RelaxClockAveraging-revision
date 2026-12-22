import sys,zipfile,re,xml.etree.ElementTree as ET, numpy as np
# usage: ns.py <path-to-ns_clock.xlsx>
z=zipfile.ZipFile(sys.argv[1]); M='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
ss=[''.join(t.text or '' for t in si.iter(M+'t')) for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
def sheet(n):
    out=[]
    for r in ET.fromstring(z.read(n)).iter(M+'row'):
        row={}
        for c in r.iter(M+'c'):
            v=c.find(M+'v')
            if v is not None: row[re.match('[A-Z]+',c.get('r')).group(0)]=ss[int(v.text)] if c.get('t')=='s' else v.text
        out.append(row)
    hdr=out[0]; return [{hdr[k]:v for k,v in r.items() if k in hdr} for r in out[1:]]
rows=sheet('xl/worksheets/sheet3.xml')
for s in ['30p_5000','1600p_20000','1600p_50000']:
    R=[r for r in rows if r['setting_short']==s]
    P=np.array([[float(r['posterior_model_probability_'+m]) for m in ('strict','ucln','auto')] for r in R])
    Z=np.array([[float(r['logZ_'+m]) for m in ('strict','ucln','auto')] for r in R])
    best=[r['best_model'] for r in R]
    print(s,'n=%d'%len(R),'P mean',P.mean(0).round(3),'sd',P.std(0,ddof=1).round(3),'range strict %.3f-%.3f'%(P[:,0].min(),P[:,0].max()))
    print('   logZ mean',Z.mean(0).round(2),'sd',Z.std(0,ddof=1).round(3),'| first: strict %d ucln %d auto %d'%tuple(best.count(m) for m in ('strict','ucln','auto')),'| order S>UC>AC in %d'%((Z[:,0]>Z[:,1])&(Z[:,1]>Z[:,2])).sum())
    mz=Z.mean(0); pm=np.exp(mz-mz.max()); print('   P from mean logZ',(pm/pm.sum()).round(3))
