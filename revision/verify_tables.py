"""Verify Tables S19-S21 using only archived inputs."""
from pathlib import Path
import csv, collections
import numpy as np
from TOLERANCE_SENSITIVITY_CODE import compare
root=Path(__file__).resolve().parent
def rows(name):
    with open(root/name, encoding='utf8') as f:
        return list(csv.reader(f))[1:]
def check(x,y):
    np.testing.assert_allclose(np.array(x,float),np.array(y,float),rtol=1e-12,atol=1e-15)
counts=rows('sampling_counts.csv')
joint=[(r[1].split('|'),np.array(r[2:],int)) for r in counts if r[0]=='joint']
n=np.sum([v for k,v in joint],axis=0)
check(n,[32969,31971,400,318])
assert [sum(v[i]>0 for k,v in joint) for i in (1,2)]==[254,125]
labels=['Length (bp)','Repeat','Discovery AF','RefSeq TSS (bp)']
for title,category,*expected in rows('S19_categories.csv'):
    a=sum(v for k,v in joint if k[labels.index(title)]==category)
    pct=100*a/n
    check([z for i in range(4) for z in (a[i],pct[i],0,n[i])]+list(abs(np.diff(pct))),expected)
for title,pop,*expected in rows('S19_continuous.csv'):
    key=['length',None,'SV_frequency','distance_to_TSS'][labels.index(title)]
    i=['Catalogue','Pool','Core','Scorable'].index(pop)
    values=np.concatenate([np.repeat(float(r[1]),int(r[i+2])) for r in counts if r[0]==key])
    check([len(values),n[i]-len(values),*np.quantile(values,[0,.25,.5,.75,1])],expected)
sets={}
for stage,*expected in rows('S20_summary.csv'):
    group=[r for r in rows('S20_loci.csv') if r[0]==stage]
    keep={r[1] for r in group if r[4]=='Available'}
    ids={r[1] for r in group}
    assert len(ids)==len(group) and all(r[2]==r[3]==expected[-1] for r in group)
    check([len(ids),len(keep),sum(r[5]=='NO_COMMON_EXON' for r in group),0],expected[:-1])
    sets[stage]=(ids,keep)
a,b,c=[sets[k] for k in ('PLACEMENT','ENSEMBLE','CONTEXT')]
assert a[0]==b[0]==c[0] and a[0]<=sets['GLOBAL_CORE'][0]
assert collections.Counter(tuple(int(i in s[1]) for s in (a,b,c)) for i in a[0])=={tuple(map(int,r[:3])):int(r[3]) for r in rows('S20_overlap.csv')}
path=root.parent/'source_data/core400_complete.tsv'
with open(path) as f:
    records=list(csv.DictReader(f,delimiter='\t'))
assert {r['OFFREF_ID'] for r in records}==sets['GLOBAL_CORE'][0]
assert {r['OFFREF_ID'] for r in records if all(r[m+'_TIER1_EXACT'] not in ('NA','') for m in ('AlphaGenome','Borzoi'))}==sets['GLOBAL_CORE'][1]
for result,target in zip(compare(path)[1:],rows('S21_tolerance.csv')):
    check(result[1:],target[1:])
    print(result[0],result[7], '/',result[6])
print('Verified S19, S20 and S21')

