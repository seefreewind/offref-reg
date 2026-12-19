from pathlib import Path
import numpy as np,csv,json,sys
from scipy.stats import spearmanr,rankdata
def compare(path):
 rows=list(csv.DictReader(open(path),delimiter='\t'))
 a,b=np.array([[float('nan' if r[m+'_TIER1_EXACT'] in ('','NA') else r[m+'_TIER1_EXACT'])for m in ('AlphaGenome','Borzoi')]for r in rows]).T
 g=np.isfinite(a)&np.isfinite(b);a,b=a[g],b[g];assert len(a)==318
 out=[['Rule','Cutoff AG','Cutoff Borzoi','AG excluded','Borzoi excluded','Either excluded','Sign N','Same sign','Fraction','Lower','Upper','Rank N','Spearman rho','Lower','Upper']]
 for t in (0,1e-8):
  def score(x,y):
   keep=(abs(x)>t)&(abs(y)>t)
   return keep.sum(-1),((np.sign(x)==np.sign(y))&keep).sum(-1)
  n,k=score(a,b);rng=np.random.default_rng(20261011);s=[];r=[]
  for i in range(20):
   ix=rng.integers(0,len(a),(500,len(a)));x,y=a[ix],b[ix];nn,kk=score(x,y);s.extend(kk/nn)
   x,y=[rankdata(v,axis=1)-(len(a)+1)/2 for v in (x,y)]
   r.extend((x*y).sum(1)/np.sqrt((x*x).sum(1)*(y*y).sum(1)))
  out.append(['Primary exact zero' if not t else 'Retrospective sensitivity analysis using the earlier protocol tolerance',t,t,int(sum(abs(a)<=t)),int(sum(abs(b)<=t)),int(len(a)-n),int(n),int(k),k/n,*np.quantile(s,[.025,.975]),len(a),spearmanr(a,b).statistic,*np.quantile(r,[.025,.975])])
 return out
if __name__=='__main__':print(json.dumps(compare(sys.argv[1])))
