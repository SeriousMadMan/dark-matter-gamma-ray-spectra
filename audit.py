from pathlib import Path
import numpy as np,pandas as pd,json,hashlib
P=Path(__file__).resolve().parent; D=P/'data'; rows=[]
for f in sorted(D.glob('covariance_*.npz')):
 stem=f.stem.removeprefix('covariance_'); a=np.load(f); c=a['gamma_spectrum']; s=pd.read_csv(D/f'spectrum_{stem}.csv'); cum=pd.read_csv(D/f'cumulative_{stem}.csv'); d=json.loads((D/f'diagnostic_{stem}.json').read_text()); w=np.triu(np.ones((70,70)))*.1
 se=float(np.max(abs(np.sqrt(np.maximum(c.diagonal(),0))-s.error_gamma))); eig=float(np.linalg.eigvalsh(c).min()); ce=float(np.max(abs(np.sqrt(np.maximum(np.diag(w@c@w.T),0))-cum.error_gamma))); assert se<1e-10 and eig>-1e-10 and ce<1e-10; assert d['expected']==d['events'] and d['end_marker']; assert not any(d[k] for k in ['missing_weights','nonpositive_weights','variable_weights','events_energy_error_gt_1e_5']); rows.append([stem,d['events'],se,eig,ce,d['max_relative_energy_error'],d['underflow']['gamma']])
assert len(rows)==11 and sum(x[1] for x in rows)==1750000
pd.DataFrame(rows,columns='sample events max_diagonal_error min_eigenvalue max_cumulative_error max_relative_energy_error gamma_underflow'.split()).to_csv(P/'audit.csv',index=False)
print('All 11 summaries passed; event count:',sum(x[1] for x in rows))
