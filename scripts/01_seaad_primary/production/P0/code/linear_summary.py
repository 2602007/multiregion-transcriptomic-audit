from base import *
d=tab(R/'linear_draws.tsv');u=[]
for model,g in d.groupby('model'):
 f=g.query('draw>0');s=g.iloc[0]
 u.append([model,s.events,s.overlap,f.valid.min(),*np.quantile(f.events,[.025,.5,.975]),f.events.max(),(f.events>=s.events).sum(),f.MAE.mean(),f.signed_bias.mean()])
put(pd.DataFrame(u,columns='model observed overlap valid_min q025 median q975 max ge mae signed_bias'.split()),'linear_summary')
