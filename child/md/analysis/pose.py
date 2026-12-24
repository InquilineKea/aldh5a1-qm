"""Substrate-pose retention per replica (site x seed), full production (not discarding 2 ns), -> analysis/pose_retention.md/.csv
bound = Cys340 SG - SSA aldehyde C <= 4.5 A.  t_exit = first production time at which the 100-ps running mean exceeds 5.0 A; returned = running mean later drops below 4.5 A again.
(never returns below 4.5 A afterwards in any replica where 'returned' is no)."""
import pandas as pd, numpy as np, glob, re, os
rows=[]
for f in sorted(glob.glob('analysis/out/*_site?.csv')):
    v,s,site=re.match(r'(\w+?)_s(\d)_site(\w)',os.path.basename(f)).groups(); d=pd.read_csv(f); x=d.d_SG_Cald.values
    rm=np.convolve(x,np.ones(10)/10,'valid'); ex=np.where(rm>5.0)[0]
    te=(ex[0]+10)*0.01 if len(ex) else np.nan
    ret=bool(len(ex) and (rm[ex[0]:]<4.5).any())
    rows.append(dict(variant=v,seed=int(s),site=site,length_ns=len(x)*0.01,d_start=x[:10].mean(),d_end=x[-100:].mean(),
        frac_bound_all=(x<=4.5).mean(),frac_bound_post2ns=(x[199:]<=4.5).mean(),t_exit_ns=te,returned='yes' if ret else ('no' if len(ex) else '-'),
        NAC_both_post2ns=d.NAC_both.values[199:].mean(),carboxylate_anchored_post2ns=((d[['d_COO_Arg213','d_COO_Arg334','d_COO_Ser498OG']].values[199:]<=3.5).any(1)).mean()))
R=pd.DataFrame(rows); R['o']=R.variant.map({'WT':0,'H180Y':1,'P182L':2}); R=R.sort_values(['o','seed','site']).drop(columns='o')
R.to_csv('analysis/pose_retention.csv',index=False,float_format='%.3f')
with open('analysis/pose_retention.md','w') as f:
    f.write('| variant | seed | site | length (ns) | SG-Cald first 100 ps (Å) | SG-Cald last 1 ns (Å) | fraction bound (≤4.5 Å), all | same, after 2 ns | exit time (ns) | returned | NAC_both after 2 ns | carboxylate anchored after 2 ns |\n|'+'---|'*12+'\n')
    for _,r in R.iterrows():
        te='never' if np.isnan(r.t_exit_ns) else ('<0.1 (left during equilibration)' if r.t_exit_ns<=0.105 else f'{r.t_exit_ns:.1f}')
        f.write(f'| {r.variant} | {r.seed} | {r.site} | {r.length_ns:.0f} | {r.d_start:.2f} | {r.d_end:.2f} | {r.frac_bound_all:.2f} | {r.frac_bound_post2ns:.2f} | {te} | {r.returned} | {r.NAC_both_post2ns:.3f} | {r.carboxylate_anchored_post2ns:.2f} |\n')
print(open('analysis/pose_retention.md').read())
