"""Summary statistics and WT-vs-variant noise test.  usage: summarize.py  -> analysis/summary_*.csv, analysis/RESULTS_tables.md
Window: production time >= 2 ns (frames 199..end).  Block SE: standard error of the mean of non-overlapping block means;
block length 2 ns for seed 1 (5 blocks over 2-12 ns) and 1 ns for seed 2 (3 blocks over 2-5 ns).
Replica = one active site (A or B) in one seed. Replica means are the samples for the WT-vs-variant comparison."""
import numpy as np, pandas as pd, glob, os, re
V=['WT','H180Y','P182L']; K=199
def stats(x,blk):
    nb=len(x)//blk; b=x[len(x)-nb*blk:].reshape(nb,blk).mean(1)
    return x.mean(), x.std(ddof=1), (b.std(ddof=1)/np.sqrt(nb) if nb>1 else np.nan), nb
rows=[]
for f in sorted(glob.glob('analysis/out/*_site?.csv'))+sorted(glob.glob('analysis/out/*_global.csv')):
    v,s,kind=re.match(r'(\w+?)_s(\d)_(\w+)\.csv',os.path.basename(f)).groups(); s=int(s)
    df=pd.read_csv(f).iloc[K:]; blk=200 if s==1 else 100
    for c in df.columns[1:]:
        if c=='Cys340_chi1': continue   # circular quantity; rotamer populations are summarised instead
        if kind=='global':
            m=re.match(r'(.*)_([AB])$',c) or re.match(r'(ncont_18[02])([AB])_partner',c)
            met,rep=(m.group(1),m.group(2)) if m else (c,'dimer')
            if met.startswith('ncont'): met+='_partner'
        else: met,rep=c,kind[-1]
        mu,sd,se,nb=stats(df[c].values.astype(float),blk)
        rows.append(dict(variant=v,seed=s,site=rep,metric=met,mean=mu,sd=sd,block_se=se,n_blocks=nb,block_ns=blk*0.01,n_frames=len(df)))
for f in sorted(glob.glob('analysis/out/*_rmsf.csv')):
    v,s=re.match(r'(\w+?)_s(\d)_rmsf',os.path.basename(f)).groups(); df=pd.read_csv(f)
    for cl,g in df.groupby('chain'):
        for nm,sel in (('rmsf_CA_all',g.resSeq>0),('rmsf_CA_170_190',g.resSeq.between(170,190)),('rmsf_CA_335_345',g.resSeq.between(335,345)),('rmsf_CA_495_505',g.resSeq.between(495,505))):
            rows.append(dict(variant=v,seed=int(s),site=cl,metric=nm,mean=g.rmsf_CA[sel].mean(),sd=np.nan,block_se=np.nan,n_blocks=1,block_ns=np.nan,n_frames=np.nan))
R=pd.DataFrame(rows); R.to_csv('analysis/summary_per_site.csv',index=False,float_format='%.4f')
order=list(dict.fromkeys(R.metric))
# comparison
cmp=[]
for met in order:
    w=R[(R.metric==met)&(R.variant=='WT')]
    for v in V[1:]:
        x=R[(R.metric==met)&(R.variant==v)]
        if len(x)<2 or len(w)<2: continue
        d=x['mean'].mean()-w['mean'].mean()
        se_rep=np.sqrt(x['mean'].var(ddof=1)/len(x)+w['mean'].var(ddof=1)/len(w))
        se_blk=np.sqrt((x.block_se**2).mean()/len(x)+(w.block_se**2).mean()/len(w)) if x.block_se.notna().any() else np.nan
        noise=np.nanmax([se_rep,se_blk]); sep=(x['mean'].min()>w['mean'].max()) or (x['mean'].max()<w['mean'].min())
        cmp.append(dict(metric=met,variant=v,WT_mean=w['mean'].mean(),WT_min=w['mean'].min(),WT_max=w['mean'].max(),var_mean=x['mean'].mean(),var_min=x['mean'].min(),var_max=x['mean'].max(),
                        delta=d,se_replicas=se_rep,se_blocks=se_blk,ratio=abs(d)/noise if noise>0 else np.nan,ranges_separated=sep,
                        verdict='EXCEEDS noise' if (sep and noise>0 and abs(d)>3*noise) else ('borderline' if (sep and noise>0 and abs(d)>2*noise) else 'within noise'),n_WT=len(w),n_var=len(x)))
C=pd.DataFrame(cmp); C.to_csv('analysis/summary_comparison.csv',index=False,float_format='%.4f')
with open('analysis/RESULTS_tables.md','w') as f:
    f.write('## Table 1. Per-replica values: mean ± SD [block SE]\n\nColumns are variant / seed / site. Seed 1: 2-12 ns, 2-ns blocks (n=5). Seed 2: 2-5 ns, 1-ns blocks (n=3). RMSF rows are single values (Å).\n\n')
    cols=[(v,s,si) for v in V for s in sorted(R.seed.unique()) for si in 'AB' if len(R[(R.variant==v)&(R.seed==s)&(R.site==si)])]
    f.write('| metric | '+' | '.join(f'{v} s{s} {si}' for v,s,si in cols)+' |\n|'+'---|'*(len(cols)+1)+'\n')
    for met in order:
        cells=[]
        for v,s,si in cols:
            r=R[(R.variant==v)&(R.seed==s)&(R.site==si)&(R.metric==met)]
            if not len(r): cells.append('-'); continue
            r=r.iloc[0]; cells.append(f'{r["mean"]:.2f}' if np.isnan(r.sd) else f'{r["mean"]:.2f} ± {r.sd:.2f} [{r.block_se:.2f}]')
        if any(c!='-' for c in cells): f.write(f'| {met} | '+' | '.join(cells)+' |\n')
    dm=R[R.site=='dimer']
    if len(dm):
        f.write('\n## Table 1b. Whole-dimer backbone RMSD (Å): mean ± SD [block SE]\n\n| variant | seed | rmsd_bb_dimer |\n|---|---|---|\n')
        for _,r in dm.iterrows(): f.write(f'| {r.variant} | {r.seed} | {r["mean"]:.2f} ± {r.sd:.2f} [{r.block_se:.2f}] |\n')
    f.write('\n## Table 2. WT vs variant (replica = site x seed)\n\ndelta = variant mean of replica means - WT mean of replica means. se_rep = SE of delta from the replica-to-replica scatter (site-to-site and seed-to-seed); se_blk = SE from within-replica block averaging. ratio = |delta| / max(se_rep, se_blk). "EXCEEDS noise": replica ranges do not overlap AND ratio > 3; "borderline": ranges do not overlap and ratio 2-3.\n\n')
    f.write('| metric | variant | WT mean (min..max) | variant mean (min..max) | delta | se_rep | se_blk | ratio | verdict |\n|---|---|---|---|---|---|---|---|---|\n')
    for _,r in C.iterrows():
        f.write(f'| {r.metric} | {r.variant} | {r.WT_mean:.2f} ({r.WT_min:.2f}..{r.WT_max:.2f}) | {r.var_mean:.2f} ({r.var_min:.2f}..{r.var_max:.2f}) | {r.delta:+.2f} | {r.se_replicas:.2f} | {r.se_blocks:.2f} | {r.ratio:.1f} | {r.verdict} |\n')
print(C[C.verdict!='within noise'][['metric','variant','WT_mean','var_mean','delta','ratio','verdict']].to_string())
