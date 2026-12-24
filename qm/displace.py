"""usage: displace.py TS.opt.xyz OUTPREFIX [amp=0.25]  -> OUTPREFIX.fwd0.xyz / .rev0.xyz displaced +/- amp A (norm) along the lowest
(imaginary) mode stored by run_freq.py (mass-weighted eigenvector over non-frozen atoms), for endpoint relaxations."""
import sys; sys.path.insert(0,'qm'); from common import *
at,m=load(sys.argv[1]); amp=float(sys.argv[3]) if len(sys.argv)>3 else 0.25
act=[i for i in range(len(at)) if i not in set(m['frozen'])]; Z={s:elements.MASSES[elements.charge(s)] for s,_ in at}
mode=np.array(m['imag_mode']).reshape(-1,3); dv=mode/np.sqrt(np.array([Z[at[i][0]] for i in act]))[:,None]; dv/=np.linalg.norm(dv)
mm={k:v for k,v in m.items() if k not in('energy','converged','wall_s','freqs_cm1','imag_mode','zpe','gcorr_vib','n_imag','lowest','freq_wall_s','ts_optimizer','ts_final_gmax','ts_final_grms','ts_steps')}
for sgn,nm in((1,'fwd'),(-1,'rev')):
    g=[(s,x.copy()) for s,x in at]
    for k,i in enumerate(act): g[i]=(g[i][0],g[i][1]+sgn*amp*dv[k])
    save(f'{sys.argv[2]}.{nm}0.xyz',g,mm,f'{nm} displaced {amp} A along imaginary mode of {sys.argv[1]}')
o=np.argsort(-np.linalg.norm(dv,axis=1))[:6]; print('largest mode amplitudes:',[(m['labels'][act[i]],round(float(np.linalg.norm(dv[i])),2)) for i in o])
