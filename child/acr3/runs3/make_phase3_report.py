"""Regenerate phase-3 tables and audit using existing outputs only; no GPU work."""
import json, hashlib, math, datetime
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
R=ROOT/'runs3'
K=627.509
XC=['b3lyp-d3bj','pbe0-d3bj','wb97x-d3bj','m062x']
rows=[
 ('RC (reference)','CRO_RC2','Frequency-confirmed minimum'),
 ('RC-original','CRO_RC','Methyl saddle; superseded by RC2'),
 ('RC-M','CRO_14.TS2m','Converged reactant endpoint; no Hessian'),
 ('TS-M','CRO_14.TS2','Converged, one Michael mode, both endpoints connected'),
 ('ENOL','CRO_14.TS2p','Frequency-confirmed Michael adduct'),
 ('RC-R','CRO_HT.TS2p','Converged reactant endpoint; no Hessian'),
 ('HT candidate 1','CRO_HT.TS','Two imaginary modes; not validated'),
 ('HT candidate 2','CRO_HT.TS2','Two imaginary modes; not validated'),
 ('THIOESTER + NADH','CRO_HT.TS2m','Frequency-confirmed product minimum'),
 ('THA constrained','CRO_THAcR','S-C1 fixed at 1.95 Angstrom; not stationary'),
 ('THA free endpoint','CRO_THA','Dissociated to reactant; no Hessian'),
 ('Michael constrained guess','CRO_14.relax','S-C3 fixed at 2.375 Angstrom; not stationary'),
 ('HT constrained guess','CRO_HT.relaxR','H-C4N 1.399, C1-H 1.281 Angstrom fixed; opt not converged')]
def read(tag,folder='runs3'):
 p=ROOT/folder/(tag+'.opt.json'); m=json.loads(p.read_text())
 sp=p.with_name(tag+'.opt.sp.json'); m['single_points']=json.loads(sp.read_text()) if sp.exists() else {}
 a=p.with_suffix('.xyz').read_text().splitlines(); X=np.array([l.split()[1:4] for l in a[2:2+int(a[0])]],float)
 L=m['labels']; res='CRO' if any(l.startswith('CRO:') for l in L) else 'ACR'
 pairs=[('CYS340:SG',res+':C1'),('CYS340:SG',res+':C3'),('CYS340:SG','NAD:C4N'),(res+':C1-H','NAD:C4N'),(res+':C1',res+':O1'),(res+':O1','ASN205:ND2'),(res+':O1','CYS340:N')]
 m['distances_A']=[float(np.linalg.norm(X[L.index(a)]-X[L.index(b)])) for a,b in pairs]
 m['file']=str(p.relative_to(ROOT)).replace('.json','.xyz'); return m
D={t:read(t) for _,t,_ in rows}; ref=D['CRO_RC2']
def de(m,k='energy',r=ref):
 return (m[k]-r[k])*K

def table(headers,data):
 return '\n'.join(['| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']+['| '+' | '.join(map(str,row))+' |' for row in data])+'\n'
def fm(v,n=2):return f'{v:.{n}f}'
def relcorr(m,k):return fm((m['energy']+m[k]-ref['energy']-ref[k])*K) if k in m else 'n/a'
B=[]
B.append('''# Phase 3: crotonaldehyde versus acrolein in the ALDH5A1 S cluster

## Scope and conclusion
Crotonaldehyde (trans-2-butenal, CRO) was built by extending the existing acrolein stationary-point guesses with `qm/build_enal.py`, without new relaxed scans. The 56-atom acrolein model becomes a **59-atom** crotonaldehyde cluster. All phase-3 numerical outputs are in `runs3/`; earlier phases are retained for comparison.

**The Michael TS passes the optimization, single intended imaginary-mode, and displaced-endpoint connectivity tests.** Its product endpoint is frequency-confirmed; its reactant endpoint is optimized but has no fresh Hessian. **The hydride candidate is not a validated TS:** both refinements retain a second imaginary mode. Its negative displacement nevertheless reaches a frequency-confirmed thioester + NADH-model minimum. Its energies must not be used as established activation barriers.

The Michael energy relative to the lowest frequency-confirmed reactant is higher for crotonaldehyde than acrolein at all five tested energy levels. The enolate adduct is also less favorable. This is a modeled-cluster trend, not a prediction of human inhibition potency or turnover.

## Evidence and model provenance
- Experimental structural anchor: human ALDH5A1 C340A + SSA structure 2W8Q. Cys340 SG was restored from reduced WT 2W8O.
- Modeled elements: NAD+ nicotinamide placement was transplanted from human ALDH2 1O04 because 2W8R resolves only ADP. Glu306 uses an ALDH2 Glu268-like rotamer. The cofactor is truncated to an N-methyl-nicotinamide model; neither enal pose is experimental.
- The reactive-pose acrolein inputs were generated in phase 2 by staged restrained xTB as starting guesses, then DFT. The phase-3 chemistry calculations are DFT, not xTB.
- Rodent observations supplied by the parent: rat SSADH acrolein irreversible inhibition around 15 micromolar; crotonaldehyde and trans-2-hexenal did not inhibit at 100 micromolar in that assay; trans-2-hexenal is oxidized. These are not human ALDH5A1 kinetic data and were not independently re-reviewed here.
- No docking/pose construction is taken as evidence of turnover. Covalent-adduct formation alone does not establish irreversibility; protonation, reversal, downstream steps, accessibility, and kinetics remain unresolved.

## Methods and validation
- Closed-shell charge-zero cluster: Cys340 thiolate, Glu306 acid, NAD+ model, Asn205 and Cys340 backbone NH; 11 cap atoms frozen. The S cluster does not include a catalytic-water hydrolysis network or Cys342, and cannot assess those parts of the overarching study.
- Geometry and frequencies: B3LYP-D3BJ/def2-SVP, density fitting, C-PCM dielectric 4.0, SCF tolerance 1e-8 Eh; grids (75,302). No concurrent GPU calculations.
- Single points: B3LYP-D3BJ, PBE0-D3BJ, wB97X-D3BJ and M06-2X/def2-TZVP, same PCM, grids (99,590). All 28 SCFs converged. These are single-point sensitivities, not reoptimized geometries at each functional.
- All final frequencies used fresh-process analytic GPU4PySCF PCM Hessians with cuTENSOR and the preserved low-memory PCM patch in `patches/`. No finite-difference fallback was needed in phase 3. Full Cartesian Hessians are saved; frequency analysis retains only the 144 active Cartesian coordinates.
- ZPE and Gvib are in Eh, from positive modes only; Gvib is a 298.15 K vibrational-only correction with a 100 cm-1 quasi-harmonic floor. Imaginary modes are excluded, not converted to positive values. These are not full solution free energies.
- `n_imag` counts modes below -20 cm-1. Raw lowest four frequencies and **all** negative frequencies are shown separately, including those above that cutoff.
- Default minima use inherited GAU_LOOSE gradient criteria, energy 1e-5 Eh and displacement RMS/max 0.012/0.024 Angstrom. RC2 cleanup and constrained HT-guess relaxation use `runs3/run_min.py`: GAU gradients, energy 1e-6, displacement 0.003/0.006 Angstrom.
- TS refinement uses `runs3/run_ts_resume.py`, a checkpoint-enabled copy of `qm/run_ts_cart.py` (active Cartesian P-RFO/Bofill). Force criteria: max 4.5e-4 and RMS 3.0e-4 Eh/Bohr. An inherited/padded Hessian is only an optimizer guess, never final TS evidence. Optimizer Hessian eigenvalue counts do not replace fresh mass-weighted vibrational analysis.
- Displaced endpoint starts use +/-0.20 Angstrom maximum atomic displacement along the principal imaginary mode, then free optimization of non-frozen atoms. This tests endpoint connectivity, not a full IRC.
- PySCF prints an unspecified-eps_optical warning (default 1.78); the runs use the same default ground-state C-PCM configuration as prior phases, not a newly tuned optical solvent model. Exact code and logs are included.

## Reference and construction
Every CRO relative energy uses `runs3/CRO_RC2.opt.xyz`, the lowest frequency-confirmed CRO reactant found, at the same electronic method for each single-point comparison. No cross-stoichiometry absolute-energy subtraction is made. Acrolein uses `runs/ACR_12_free.opt.xyz`, as in the accepted phase-2 report.

The original CRO reactant optimization was not repeated: its fresh Hessian revealed a methyl instability, then a displaced cleanup produced the distinct RC2 calculation. RC2 retains the trans C1-C2-C3-C4 geometry (178.08 degrees; initial reactant 177.36 degrees). Constrained starting guesses came from acrolein RC-12, TS-M, TS-HT2, and THA-Rc respectively. Methyl rotations are starting-guess repairs, not independently sampled conformational ensembles.
''')
B.append('## Complete phase-3 energy table\nAll relative energies are kcal/mol; absolute energy, ZPE and Gvib are Eh. Corrections for nonstationary or higher-order saddle points are diagnostic only.\n')
data=[]
for label,tag,status in rows:
 m=D[tag];data.append([label,tag+'.opt.xyz',fm(m['energy'],10),fm(de(m)),fm(m['zpe'],8) if 'zpe'in m else 'n/a',fm(m['gcorr_vib'],8) if 'gcorr_vib'in m else 'n/a',relcorr(m,'zpe'),relcorr(m,'gcorr_vib')])
B.append(table(['Structure','File in runs3','E / Eh','dE','ZPE / Eh','Gvib / Eh','d(E+ZPE)','d(E+Gvib)'],data))
B.append('## Frequencies and status\nNegative signs denote imaginary frequencies; n/a means not calculated, not zero.\n')
data=[]
for label,tag,status in rows:
 m=D[tag];f=m.get('freqs_cm1'); neg=[x for x in f if x<0] if f else None
 data.append([label,str(m['converged']),m.get('n_imag','n/a'),', '.join(fm(x,1) for x in f[:4]) if f else 'n/a',(', '.join(fm(x,1) for x in neg) or 'none') if f else 'n/a',status])
B.append(table(['Structure','Opt converged','n_imag < -20','Raw lowest four / cm-1','All negative / cm-1','Status'],data))
B.append('## Key distances\nAll distances in Angstrom. All optimized outputs, including failed/nonstationary guesses, are included.\n')
B.append(table(['Structure','S-C1','S-C3','S-C4N','H(C1)-C4N','C1-O1','O1-Asn205 ND2','O1-Cys340 N'],[[lab]+[fm(v)for v in D[t]['distances_A']]for lab,t,_ in rows]))
B.append('## Four-method def2-TZVP single points\nAll electronic dE values refer to RC2 at the corresponding functional. HT candidate 2 is unvalidated.\n')
data=[]
for lab,t,_ in rows:
 m=D[t]
 if not m['single_points']:continue
 v=[lab]
 for xc in XC:
  key=xc+'/def2-tzvp'; x=m['single_points'][key]; rr=ref['single_points'][key];v.extend([fm(x['energy'],10),fm((x['energy']-rr['energy'])*K)])
 data.append(v)
B.append(table(['Structure']+[x for xc in XC for x in [xc+' E / Eh','dE']],data))
B.append('## Side-by-side acrolein / crotonaldehyde\nEach substrate uses its own lowest frequency-confirmed reactant. ACR hydride TS was validated in phase 2; CRO hydride entries are only candidate energies. The ACR thioester retains -30/-25 cm-1 modes, while the CRO thioester is frequency-confirmed.\n')
Aref=read('ACR_12_free','runs')
pairs=[('Michael TS','runs','ACR_14.TS','CRO_14.TS2'),('Enolate adduct','runs','ACR_14.rev','CRO_14.TS2p'),('Hydride TS / unvalidated candidate','runs2','ACR_R_HT.TS2','CRO_HT.TS2'),('Thioester + NADH','runs2','ACR_R_HT.fwd','CRO_HT.TS2m')]
compare=[]
for label,folder,atag,ctag in pairs:
 am=read(atag,folder);cm=D[ctag]
 levels=[('B3LYP-D3BJ/SVP',am['energy']-Aref['energy'],cm['energy']-ref['energy'])]
 for xc in XC:
  key=xc+'/def2-tzvp';levels.append((xc+'/TZVP',am['single_points'][key]['energy']-Aref['single_points'][key]['energy'],cm['single_points'][key]['energy']-ref['single_points'][key]['energy']))
 for method,a,c in levels:compare.append([label,method,fm(a*K),fm(c*K),fm((c-a)*K)])
B.append(table(['State','Method','ACR dE','CRO dE','CRO minus ACR'],compare))
B.append('''The constrained 1.95 Angstrom thiohemiacetal is +2.78 kcal/mol for ACR versus +7.38 for CRO relative to each global reference at B3LYP/SVP; both free optimizations return to reactant-like geometries. This does **not** prove a zero attack barrier or exclude all thiohemiacetal conformers: no stable intermediate or separate attack TS was located along these attempted geometries.

## Endpoint and pathway findings
''')
M=D['CRO_14.TS2'];H=D['CRO_HT.TS2'];EM=D['CRO_14.TS2p'];PH=D['CRO_HT.TS2m']
B.append(f'''1. **Michael:** TS-M is +{de(M):.2f} kcal/mol globally and +{(M['energy']-D['CRO_14.TS2m']['energy'])*K:.2f} from its connected RC-M. Its sole imaginary mode is -180.4 cm-1, dominated by C3/SG Michael bond motion. Positive displacement reaches ENOL (S-C3 1.91 Angstrom); negative displacement reaches RC-M (3.36 Angstrom). ENOL is a local minimum at +{de(EM):.2f} globally, not a thermodynamic sink. The RC-M endpoint has no Hessian, so its strict minimum character remains unconfirmed even though its free optimization converged.
2. **Hydride:** candidate 2 is +{de(H):.2f} kcal/mol globally, or +{(H['energy']-D['CRO_HT.TS2p']['energy'])*K:.2f} from connected RC-R. The -848.8 cm-1 mode is aldehyde-H/NAD-C4N transfer; the -31.9 cm-1 mode is predominantly Glu306 carboxyl/OH motion. It fails the one-imaginary-mode rule. Positive displacement reaches RC-R (S-C1 3.46, H-C4N 2.73 Angstrom); negative displacement reaches thioester + NADH (S-C1 1.81, H-C4N 1.11). Both optimize; only the product has a fresh endpoint Hessian. This is consistent with coupled S-C1 formation/hydride transfer but is not a validated reaction path or rate barrier.
3. **Thioester:** -{abs(de(PH)):.2f} kcal/mol at B3LYP/SVP; no negative modes in the partial Hessian. The model product is N-methyl-dihydronicotinamide plus acyl enzyme, not the full native cofactor complex. Hydrolysis and product release were not computed.
4. **Thiohemiacetal:** constrained S-C1 1.95 Angstrom structure has O...ND2 3.04 and O...N340 2.64 Angstrom. Releasing only that reactive restraint (caps remain frozen) gives S-C1 3.40 and C1-O1 1.23 Angstrom. The covalent intermediate does not persist in this attempt. The final reactant-like geometry is +1.99 globally and lacks a frequency calculation.
5. **NAD side addition:** no optimized CRO structure forms an S-C4N bond; distances in the complete table remain at least 3.64 Angstrom. A separate CRO NAD-adduct search was not part of this phase; its barrier or absence cannot be inferred.
''')
B.append('''## Failures, interrupted calculations and omitted work
| Calculation / artifact | Outcome / treatment |
|---|---|
| Original CRO_RC optimization | Finished before suspension; retained without reoptimization. Fresh frequencies show -179.8 and -9.0 cm-1. Distinct displaced cleanup RC2 is frequency-confirmed. |
| CRO_14.TS initial search | Interrupted by usage-limit suspension. Original output/trajectory preserved as suspended files; restarted from the saved last geometry, not from a completed result. |
| CRO_14.TS resume | Inherited padded Hessian lost the intended negative coordinate (followed eigenvalue became positive); stopped nonconverged. Checkpoint, output and trajectory retained. |
| CRO_14.repair | A 60-degree methyl-rotation constrained repair rose into an unfavorable basin; stopped after 17 steps. No final stationary point, energy comparison or Hessian is assigned. |
| CRO_14.relax | Constrained starting guess, not a TS despite its negative mode. Fresh Hessian enabled distinct successful CRO_14.TS2 search. |
| CRO_HT.relaxR | Hit 30-step cap, converged=false; H-C4N and C1-H were fixed. Its frequency analysis was an optimizer seed, not stationary-point validation. S-C1 was NOT constrained in this job. |
| CRO_HT.TS | Geometry converged but fresh Hessian gave -850.8/-23.5 cm-1. Rejected as validated TS. |
| aborted_HT_TSp/ | Endpoint optimization from first HT candidate was stopped when the extra imaginary mode was addressed. Starts and logs retained; not treated as an endpoint result. |
| CRO_HT.TS2 | Cleanup along the second mode did not remove it: -848.8/-31.9 cm-1. No third cleanup within the cap. Both endpoint relaxations completed but do not cure the saddle-order failure. |
| RC-M, RC-R, THA-free endpoint | Optimizations converged, fresh Hessians not calculated. Not frequency-confirmed minima. |
| THA constrained | Artificial 1.95 Angstrom distance; not stationary. Free optimization dissociates. No standalone attack TS established. |
| CRO C2-protonated Michael adduct | Optional, omitted at budget cap. No proton-transfer path or irreversible-inhibition claim. |
| Further HT cleanup, RC endpoint Hessians, THA constrained single points | Not run within budget. Main RC, both TS geometries, both products and connected RCs have all four requested single points. |
| trans-2-Hexenal, HNE/SSA, mutant environments, QM-size sensitivity, Cys342 redox, hydrolysis | Outside this final worker phase; not investigated here. |

Historical failures in phases 1/2 remain documented in the unchanged earlier reports; they were not repeated. The bundled queue JSON files include superseded plans: do not blindly run every queue; consult `job_state.json` and this report.

## Uncertainty and interpretation
- CRO Michael energies span 9.57-13.33 kcal/mol across the four TZVP methods. The corresponding unvalidated hydride candidate spans 14.45-23.05. These functional ranges are sensitivities, not statistical confidence intervals; the hydride range is not a validated barrier range.
- CRO minus ACR Michael shifts are +4.90 kcal/mol at B3LYP/SVP and +3.27 to +4.30 at TZVP. The direction is consistent in this cluster. A validated hydride competition ratio cannot be calculated because the CRO hydride saddle is unconfirmed.
- CRO reactant conformers differ by about 1.2-2.0 kcal/mol at B3LYP/SVP and up to 4.16 at TZVP. Connected-reactant references are provided separately; global-reference barriers implicitly assume accessible equilibration between poses, which was not tested.
- Partial-Hessian vibrational corrections shift the Michael value by +1.02 kcal/mol and the hydride candidate by -0.80. There is no calibrated error bound for omitted protein/environment/conformational entropy. Soft-mode/frozen-boundary and anharmonic errors can be kcal/mol scale; reporting two decimals is numerical bookkeeping, not physical precision.
- No QM-region-size, explicit-protein electrostatic, dielectric, or configurational-ensemble sensitivity was run in this phase. These unquantified model uncertainties may exceed the electronic-method spread. No prediction of mutant H180Y/P182L behavior follows.
- The Michael structures lack the canonical Asn205 carbonyl contact; the hydride candidate also moves O away from Asn205. Both inherit a small, truncated, modeled active-site environment. The comparison does not establish full-enzyme pathway selectivity.
- No experimentally established human CRO oxidation or inhibition result is supplied by these calculations. The model trend is compatible with reduced Michael reactivity relative to acrolein, but does not explain or reproduce the rodent assay quantitatively.
''')
# Audit earlier files without writing them.
old=json.loads((R/'earlier_files_sha256.json').read_text()); changed=[];missing=[]
for p,h in old.items():
 f=ROOT/p
 if not f.exists():missing.append(p)
 elif hashlib.sha256(f.read_bytes()).hexdigest()!=h:changed.append(p)
current={str(f.relative_to(ROOT)) for name in ('runs','runs2')for f in (ROOT/name).rglob('*')if f.is_file()}
audit=dict(timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),checked_count=len(old),changed=changed,missing=missing,added=sorted(current-set(old)),passed=not(changed or missing or current-set(old)))
(R/'earlier_files_audit.json').write_text(json.dumps(audit,indent=2))
assert audit['passed'],audit
state=json.loads((R/'job_state.json').read_text()); h=sum(x.get('seconds',0) for x in state.values())/3600
B.append(f'''## Runtime, integrity and reproducibility
Sequential job-state wall time is {h:.2f} hours, plus approximately 2 hours reserved/accounted for the initial CRO optimizations, original RC Hessian and interrupted work outside that ledger: approximately {h+2:.2f} hours total. The original allowance was approximately 20 hours; no optional new GPU work was started after the final product Hessian. This is an approximate process-wall accounting, not GPU hardware-utilization metering, and suspension time is excluded.

SHA-256 audit verified **{len(old)} earlier files** in `runs/` and `runs2/`: zero changed, missing or added files. See `earlier_files_audit.json` and the original manifest. No earlier result or script was rewritten by report generation. All phase-3 outputs, unsuccessful starts, trajectories, checkpoints, Hessians, JSON metadata and logs are retained.

The final archive contains the unchanged previous phases and their reports for comparison, `runs3/`, `qm/`, structure-building prerequisites, environment recipe and PCM patch. `RESULTS_phase3.md` is also placed at the archive root. Run scripts from the extracted bundle root. Machine-readable records are in `runs3/phase3_records.json`; full original frequencies remain in each `.opt.json`. `runs3/requirements_phase3.txt` records the installed environment. The archive excludes virtual environments, bytecode caches and itself.
''')
(R/'RESULTS_phase3.md').write_text('\n'.join(B))
(R/'phase3_records.json').write_text(json.dumps(dict(reference=ref['file'],hartree_to_kcal=K,records=[dict(label=l,status=s,**D[t])for l,t,s in rows]),indent=2))
print('Report generated:',len('\n'.join(B)),'characters; earlier audit',audit)
