# Environment recipes (as used in the parent session, Ubuntu VM with Tesla T4, driver 580, CUDA 12 runtime libs from pip)
## QM (GPU4PySCF)
python3 -m venv env && env/bin/pip install pyscf==2.11.0 gpu4pyscf-cuda12x==1.9.3 "cupy-cuda12x[ctk]==14.2.0" geometric==1.1.1 pyscf-dispersion==1.7.0 numpy scipy rdkit biopython
# gpu4pyscf loads libcusolver etc. via numpy.ctypeslib and needs unversioned names:
SP=env/lib/python3.*/site-packages; for d in $SP/nvidia/*/lib; do for f in $d/*.so.*; do b=$(basename $f); l=$d/${b%%.so.*}.so; [ -e $l ] || ln -s $b $l; done; done
## MD (OpenMM/AmberTools) via micromamba, env_md.yml:
micromamba create -y -n md -c conda-forge ambertools cuda-version=12 mdanalysis mdtraj openmm openmmforcefields parmed pdb2pqr pdbfixer pip propka python=3.11 xtb biopython rdkit
# run scripts with the env's bin on PATH (antechamber/sqm must be found for AM1-BCC), from the bundle root.
## Conventions
All scripts are run from the bundle root (paths like qm/..., md/..., structures/... are relative to it).
QM level for geometries/frequencies: B3LYP-D3(BJ)/def2-SVP, C-PCM eps=4, frozen truncation atoms (meta json "frozen"), geomeTRIC.
qm/run_opt.py IN.xyz TAG [--set i j d] [--freq]   constrained/free optimisation (+ partial-Hessian frequencies)
qm/run_scan_ts.py IN.xyz TAG i j v1,v2,..          relaxed scan -> TS optimisation -> frequencies -> +/- mode relaxations
Atom indices are 0-based; labels for each atom are in the .json next to each .xyz.
# cuTENSOR (needed for the DF analytic Hessian to fit in 15 GB and faster contractions): pip install cutensor-cu12; export LD_LIBRARY_PATH=<site-packages>/cutensor/lib
# GPU4PySCF 1.x PCM Hessian patch (T4, 15 GB): in gpu4pyscf/solvent/hessian/pcm.py (analytical_hess_solver) the test
#   `if d2S_required_memory <= available_gpu_memory:` underestimates memory (d2S, d2F and d2Sii coexist) -> cudaErrorMemoryAllocation
#   after the ~1 h electronic Hessian. Changed to `d2S_required_memory*3 <= ...` so the library's own low-memory branch is used. Numerics unchanged.
