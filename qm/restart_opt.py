"""usage: restart_opt.py IN.xyz TAG_optim.xyz OUT.xyz
Restart input from the last complete frame of an interrupted optimisation, with frozen atoms reset to IN.xyz."""
import sys; sys.path.insert(0,'qm'); from common import restart_frame
print('frame', restart_frame(*sys.argv[1:4]))
