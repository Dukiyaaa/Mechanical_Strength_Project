"""Read the user's converged modal RST with Ansys-bundled DPF, no edits to source project."""
import sys, time, numpy as np
from pathlib import Path
sys.path.insert(0, r'D:\MAIN\ansys2024r2\ANSYS Inc\v242\dpf\python\dpf-site.zip')
from ansys.dpf import core as dpf
base=Path(r'D:\MAIN\Mechanical_Strength_Project\ANSYS\Round1_Fatigue')
rst=Path(r'D:\MAIN\Mechanical_Strength_Project\ANSYS\Round1_Fatigue\Round1_CandidateA_Mech_Files\Modal\file.rst')
out=base/'AI_Calculation'/'results'
model=dpf.Model(str(rst))
freq=np.asarray(model.metadata.time_freq_support.time_frequencies.data,dtype=np.float64)
print('freqs',freq,flush=True)
results_dir=out
nids=None; eids=None
Dmem=None; Smem=None
for mode in range(1,len(freq)+1):
    t=time.time()
    df=model.results.displacement(time_scoping=[mode]).eval()[0]
    if nids is None: nids=np.asarray(df.scoping.ids,dtype=np.int64)
    else: assert np.array_equal(nids,np.asarray(df.scoping.ids))
    d=np.array(df.data,dtype=np.float64,copy=True).reshape(len(nids),3)
    if Dmem is None: Dmem=np.lib.format.open_memmap(str(results_dir/'modal_disp.npy'),mode='w+',dtype=np.float64,shape=(len(freq),len(nids),3))
    Dmem[mode-1]=d; Dmem.flush()
    sf=model.results.stress(time_scoping=[mode]).eval()[0]
    if eids is None: eids=np.asarray(sf.scoping.ids,dtype=np.int64)
    else: assert np.array_equal(eids,np.asarray(sf.scoping.ids))
    s=np.array(sf.data,dtype=np.float64,copy=True).reshape(-1,6)
    if Smem is None: Smem=np.lib.format.open_memmap(str(results_dir/'modal_stress.npy'),mode='w+',dtype=np.float64,shape=(len(freq),len(s),6))
    Smem[mode-1]=s; Smem.flush()
    print(mode,freq[mode-1],'disp max',np.abs(d).max(),'stress rows',len(s),'maxabs',np.abs(s).max(),'sec',round(time.time()-t,2),flush=True)
del Dmem,Smem
np.savez(out/'modal_metadata.npz',freq=freq,node_ids=nids,element_ids=eids)
print('saved',out/'modal_disp.npy',out/'modal_stress.npy',flush=True)
