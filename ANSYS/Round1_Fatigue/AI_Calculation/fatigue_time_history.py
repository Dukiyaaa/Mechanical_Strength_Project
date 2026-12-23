"""Candidate-A random-vibration stress histories and rainflow prescreen.

Transparent model assumptions
- User task pulse train: 1000 pulses/lap, te=0.09 s, sin^2(pi u/te), independent
  zero-truncated Gaussian peak amplitudes for F1,F2,T. One synthetic lap (seed fixed);
  channels stationary over many laps. Response = zero-mean random vibration + pulse mean.
- Modes are treated as mass-normalised (ANSYS eigensolver default). Constant 2% modal damping.
- Linear elastic modal superposition at candidate-A wheel integration points; this is not a
  nonlinear notch/plasticity or thread-fatigue calculation.
- Fatigue stress measure = signed von Mises; sign follows the principal stress of largest magnitude.
  This is one transparent multiaxial proxy. Also save unsigned-vM peak statistics for screening.
"""
import sys, json, time
from pathlib import Path
import numpy as np, scipy.stats as st, rainflow, warnings
warnings.filterwarnings('ignore')
base=Path(r'D:\MAIN\Mechanical_Strength_Project\ANSYS\Round1_Fatigue\AI_Calculation\results')
out=base/'time_history'; out.mkdir(exist_ok=True)
meta=np.load(base/'modal_metadata.npz'); freq=meta['freq']; w=2*np.pi*freq
S=np.load(base/'modal_stress.npy',mmap_mode='r'); gc=np.load(base/'generalized_coefficients.npz')
gamma=np.stack([-gc['pilot_ux'],gc['pilot_uy'],gc['theta_x']],axis=0)
rows_by_mat={1:[41059,41049,41044],2:[37156,36452,37159,36464,37164,36465,37161,37125,36426,35690],3:[38329,37987,38351],4:[51255,51254,51145]}
rows=np.array(sorted(set(sum(rows_by_mat.values(),[])))); nrows=len(rows)
te=.09; ns=385; fs=ns/te; dt=1/fs; npulse=1000; T=npulse*te; N=ns*npulse; t=np.arange(N)*dt; zeta=.02
params=[(25e3,20e3),(50e3,25e3),(250.,100.)]
means=[]; sds=[]; rng=np.random.default_rng(20261223)
amp=np.empty((3,npulse))
for i,(mu,sd) in enumerate(params):
    a=-mu/sd; m,v=st.truncnorm.stats(a,np.inf,loc=mu,scale=sd,moments='mv'); means.append(m); sds.append(np.sqrt(v)); amp[i]=st.truncnorm.rvs(a,np.inf,loc=mu,scale=sd,size=npulse,random_state=rng)
u=np.arange(ns)/(ns-1); pulse=np.sin(np.pi*u)**2
channels=np.stack([(amp[k,:,None]*pulse[None,:]).reshape(-1) for k in range(3)])
print('INPUT actual mean/sd',channels.mean(axis=1),channels.std(axis=1),'target',means,sds,flush=True)
# remove tiny roundoff below 0; endpoints already zero
freqs=np.fft.rfftfreq(N,dt); omega=2*np.pi*freqs
U=np.stack([np.fft.rfft(channels[k]) for k in range(3)])
Q=np.empty((20,N),np.float32)
for i in range(20):
    H=1.0/(w[i]**2-omega**2+1j*2*zeta*w[i]*omega)
    Ghat=gamma[0,i]*U[0]+gamma[1,i]*U[1]+gamma[2,i]*U[2]
    Q[i]=np.fft.irfft(Ghat*H,n=N).astype(np.float32)
print('MAX modal q',np.round(Q.max(axis=1),4),'pilot sd recompute',Q[0,:].std(),flush=True)
print('MODAL time mean',np.round(Q.mean(axis=1),8),flush=True)
print('MODAL time std ',np.round(Q.std(axis=1),8),flush=True)
np.save(base/'modal_coords_time.npy',Q)
np.savez(out/'input_realization.npz',peaks=amp,fs=fs,te=te,seed=20261223)
# release big arrays
del U, channels
# accumulate stress tensor for selected rows and save signed-vM proxy
cov=np.load(base/'random_vib_covariance.npz'); vm2=cov['vm2']
allstats=[]; signed={}; unsigned={}
for ri,row in enumerate(rows):
    stens=np.asarray(S[:,row,:],dtype=np.float64) # 20,6
    sig=Q.T.astype(np.float64) @ stens # N,6
    xx,yy,zz,xy,yz,xz=[sig[:,j].reshape(N) for j in range(6)]
    vm=np.sqrt(np.maximum(0,xx*xx+yy*yy+zz*zz-xx*yy-xx*zz-yy*zz+3*(xy*xy+yz*yz+xz*xz)))
    sign=np.empty(N,np.int8)
    # largest-magnitude principal stress sign, chunked Hermitian eigvals
    B=60000
    for a in range(0,N,B):
        b=min(N,a+B); n=b-a; A=np.zeros((n,3,3),np.float64)
        A[:,0,0]=xx[a:b]; A[:,1,1]=yy[a:b]; A[:,2,2]=zz[a:b]; A[:,0,1]=A[:,1,0]=xy[a:b]; A[:,1,2]=A[:,2,1]=yz[a:b]; A[:,0,2]=A[:,2,0]=xz[a:b]
        ev=np.linalg.eigvalsh(A); j=np.abs(ev).argmax(axis=1); val=ev[np.arange(n),j]; sg=np.sign(val); sg[sg==0]=np.sign((xx[a:b]+yy[a:b]+zz[a:b])[sg==0]); sg[sg==0]=1; sign[a:b]=sg
    svm=(vm*sign).astype(np.float32); signed[f'{ri}_{row}']=svm
    cyc=list(rainflow.extract_cycles(svm))
    ranges=np.array([c[0] for c in cyc]); cm=np.array([c[1] for c in cyc]); counts=np.array([c[2] for c in cyc])
    # weighted cycle stats
    wsum=counts.sum(); rmsf=float(np.sqrt(np.mean(vm*vm))/1e6); exp_rms=float(np.sqrt(max(vm2[row],0))/1e6)
    rr=ranges/2e6; cc=counts*1e6 # amplitudes MPa * count -> cycles
    # store compact cycle histogram as arrays too
    np.savez_compressed(out/f'cycles_row{row}.npz',amplitude_MPa=rr,mean_MPa=cm/1e6,count=counts,max_MPa=svm.max()/1e6,min_MPa=svm.min()/1e6)
    stt=dict(row=int(row),material=int(cov['rowmat'][row]),expected_vm_rms_MPa=exp_rms,time_signed_rms_MPa=float(np.sqrt(np.mean(svm.astype(np.float64)**2))/1e6),time_vm_rms_MPa=rmsf,time_vm_mean_MPa=float(vm.mean()/1e6),time_vm_max_MPa=float(vm.max()/1e6),time_vm_p999_MPa=float(np.quantile(vm,0.999)/1e6),signed_svm_mean_MPa=float(svm.mean()/1e6),signed_svm_sd_MPa=float(svm.std()/1e6),signed_svm_min_MPa=float(svm.min()/1e6),signed_svm_max_MPa=float(svm.max()/1e6),rainflow_cycles_total=float(wsum),rainflow_full_equiv=float(counts.sum()/2),max_cycle_amp_MPa=float(rr.max()),cycles_amp_gt_100_MPa_eq=float(counts[rr>=100].sum()/2),cycles_amp_gt_300_MPa_eq=float(counts[rr>=300].sum()/2))
    allstats.append(stt); print('ROWSTAT',json.dumps(stt),flush=True)
    del sig,xx,yy,zz,xy,yz,xz,vm,sign,svm
np.savez_compressed(out/'signed_vm_history_MPa.npz',rows=rows,t=t.astype(np.float32),signed_vm={k:v/1e6 for k,v in signed.items()})
(out/'fatigue_history_stats.json').write_text(json.dumps(dict(assumptions=dict(zeta=zeta,te=te,pulses_per_lap=npulse,fs=fs,N=N,seed=20261223,channels=['F1 -X N','F2 +Y N','T +X N m'],sign_convention='signed von Mises: sign of largest-magnitude principal stress'),rows_by_material=rows_by_mat,stats=allstats),ensure_ascii=False,indent=2),encoding='utf-8')
print('DONE',out,flush=True)
