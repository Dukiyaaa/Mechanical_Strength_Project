"""Random-vibration modal covariance for candidate A wheel under 3 independent pulse-train channels.
Input: 1000 pulses/lap, te=0.09 s, shape g(u)=sin^2(pi u/te), truncated Gaussian peak amplitudes.
Analytic stationary shot-noise PSD: S_rr(f)=2 Var(a)/te |G(f)|^2, f>=0; zero-mean response.
Damping assumed constant 2% modal. Torque modal participation estimated from rigid rotation of outer nodes.
"""
import numpy as np, scipy.stats as st, warnings, sys, time
from pathlib import Path
warnings.filterwarnings('ignore')
base=Path(r'D:\MAIN\Mechanical_Strength_Project\ANSYS\Round1_Fatigue\AI_Calculation\results')
meta=np.load(base/'modal_metadata.npz'); freq=meta['freq']; S=np.load(base/'modal_stress.npy',mmap_mode='r'); Gc=np.load(base/'generalized_coefficients.npz'); theta=Gc['theta_x']; ux=Gc['pilot_ux']; uy=Gc['pilot_uy']
te=.09; zeta=.02; params=[(25e3,20e3),(50e3,25e3),(250.,100.)]
mus=[]; variances=[]
for mu,sd in params:
 a=-mu/sd; mean,variance=st.truncnorm.stats(a,np.inf,loc=mu,scale=sd,moments='mv'); mus.append(float(mean)); variances.append(float(variance))
print('moments',list(zip(mus,np.sqrt(variances))))
# channel generalized-force influence per unit peak: F1 is -X, F2 +Y, T +X
gamma=np.stack([-ux,uy,theta],axis=0)
print('gamma',gamma)
# PSD frequency grid
fgrid=np.linspace(1e-3,3000,60001); omega=2*np.pi*fgrid; wni=2*np.pi*freq
def I(ff): return te*np.exp(-1j*np.pi*ff*te)*np.sinc(ff*te)
def gf(ff): return .5*I(ff)-.25*I(ff-1/te)-.25*I(ff+1/te)
G2=np.abs(gf(fgrid))**2
H=1/(wni[:,None]**2-omega[None,:]**2+1j*2*zeta*wni[:,None]*omega[None,:])
Cq=np.zeros((20,20),complex)
for r in range(3):
    Sf=2*variances[r]/te*G2
    for i in range(20):
        integrand=H*H[i].conj()*Sf[None,:]
        # trapz over frequency, each row j
        vals=np.trapz(integrand,fgrid,axis=1)
        Cq[i]+=gamma[r,i]*gamma[r,:]*vals
print('Herm err',np.abs(Cq-Cq.conj().T).max())
Cr=np.real(Cq); np.savez(base/'random_vib_Cq.npz',Cq=Cr,gam=gamma,means=np.array(mus),vars=np.array(variances),fgrid=fgrid,G2=G2)
print('modal sd displacements at pilot etc diag first',np.sqrt(np.maximum(np.diag(Cr),0))[:10])
# row-material mapping from mesh
sys.path.insert(0,r'D:\MAIN\mech_ansys_work\result_reader_deps')
from ansys.mapdl.reader.rst import Result
mesh=Result(r'D:\MAIN\Mechanical_Strength_Project\ANSYS\Round1_Fatigue\Round1_CandidateA_Mech_Files\Modal\file.rst').mesh
emats={int(e):int(mat) for e,mat in zip(mesh.enum,mesh.material_type)}
emat=np.array([emats[int(e)] for e in meta['element_ids']])
# infer per-elem count from old mesh dictionary
etyp={int(e):int(t) for e,t in zip(mesh.enum,mesh.etype)}
ctype=np.array([etyp[int(e)] for e in meta['element_ids']]); nrow=np.where(ctype==186,8,4); rowidx=np.repeat(np.arange(len(emat)),nrow); rowmat=emat[rowidx]; np.save(base/'stress_row_element_index.npy',rowidx); np.save(base/'stress_row_material.npy',rowmat)
# Stress covariance and expected von Mises square under zero-mean Gaussian response.
# units stress Pa per modal coordinate, Cq coordinate covariance.
var_tensor={}; compinds=[(0,0),(1,1),(2,2),(0,1),(1,2),(0,2)]
for a,(i,j) in enumerate(compinds):
    A=np.asarray(S[:,:,a]).T  # rows x modes; S is Pa per modal coord
    var_tensor[(i,j)]=np.einsum('ri,ij,rj->r',A,Cr,A,optimize=True)
tr2=var_tensor[(0,0)]+var_tensor[(1,1)]+var_tensor[(2,2)]+2*(np.einsum('ri,ij,rj->r',np.asarray(S[:,:,0]).T,Cr,np.asarray(S[:,:,1]).T,optimize=True)+np.einsum('ri,ij,rj->r',np.asarray(S[:,:,0]).T,Cr,np.asarray(S[:,:,2]).T,optimize=True)+np.einsum('ri,ij,rj->r',np.asarray(S[:,:,1]).T,Cr,np.asarray(S[:,:,2]).T,optimize=True))
vm2=1.5*(var_tensor[(0,0)]+var_tensor[(1,1)]+var_tensor[(2,2)]+2*(var_tensor[(0,1)]+var_tensor[(1,2)]+var_tensor[(0,2)]))-.5*tr2
np.savez(base/'random_vib_covariance.npz',Cq=Cr,vm2=vm2,rowmat=rowmat,varxx=var_tensor[(0,0)],varyy=var_tensor[(1,1)],varzz=var_tensor[(2,2)])
print('all rms vm max MPa',np.sqrt(max(vm2.max(),0))/1e6)
for mat in [1,2,3,4]:
    mask=rowmat==mat; idxs=np.argsort(vm2[mask])[-10:][::-1]; rows=np.where(mask)[0][idxs]; print('MAT',mat,'top rows',rows.tolist(),'vmRMS MPa',np.round(np.sqrt(np.maximum(vm2[rows],0))/1e6,2).tolist(),'xml',[int(meta['element_ids'][rowidx[r]]) for r in rows])
