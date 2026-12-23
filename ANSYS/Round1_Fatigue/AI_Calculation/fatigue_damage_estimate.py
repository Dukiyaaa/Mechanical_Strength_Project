"""Transparent rough fatigue screening from one synthetic Candidate-A random-vibration lap.
NOT a certified fatigue life: material S-N curves are assumed scenarios, not measured 4140 data.
Primary stress history: time-domain linear elastic modal response to unipolar random pulse trains.
"""
from pathlib import Path
import json,numpy as np
base=Path(r'D:\MAIN\Mechanical_Strength_Project\ANSYS\Round1_Fatigue\AI_Calculation\results')
out=base/'time_history'
stats=json.loads((out/'fatigue_history_stats.json').read_text(encoding='utf-8'))
Su=1764.0; Sy=1634.0; ns=385; te=.09; rng=385000; pulses=1000; laps_per=1000
# sigma_f': Basquin fatigue strength coefficient; b: Basquin exponent; Goodman: mean-stress correction.
scenarios={
'A_upper_smooth_basquin':dict(sigf=2646.,b=-.087,goodman=False,note='optimistic high-strength smooth specimen: sigf=1.5Su, b=-0.087, no mean correction'),
'B_upper_basquin_Goodman':dict(sigf=2646.,b=-.087,goodman=True,note='same optimistic Basquin + Goodman tensile-mean correction'),
'C_nominal_Goodman':dict(sigf=2109.,b=-.10,goodman=True,note='engineering screening: sigf=Su+345MPa, b=-0.10, Goodman'),
'D_conservative_Goodman':dict(sigf=1687.,b=-.10,goodman=True,note='conservative screening: sigf=0.8(Su+345), b=-0.10, Goodman'),
'E_nominal_no_mean':dict(sigf=2109.,b=-.10,goodman=False,note='engineering screening without mean correction'),
}
rowsdata={}
for st in stats['stats']:
    row=st['row']; z=np.load(out/f'cycles_row{row}.npz'); amp=z['amplitude_MPa'].astype(float); mean=z['mean_MPa'].astype(float); cnt=z['count'].astype(float); rowsdata[row]=(amp,mean,cnt)

def life_for(row,sc):
    amp,mean,cnt=rowsdata[row]; s=scenarios[sc]; good=s['goodman']; seq=amp.copy(); invalid=np.zeros(len(amp),bool)
    if good:
        den=1-mean/Su
        invalid=den<=0.02
        seq=np.where(invalid,9999.,amp/np.maximum(den,.02))
    # Basquin sigma_a = sigf * (2N)^b -> N=0.5*(seq/sigf)^(1/b), clamp physical minimum1 cycle
    with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
        Nf=0.5*(seq/s['sigf'])**(1/s['b'])
    Nf=np.clip(Nf,1.0,1e30)
    dam=cnt/Nf
    D=float(dam.sum()); life=1/D if D>0 else np.inf
    worst_cycle=float(amp.max()); max_seq=float(seq.max())
    return dict(damage_per_lap=D,life_laps=life,life_pulses=life*pulses,cycles_counted=float(cnt.sum()),failed_first_cycle_equiv=int(((cnt>0)&(Nf<=1)).sum()),min_Nf=float(Nf.min()),max_equiv_amp_MPa=max_seq,mean_at_max_cycle=float(mean[np.argmax(mean*.0+amp)]))
res={}
for sc in scenarios:
    per={str(row):life_for(row,sc) for row in rowsdata}; worst=min(per,key=lambda k:per[k]['life_laps']); res[sc]=dict(per_row=per,worst_row=int(worst),worst=per[worst])
# Candidate-specific damage contributions and exceedance facts
risk={}
for st in stats['stats']:
    row=st['row']; amp,mean,cnt=rowsdata[row]
    risk[str(row)]=dict(material=st['material'],expected_zero_mean_vm_rms_MPa=st['expected_vm_rms_MPa'],time_vm_mean_MPa=st['time_vm_mean_MPa'],time_vm_rms_MPa=st['time_vm_rms_MPa'],time_vm_max_MPa=st['time_vm_max_MPa'],cycles_sum=cnt.sum(),amp_max_MPa=float(amp.max()),amp_gt_Sy_MPa_cycles=float(cnt[amp>Sy].sum()),amp_gt_Su_MPa_cycles=float(cnt[amp>Su].sum()),cycles_Goodman_den_le_0p02=float(cnt[(1-mean/Su)<=.02].sum()),cycles_gt_sigf2646=float(cnt[amp>2646].sum()))
obj=dict(description='Candidate A: wheel 4140 library at205C, other parts as user assignments. Stress proxy signed von Mises from 1 synthetic lap. Assumed Basquin scenarios only for screening; no certified life.',inputs=dict(Su_MPa=Su,Sy_MPa=Sy,pulse_shape='sin^2(pi*u), te=0.09s',pulses_per_lap=pulses,damping_ratio=0.02,synthetic_seed=20261223,time_duration_s=90,n_time_samples=rng),scenarios=scenarios,results=res,risk=risk)
(out/'fatigue_damage_estimate.json').write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
print('RISK')
for r,v in risk.items(): print(r,v)
print('\nLIFE SCENARIOS (worst row, laps/pulses)')
for sc,v in res.items():
    w=v['worst']; print(sc,'row',v['worst_row'],'D/lap',w['damage_per_lap'],'life_laps',w['life_laps'],'pulses',w['life_pulses'],'cycles',w['cycles_counted'],'minNf',w['min_Nf'],'maxseq',w['max_equiv_amp_MPa'])
print('\nper-row D/lap for B and C')
for row in rowsdata:
    print(row,'B',res['B_upper_basquin_Goodman']['per_row'][str(row)]['damage_per_lap'],'C',res['C_nominal_Goodman']['per_row'][str(row)]['damage_per_lap'])
