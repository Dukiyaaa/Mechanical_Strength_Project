"""Plots for the Candidate-A random-vibration fatigue screening report.
All stress curves are post-processed from the user's own modal solution; they are NOT native ANSYS screenshots.
"""
from pathlib import Path
import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei','SimHei','DejaVu Sans'],'axes.unicode_minus':False,'figure.dpi':150,'savefig.dpi':220,'axes.facecolor':'#101827','figure.facecolor':'#0b1220','axes.edgecolor':'#718096','text.color':'#edf2f7','axes.labelcolor':'#e2e8f0','xtick.color':'#cbd5e1','ytick.color':'#cbd5e1','grid.color':'#334155','grid.alpha':.55})
base=Path(r'D:\MAIN\Mechanical_Strength_Project\ANSYS\Round1_Fatigue\AI_Calculation\results'); th=base/'time_history'; figdir=base.parent.parent/'Report_Figures'; figdir.mkdir(exist_ok=True)
meta=np.load(base/'modal_metadata.npz'); f=meta['freq']; stats=json.loads((th/'fatigue_history_stats.json').read_text(encoding='utf-8')); dmg=json.loads((th/'fatigue_damage_estimation.json').read_text(encoding='utf-8')) if (th/'fatigue_damage_estimation.json').exists() else json.loads((th/'fatigue_damage_estimate.json').read_text(encoding='utf-8'))
# 1 modal bars
fig,ax=plt.subplots(figsize=(11,5.1)); colors=['#3b82f6']*20
for i in [2,4,9]: colors[i]='#f97316'
bars=ax.bar(np.arange(1,21),f,color=colors,edgecolor='#dbeafe',linewidth=.5)
for i in [2,4,9]:
 ax.text(i+1,f[i]+25,f'{f[i]:.1f} Hz',ha='center',va='bottom',color='#fdba74',fontsize=10,fontweight='bold')
ax.set_xticks(np.arange(1,21)); ax.set_xlabel('模态阶次'); ax.set_ylabel('固有频率 / Hz'); ax.set_ylim(0,1680); ax.grid(axis='y'); ax.set_axisbelow(True)
ax.set_title('候选 A｜20 阶实特征值模态：动态热点由第 3、5、10 阶主导',fontsize=17,fontweight='bold',color='#f8fafc',pad=16)
ax.text(.5,.965,'橙色：对轮毂根部热点应力波动贡献最大的三阶（约271 / 231 / 143 MPa 的模态应力贡献估计）',transform=ax.transAxes,ha='center',va='top',color='#fdba74',fontsize=10.5)
ax.spines[['top','right']].set_visible(False)
fig.text(.015,.015,'数据：用户本人 ANSYS Mechanical 2024 R2 模态求解的 DPF 原生位移/应力场；ζ=2%为后续随机响应假设，非模态试验结果。',fontsize=9,color='#94a3b8')
fig.tight_layout(rect=[0,.055,1,1]); fig.savefig(figdir/'01_候选A_20阶模态频率.png'); plt.close(fig)
# 2 stress clip
z=np.load(th/'signed_vm_history_MPa.npz',allow_pickle=True); hist=z['signed_vm'].item()['6_37156']; t=z['t']; imax=int(np.argmax(hist)); half=int(.055*stats['assumptions']['fs']); sl=slice(max(0,imax-half),min(len(hist),imax+half)); tt=t[sl]*1000; yy=hist[sl]
fig,ax=plt.subplots(figsize=(11,5.1)); ax.plot(tt,yy,color='#fb923c',lw=1.5,label='有符号 von Mises 应力（弹性外推）'); ax.axhline(1634,color='#fca5a5',ls='--',lw=1.3,label='ANSYS库屈服强度 1,634 MPa'); ax.axhline(1764,color='#ef4444',ls=':',lw=1.6,label='抗拉强度 1,764 MPa'); ax.axhline(701.43,color='#93c5fd',ls='-.',lw=1.1,label='一个合成分圈的平均 von Mises ≈701 MPa')
ax.axvline(t[imax]*1000,color='#e2e8f0',lw=.8,alpha=.5); ax.text(.985,.90,f'瞬时峰值 {hist[imax]:.1f} MPa\n（超过屈服与抗拉强度的弹性外推）',transform=ax.transAxes,ha='right',va='top',color='#fecaca',fontsize=10.0,bbox=dict(boxstyle='round,pad=.35',fc='#450a0a',ec='#f87171',alpha=.92))
ax.set_xlabel('一个合成分圈的局部时间 / ms'); ax.set_ylabel('等效应力代理 / MPa'); ax.grid(True); ax.set_xlim(tt.min(),tt.max()); ax.set_ylim(min(-80,yy.min()*1.08),max(3950,yy.max()*1.1));
ax.set_title('候选 A｜车轮轮毂端面根部（r≈67 mm）应力时程 · 峰值附近',fontsize=16.5,fontweight='bold',color='#f8fafc',pad=15)
ax.legend(loc='upper left',frameon=True,facecolor='#111827',edgecolor='#475569',fontsize=9.3,labelcolor='#e2e8f0'); ax.spines[['top','right']].set_visible(False)
fig.text(.015,.015,'注意：峰值已超过屈服/抗拉强度，线弹性应力不能当作真实局部应力；此图说明模型预测的早期塑性/过载风险，不是合格寿命曲线。',fontsize=9.2,color='#fca5a5')
fig.tight_layout(rect=[0,.055,1,1]); fig.savefig(figdir/'02_候选A_危险点应力时程峰值段.png'); plt.close(fig)
# 3 scenario bars + rainflow amplitude count
fig,(a1,a2)=plt.subplots(1,2,figsize=(13,5.6),gridspec_kw={'width_ratios':[1.22,1]})
order=['A_upper_smooth_basquin','E_nominal_no_mean','B_upper_basquin_Goodman','C_nominal_Goodman','D_conservative_Goodman']; labels=['A 最乐观：高强钢光滑基线\n不计平均应力','E 工程基线，不计平均应力','B 最乐观 Basquin + Goodman','C 名义工程 Basquin + Goodman','D 保守 Basquin + Goodman']; cols=['#22c55e','#84cc16','#f59e0b','#f97316','#ef4444']; vals=[dmg['results'][k]['worst']['life_laps'] for k in order]
a1.barh(range(len(order)),vals,color=cols,alpha=.92); a1.set_xscale('log'); a1.set_xlim(1e-3,100); a1.set_yticks(range(len(order))); a1.set_yticklabels(labels,fontsize=9.2); a1.invert_yaxis(); a1.grid(axis='x'); a1.set_xlabel('等效寿命 / 圈（对数轴）')
for i,v in enumerate(vals):
 txt=('≈ %.1f 圈'%v) if v>=.1 else ('≈ %.1f 个脉冲（%.4f 圈）'%(v*1000,v))
 a1.text(v*1.25,i,txt,va='center',ha='left',fontsize=10,color='#f1f5f9',fontweight='bold')
a1.axvline(44,color='#fbbf24',ls='--',lw=1.3); a1.text(53,.2,'比赛较少圈数 ~44',color='#fde68a',fontsize=9,rotation=90,va='top')
a1.set_title('不同 S-N / 平均应力假设下的筛查寿命',fontsize=13,fontweight='bold',color='#f8fafc',loc='left')
z=np.load(th/'cycles_row37156.npz'); amp=z['amplitude_MPa']; cnt=z['count']; bins=np.arange(0,2000,100); histc,_=np.histogram(amp,bins=bins,weights=cnt); mid=(bins[:-1]+bins[1:])/2
a2.bar(mid,histc,width=90,color='#38bdf8',alpha=.88); a2.set_yscale('log'); a2.set_xlabel('雨流应力幅值 / MPa'); a2.set_ylabel('加权循环数 / 圈（对数轴）'); a2.grid(axis='y'); a2.set_title('最危险点：1 个合成分圈的雨流幅值分布',fontsize=12.5,fontweight='bold',color='#f8fafc',loc='left')
a2.text(.04,.95,'总计约1,023个加权循环/圈\n最大幅值1,831 MPa\n多数为拉-拉 R≈0 循环',transform=a2.transAxes,va='top',color='#bae6fd',fontsize=9.5)
for ax in (a1,a2):
 ax.spines[['top','right']].set_visible(False)
fig.suptitle('候选 A｜随机振动疲劳筛查：形式寿命跨度大，但均远低于耐力要求',fontsize=17,fontweight='bold',color='#f8fafc',y=.99)
fig.text(.012,.012,'S-N均为透明假设情景，不是经试验标定的4140曲线；Goodman/Tresca等符号代理与超屈服外推使绝对寿命不能作为认证值。寿命=1/(一圈Miner损伤)。',fontsize=9,color='#94a3b8')
fig.tight_layout(rect=[0,.05,1,.955]); fig.savefig(figdir/'03_候选A_寿命情景与雨流分布.png'); plt.close(fig)
print(figdir)
