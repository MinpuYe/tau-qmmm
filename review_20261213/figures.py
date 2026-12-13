from pathlib import Path
import os,json,csv,shutil
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
w=Path(__file__).resolve().parent
root=w.parents[1]
os.chdir(w)
t=json.load(open('plot_data.json'))
g=list(csv.DictReader(open('geometry_audit.csv')))
assert len(g)==len(t)==26
bb=[]
for i,r in enumerate(t):
 assert i==r['point']==int(g[i]['point'])
 for k,l in zip(['rc_A','d_PG_O3B_A','d_OG_H_A','d_H_O1G_A','attack_angle_deg','proton_angle_deg'],['d_OG_PG','d_PG_O3B','d_OG_H','d_H_O1G','angle_OG_PG_O3B','angle_OG_H_O1G']):
  assert abs(r[k]-float(g[i][l]))<1e-6
 p=root/f'01_Ser396/05_QM-MM修正与约束放松_20261201/corrected_inputs/pt{i:02d}'
 q=np.loadtxt(p/'qm_region.xyz',skiprows=2,usecols=(1,2,3))
 mm=np.loadtxt(p/'envA.q',skiprows=1)
 lines=next((root/'01_Ser396/02_结构/扫描几何_26点').glob(f'point_{i:02d}*')).read_text().splitlines()
 o,=[np.array(list(map(float,l[30:54].split()))) for l in lines if l.startswith('ATOM') and l[12:16].strip()=='O' and l[17:20]=='SER' and l[21]=='D' and int(l[22:26])==4]
 assert np.min(np.linalg.norm(mm-[-.51,*o],axis=1))<1e-6
 v=o-q[49]
 def ang(j):
  u=q[j]-q[49];return np.degrees(np.arccos(u@v/np.linalg.norm(u)/np.linalg.norm(v)))
 bb.append([i,*o,np.linalg.norm(v),ang(48),ang(31),np.linalg.norm(q[48]-q[31])])
np.savetxt('carbonyl.csv',bb,delimiter=',',header='point,O_x,O_y,O_z,H_Ocarbonyl_A,OG_H_Ocarbonyl_deg,O1G_H_Ocarbonyl_deg,OG_O1G_A',comments='')
def col(k):return np.array([r[k] if r[k]!=None else np.nan for r in t])
def geo(k):return np.array([float(r[k]) for r in g])
x=np.arange(26)
e=col('new_relative_kcal')
assert np.max(np.abs(e-(col('new_E_hartree')-t[0]['new_E_hartree'])*627.5094740631))<1e-6

# ---- bright journal style: hollow white-face markers, vivid palette, full box, bold labels ----
PAL=['#1F8FC4','#E67E3C','#00A087','#B03A6E','#2E9E5B','#7A4FB0']
MARK=['o','s','^','D','v','P']
BAND='#DCEAF3'
mpl.rcParams.update({
 'font.size':9,'pdf.fonttype':42,'ps.fonttype':42,
 'font.family':'sans-serif',
 'font.sans-serif':['Arial','Helvetica','Liberation Sans','Nimbus Sans','DejaVu Sans'],
 'axes.linewidth':1.1,'axes.edgecolor':'#222222',
 'axes.labelcolor':'#172c44','axes.labelweight':'bold',
 'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlesize':10,
 'legend.fontsize':8,'legend.frameon':True,'legend.facecolor':'white',
 'legend.edgecolor':'#8a8a8a','legend.framealpha':1.0,'legend.borderpad':0.4,
 'xtick.direction':'in','ytick.direction':'in',
 'xtick.major.size':4.0,'ytick.major.size':4.0,
 'xtick.major.width':1.0,'ytick.major.width':1.0,
 'xtick.minor.size':2.2,'ytick.minor.size':2.2,
 'lines.linewidth':1.5,
})
def save(n):
 plt.savefig(f'F{n}.pdf',bbox_inches='tight',pad_inches=.07)
 plt.savefig(f'F{n}.png',bbox_inches='tight',pad_inches=.07,dpi=300)
 plt.close()
def bold_ticks(ax):
 for lb in list(ax.get_xticklabels())+list(ax.get_yticklabels()):
  lb.set_fontweight('bold')
def place_legend(ax,ncol):
 """Return a legend placed in a corner with no data, or None if none fits."""
 for loc in ('upper right','upper left','lower right','lower left'):
  leg=ax.legend(loc=loc,frameon=True,ncol=ncol,handlelength=1.8,handletextpad=.6,borderaxespad=.5)
  ax.figure.canvas.draw()
  rend=ax.figure.canvas.get_renderer()
  box=leg.get_window_extent(rend)
  hit=False
  for ln in ax.get_lines():
   xy=np.asarray(ln.get_xydata(),dtype=float)
   if xy.size==0: continue
   pts=ax.transData.transform(xy)
   ok=(pts[:,0]>=box.x0-3)&(pts[:,0]<=box.x1+3)&(pts[:,1]>=box.y0-3)&(pts[:,1]<=box.y1+3)
   if np.any(ok): hit=True; break
  if not hit: return leg
 leg.remove()
 return None
def _style_ax(ax,yl):
 ax.set_ylabel(yl)
 ax.set_xticks([0,5,10,15,20,23,25])
 ax.axvspan(23,24,color=BAND,alpha=.85,zorder=-2)
 ax.xaxis.set_minor_locator(AutoMinorLocator())
 ax.yaxis.set_minor_locator(AutoMinorLocator())
 ax.tick_params(which='minor',direction='in')
 bold_ticks(ax)
def plot(ax,series,title,yl,zero=False):
 ax.set_title(title,pad=8)
 _style_ax(ax,yl)
 if zero: ax.axhline(0,ls=':',color='#9a9a9a',lw=.8,zorder=0)
 for j,item in enumerate(series):
  y,name=item[0],item[1]
  ls=item[2] if len(item)>2 else '-'
  c=PAL[j]; mk=MARK[j]
  ax.plot(x,y,color=c,linestyle=ls,linewidth=1.5,marker=mk,markersize=5.2,
          markerfacecolor='white',markeredgecolor=c,markeredgewidth=1.3,label=name,zorder=3)
 y0,y1=ax.get_ylim(); r=y1-y0
 ncol=min(3,len(series))
 for top in (.20,.26,.32,.40,.48):
  ax.set_ylim(y0-.10*r,y1+top*r)
  if place_legend(ax,ncol) is not None: return
 place_legend(ax,ncol)
def grid(n):return plt.subplots(n,1,figsize=(6.45,2.18*n),layout='constrained')
def end(n):axes[-1].set_xlabel('Scan index');bold_ticks(axes[-1]);save(n)
shutil.copy2(root/'deliverables/paper_final/figures_final5_20261119/fig1_complex_structure_updated.png','F1.png')
fig,ax=plt.subplots(figsize=(6.6,2.4));ax.axis('off')
rows=[['ATP',"C5′","O5′",42,50,'0.96'],['Ser396','Cα','Cβ',45,51,'1.09'],['Lys85','Cα','Cβ',0,52,'1.09'],['Asp200','Cα','Cβ',24,53,'1.09'],['Asn186','Cα','Cβ',16,54,'1.09']]
tab=ax.table(cellText=rows,colLabels=['Group','MM partner','QM anchor','QM index','Link H index','Length (Å)'],loc='center',cellLoc='center',colWidths=[.18,.19,.18,.16,.2,.18]);tab.auto_set_font_size(False);tab.set_fontsize(9);tab.scale(1.13,1.6)
for (i,j),c in tab.get_celld().items():
 c.set_edgecolor('white');c.set_facecolor('#1d435e' if not i else '#e2eef4' if i%2 else '#f3f7fa')
 c.get_text().set_color('white' if not i else '#183849')
 if not i: c.get_text().set_weight('bold')
ax.text(.5,1.07,'QM anchor   →   link H   →   omitted MM partner',transform=ax.transAxes,ha='center',color='#14598b',weight='bold');save(2)
fig,axes=grid(2)
plot(axes[0],[(e,'Corrected caps')],'a   Embedded electronic energy','ΔE (kcal/mol)',zero=True)
plot(axes[1],[(col('rc_A'),'Pγ–Oγ'),(col('d_PG_O3B_A'),'Pγ–O3β')],'b   Phosphorus–oxygen distances','Distance (Å)');end(3)
fig,axes=grid(3)
plot(axes[0],[(geo('d_Mg1_O3B'),'Mg1'),(geo('d_Mg2_O3B'),'Mg2')],'a   Metal contacts to O3β','Distance (Å)')
plot(axes[1],[(col('d_OG_H_A'),'Oγ'),(col('d_H_O1G_A'),'O1γ'),(np.array(bb)[:,4],'Backbone O')],'b   Distances from the tracked H','Distance (Å)')
plot(axes[2],[(col('attack_angle_deg'),'Oγ–Pγ–O3β'),(col('proton_angle_deg'),'Oγ–H–O1γ')],'c   Attack and proton alignment','Angle (°)');end(4)
fig,axes=grid(2)
plot(axes[0],[(e,'Corrected','-'),(col('old_relative_kcal'),'Reversed (diagnostic only)','--')],'a   Each series referenced to its own point 0','ΔE (kcal/mol)',zero=True)
plot(axes[1],[(col('relative_change_kcal'),'Corrected minus reversed')],'b   Effect of cap orientation','ΔΔE (kcal/mol)');end(5)
fig,axes=plt.subplots(2,2,figsize=(6.65,4.25),layout='constrained')
ix=[0,8,13,18,22,23,24,25]
bar_col=[PAL[0]]*6+[PAL[1]]*2
for ax,k,title in zip(axes.flat,['rc_A','d_PG_O3B_A','d_OG_H_A','d_H_O1G_A'],['a   Pγ–Oγ','b   Pγ–O3β','c   Oγ–H','d   O1γ–H']):
 y=col(k)[ix];ax.bar(range(8),y,color=bar_col,linewidth=0)
 ax.set_xticks(range(8),ix);ax.set_xlabel('Selected scan index');ax.set_ylabel('Distance (Å)');ax.set_title(title,pad=8);ax.set_ylim(0,max(y)*1.30)
 ax.xaxis.set_minor_locator(AutoMinorLocator());ax.tick_params(which='minor',direction='in')
 bold_ticks(ax)
 for j,v in enumerate(y):ax.text(j,v+.030*max(y),f'{v:.2f}',ha='center',fontsize=7.4,fontweight='bold')
save(6)
fig,axes=grid(3)
for ax,ns,title in zip(axes,[['PG'],['H'],['O3B','OG','O1G']],['a   Phosphorus','b   Tracked hydrogen','c   Oxygen atoms']):plot(ax,[(col('new_q_'+k),k) for k in ns],title,'Charge (e)')
end('S1')
fig,axes=grid(2)
for ax,ns,title in zip(axes,[['PG_O3B','PG_OG'],['OG_H','O1G_H']],['a   Phosphorus–oxygen pairs','b   Hydrogen–oxygen pairs']):
 plot(ax,[(col('new_BO_'+k),k.replace('_','–')) for k in ns],title,'Mayer bond order');ax.set_ylim(0,1.0);bold_ticks(ax)
end('S2')
print('Verified 26 frames and 26 MM carbonyl charges. Eight figure assets ready.')
