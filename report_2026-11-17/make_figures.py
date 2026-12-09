import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
OUT='/mnt/project-files/report_2026-11-17/figs/'
B,O,A,Y,GR='#2a78d6','#eb6834','#1baf7a','#eda100','#9a9a95'
INK,INK2='#0b0b0b','#52514e'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':INK2,'axes.labelcolor':INK,'xtick.color':INK2,'ytick.color':INK2,'axes.titleweight':'bold',
 'axes.titlesize':11,'axes.titlelocation':'left','savefig.dpi':200,'savefig.bbox':'tight','figure.facecolor':'white'})
def grid(ax,axis='x'):
    ax.grid(axis=axis,color='#e6e6e3',lw=0.8); ax.set_axisbelow(True)

# ---------- Fig 1: project scheme
fig,ax=plt.subplots(figsize=(12.5,5.6)); ax.axis('off'); ax.set_xlim(0,12.5); ax.set_ylim(0,5.6)
def box(x,y,w,h,t,fc,ec,fs=8.6,bold=False):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.02,rounding_size=0.08',fc=fc,ec=ec,lw=1))
    ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=fs,color=INK,weight='bold' if bold else 'normal',wrap=True)
cols=[('Данные',0.1,'#eef4fc',B),('Шаги 1–9 (Вадим, Ира)',2.35,'#eef4fc',B),('Шаги 10–11, гипотезы (ноябрь)',5.55,'#fdf0ea',O),('Шаг 12: Hi-C',9.0,'#eaf7f1',A)]
for t,x,fc,ec in cols: ax.text(x,5.3,t,fontsize=10,weight='bold',color=INK)
data=['HS68, 48 ч (Sayeed 2024)\nRNA, ATAC, ChIP TEAD1/H3K27ac,\nH3K27ac HiChIP; hg19',
      'NHDF, 72/96 ч (Rosencrance 2025)\nTT-seq + total RNA, 12 пар; hg38',
      'NHDF Hi-C (GSE284783)\n6 из 19 файлов: mock 72 ч,\nинфекция 72 и 96 ч',
      'Статьи (PubMed, 9 + 5)\nгипотезы Г1–Г9, A–D']
for i,t in enumerate(data): box(0.05,3.7-i*1.15,2.1,0.95,t,'#f6f6f4','#c3c2b7',7.6)
s1=['1. Воспроизведение статьи:\n12 панелей, 20/20 проверок','2. Ландшафт: 44 012 элементов,\n36 514 связей HiChIP',
    '3. Модель H1: буферирования нет,\nзнак обратный','4–5. Почему падают элементы\nбез TEAD1 (GC, каскад E-box)',
    '6–7. Механизм: важен размер\nвхода, не состав','8. Падение дистальное,\nне глобальное','9. Контакт — вторая ось']
for i,t in enumerate(s1): box(2.35,4.3-i*0.62,2.9,0.54,t,'#eef4fc',B,7.4)
s2=['10. Альтернативы: не артефакт сжатия;\nплатят частные входы, не супер-энхансеры','11. Нелинейные модели, 10 классов:\nплато R² 0,24–0,30; состав не нужен',
    'Гипотезы, очередь 1: мультипликативный\n«налог», k ≈ 0,5; защита GABPA/YY1','Гипотезы, очередь 2: TEAD1 непрерывен;\nH3K27ac падает у всех классов поровну']
for i,t in enumerate(s2): box(5.55,3.95-i*1.0,3.2,0.85,t,'#fdf0ea',O,7.6)
s3=['Тест 1: штраф не зависит\nот расстояния до энхансера','Тест 2: P(s) почти не меняется;\nдальние E–P теряются;\nседло −35%',
    'Признаки Hi-C меняют штраф\nлишь на −4…+6%']
for i,t in enumerate(s3): box(9.0,3.95-i*1.25,3.0,1.05,t,'#eaf7f1',A,7.8)
ax.text(6.25,0.05,'Итог: инфекция снижает выход всех дистальных энхансеров; ген теряет тем больше, чем больше у него независимых дистальных входов',
        ha='center',fontsize=9,weight='bold',color=INK)
fig.savefig(OUT+'fig01_scheme.png'); plt.close()

# ---------- Fig 6: benchmark
bm=pd.read_csv('/mnt/project-files/review/step11_nonlinear/model_benchmark.tsv',sep='\t')
ru={'OLS':'Линейная (OLS)','Ridge+splines':'Ridge на сплайнах','ElasticNet+pairwise':'Elastic net + пары','kNN (k=50)':'kNN (k = 50)',
    'SVR (RBF)':'SVR (RBF)','Random forest':'Случайный лес','Extra trees':'Extra trees','HistGB (step 11)':'HistGB',
    'LightGBM (dart-free, tuned-ish)':'LightGBM','MLP (64-32)':'MLP (64-32)','Ensemble (mean of 5)':'Ансамбль (5 моделей)'}
b=bm[bm.features=='B'].set_index('model'); a=bm[bm.features=='A'].set_index('model')
order=b.sort_values('HS68_R2').index
fig,axs=plt.subplots(1,2,figsize=(11,4.6),sharey=True)
y=np.arange(len(order))
for ax,col,ttl,xl in [(axs[0],'HS68_R2','А. HS68: R² вне выборки (отложенные хромосомы)','R²'),
                     (axs[1],'y_TT_72h_rho','Б. Перенос HS68 → NHDF TT-seq 72 ч','ρ Спирмена')]:
    ax.hlines(y,a.loc[order,col],b.loc[order,col],color='#c3c2b7',lw=2)
    ax.plot(a.loc[order,col],y,'o',ms=7,color=GR,mec='white',mew=1.5,label='A: только исходный ландшафт и промотор')
    ax.plot(b.loc[order,col],y,'o',ms=8,color=B,mec='white',mew=1.5,label='B: + изменения при инфекции')
    ax.set_title(ttl); ax.set_xlabel(xl); grid(ax)
axs[0].axvline(0.173,color=O,lw=1.2,ls='--'); axs[0].text(0.175,0.2,'модель 2\n(шаг 7)',color=O,fontsize=8)
axs[1].axvline(0.335,color=O,lw=1.2,ls='--'); axs[1].text(0.337,0.2,'модель 2',color=O,fontsize=8)
axs[0].set_yticks(y); axs[0].set_yticklabels([ru[m] for m in order])
axs[1].legend(loc='lower right',fontsize=8,frameon=False)
fig.suptitle('Модели всех классов упираются в одно плато: дело в признаках, а не в модели',x=0.01,ha='left',fontsize=12,weight='bold')
fig.tight_layout(); fig.savefig(OUT+'fig06_benchmark.png'); plt.close()

# ---------- Fig 7: drop-group tests
groups=['Размер входа\n(число + контакт)','Состав\n(доля TEAD1, мотивы, GC)','Доля TEAD1','Потеря TEAD1','Весь дистальный\nблок']
vals={'Ridge на сплайнах':[0.004,0.003,-0.001,0.000,0.049],'Случайный лес':[0.006,0.002,-0.003,-0.002,0.041],
      'LightGBM':[0.007,0.004,-0.002,-0.004,0.065],'MLP':[0.010,-0.003,-0.006,-0.008,0.040]}
fig,ax=plt.subplots(figsize=(9,4.2)); w=0.19; x=np.arange(len(groups))
for i,(k,v) in enumerate(vals.items()):
    ax.bar(x+(i-1.5)*w,v,w-0.02,color=[B,O,A,'#6250d6'][i],label=k)
ax.axhline(0,color=INK2,lw=0.8); ax.set_xticks(x); ax.set_xticklabels(groups,fontsize=8.5)
ax.set_ylabel('Потеря R² при удалении группы'); grid(ax,'y'); ax.legend(frameon=False,fontsize=8,ncol=4,loc='upper left')
ax.set_title('Ландшафт как целое нужен любой модели; состав и TEAD1-доля — ни одной')
fig.tight_layout(); fig.savefig(OUT+'fig07_dropgroups.png'); plt.close()

# ---------- Fig 8: batch 1
fig,axs=plt.subplots(1,2,figsize=(12,4.5),gridspec_kw={'width_ratios':[1.35,1]})
ax=axs[0]
rows=[('Есть TEAD1-элемент\n(нет / есть)',0.29,0.50,'p = 0,04'),('Доля E-box\n(≤ / > медианы)',0.56,0.46,'p = 0,001'),
      ('Доля AP-1\n(≤ / > медианы)',0.51,0.49,'n.s.'),('Потеря TEAD1\n(≤ / > медианы)',0.65,0.43,'p = 2e-11'),
      ('CGI-промотор\n(нет / да)',0.61,0.31,'p = 5e-12')]
for i,(l,k0,k1,p) in enumerate(rows):
    yy=len(rows)-1-i; ax.hlines(yy,min(k0,k1),max(k0,k1),color='#c3c2b7',lw=2)
    ax.plot(k0,yy,'o',ms=8,color=GR,mec='white',mew=1.5); ax.plot(k1,yy,'o',ms=8,color=B,mec='white',mew=1.5)
    ax.text(0.70,yy+0.22,p,va='center',fontsize=8,color=INK2)
ax.axvline(0.50,color=O,ls='--',lw=1.2); ax.text(0.505,-0.75,'общий k = 0,50 (спецификация S1; 0,21–0,58 по спецификациям)',fontsize=7.5,color=O)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1],fontsize=8.5); ax.set_xlim(0.2,0.82); ax.set_ylim(-0.9,4.5)
ax.set_xlabel('k — доля выхода, которую сохраняет энхансерный вход'); grid(ax)
ax.plot([],[],'o',color=GR,label='первая группа'); ax.plot([],[],'o',color=B,label='вторая группа'); ax.legend(frameon=False,fontsize=8,loc='lower left')
ax.set_title('А. «Налог» k по группам генов (HS68)')
ax=axs[1]
ds=['HS68','NHDF\ntot 72','NHDF\ntot 96','NHDF\nTT 72','NHDF\nTT 96']
lin=[-173,-655,-175,-1284,-498]; sat=[-258,-704,-221,-1369,-557]
d=np.array(sat)-np.array(lin)
ax.bar(range(5),d,0.6,color=B); [ax.text(i,v-3,f'{v:.0f}',ha='center',va='top',fontsize=8,color=INK) for i,v in enumerate(d)]
ax.set_xticks(range(5)); ax.set_xticklabels(ds,fontsize=8.5); ax.axhline(0,color=INK2,lw=0.8)
ax.set_ylabel('ΔAIC: насыщающая форма − лучшая линейная'); grid(ax,'y'); ax.set_ylim(-100,5)
ax.set_title('Б. Насыщающая форма лучше линейной: 5/5')
fig.tight_layout(); fig.savefig(OUT+'fig08_batch1.png'); plt.close()

# ---------- Fig 9: batch 2
fig,axs=plt.subplots(1,2,figsize=(11,4.2))
ax=axs[0]; dec=[1,2,3,4,5,10]; dT=[0.27,-0.12,-0.37,-0.61,-0.85,-2.16]; dA=[-0.04,-0.33,-0.50,-0.65,-0.77,-1.21]; pk=[0.01,0.02,0.05,0.20,0.62,1.00]
ax.plot(dec,dT,'-o',color=B,lw=2,ms=7,mec='white',label='ΔTEAD1 (непрерывный сигнал)')
ax.plot(dec,dA,'-o',color=O,lw=2,ms=7,mec='white',label='Δактивность элемента')
for x_,p in zip(dec,pk): ax.text(x_,0.55,f'{int(p*100)}%',ha='center',fontsize=8,color=INK2)
ax.text(0.6,0.75,'доля элементов с пиком TEAD1:',fontsize=8,color=INK2)
ax.axhline(0,color=INK2,lw=0.8); ax.set_xticks(dec); ax.set_xlabel('дециль исходного сигнала TEAD1 (6–9 в отчёте не приведены)')
ax.set_ylabel('медиана, log2 (HCMV / mock)'); ax.set_ylim(-2.4,0.95); grid(ax,'y'); ax.legend(frameon=False,fontsize=8,loc='lower left')
ax.set_title('А. TEAD1: континуум, а не «есть/нет»')
ax=axs[1]; cls=['Пик TEAD1','TEAD+AP-1,\nбез пика','Только мотив\nTEAD','Только AP-1']
k27=[-0.12,-0.08,-0.06,-0.06]; atac=[0.05,0.24,-0.21,0.34]; x=np.arange(4)
ax.bar(x-0.19,k27,0.36,color=B,label='ΔH3K27ac'); ax.bar(x+0.19,atac,0.36,color=O,label='ΔATAC')
ax.axhline(0,color=INK2,lw=0.8); ax.set_xticks(x); ax.set_xticklabels(cls,fontsize=8.5)
ax.set_ylabel('разница с классом «ни TEAD, ни AP-1»\n(поправки на GC и базовый сигнал)'); grid(ax,'y'); ax.legend(frameon=False,fontsize=8)
ax.set_title('Б. TF держат доступность, не H3K27ac')
fig.tight_layout(); fig.savefig(OUT+'fig09_batch2.png'); plt.close()

# ---------- Fig 10: Hi-C
ps=pd.read_csv('/mnt/user-data/uploads/paca_studying_hcmv/step12_hic_polymer/results/ps_curves.tsv',sep='\t')
ps=ps[ps.norm=='bal']; piv=ps.pivot(index='s_mid',columns='sample',values='P')
mock=piv[['mock72_r1','mock72_r2']].mean(axis=1)
fig,axs=plt.subplots(1,3,figsize=(13,4.2),gridspec_kw={'width_ratios':[1.3,1.2,0.8]})
ax=axs[0]
for smp,c,ls in [('inf72_r1',B,'-'),('inf72_r2',B,'--'),('inf96_r1',O,'-'),('inf96_r2',O,'--')]:
    ax.plot(piv.index,np.log2(piv[smp]/mock),ls,color=c,lw=2,label=smp.replace('inf','инф. ').replace('_r',' ч, реп. '))
ax.axhline(0,color=INK2,lw=0.8); ax.set_xscale('log'); ax.axvspan(5e4,1e6,color='#f2f2ef',zorder=0)
ax.text(2.2e5,0.24,'50 кб – 1 Мб:\nпочти без изменений',ha='center',fontsize=8,color=INK2)
ax.set_xlabel('геномное расстояние s, п.н.'); ax.set_ylabel('log2 P(s) инфекция / mock 72 ч'); grid(ax,'y')
ax.legend(frameon=False,fontsize=7.5,loc='lower left'); ax.set_title('А. Общая P(s) по геному (NHDF Hi-C)')
ax=axs[1]; bands=['<50 кб','50–200 кб','200–500 кб','>500 кб']
hichip=[0.25,0.00,-0.22,-0.39]; hic72=[0.10,-0.02,-0.12,-0.29]; exp=[0.03,0.03,0.05,0.00]; hic96=[0.23,-0.08,-0.17,-0.31]
x=np.arange(4); w=0.2
for i,(v,c,l) in enumerate([(hichip,'#6250d6','HiChIP HS68 (KR)'),(hic72,B,'Hi-C NHDF 72 ч'),(hic96,O,'Hi-C NHDF 96 ч'),(exp,GR,'ожидаемое из общей P(s), 72 ч')]):
    ax.bar(x+(i-1.5)*w,v,w-0.02,color=c,label=l)
ax.axhline(0,color=INK2,lw=0.8); ax.set_xticks(x); ax.set_xticklabels(bands); grid(ax,'y')
ax.set_ylabel('медиана Δконтакта на связях E–P, log2'); ax.legend(frameon=False,fontsize=7.5,loc='lower left')
ax.set_title('Б. Но дальние E–P-связи теряются')
ax=axs[2]; ss=pd.read_csv('/mnt/user-data/uploads/paca_studying_hcmv/step12_hic_polymer/results/saddle_strength.tsv',sep='\t').set_index('sample')
lab=['mock72_r1','mock72_r2','inf72_r1','inf72_r2','inf96_r1','inf96_r2']
ax.bar(range(6),ss.loc[lab,'mock_strength'],0.7,color=[GR,GR,B,B,O,O])
for i,v in enumerate(ss.loc[lab,'mock_strength']): ax.text(i,v+0.05,f'{v:.2f}',ha='center',fontsize=8)
ax.set_xticks(range(6)); ax.set_xticklabels(['mock\n72 r1','mock\n72 r2','инф.\n72 r1','инф.\n72 r2','инф.\n96 r1','инф.\n96 r2'],fontsize=8)
ax.set_ylabel('сила седла (AA+BB)/2AB'); grid(ax,'y'); ax.set_title('В. Компартменты слабеют на ~35%')
fig.tight_layout(); fig.savefig(OUT+'fig10_hic.png'); plt.close()

# ---------- Fig 11: penalty vs Hi-C features
ds=['HS68','NHDF tot 72','NHDF tot 96','NHDF TT 72','NHDF TT 96']
base=[-0.121,-0.088,-0.083,-0.127,-0.104]; hic=[-0.116,-0.087,-0.081,-0.124,-0.110]; hicdc=[-0.123,-0.093,-0.087,-0.130,-0.115]
nodc=[-0.136,-0.102,-0.090,-0.139,-0.119]; withdc=[-0.116,-0.087,-0.075,-0.123,-0.108]
fig,axs=plt.subplots(1,2,figsize=(11,4),sharey=True); y=np.arange(5)[::-1]
ax=axs[0]
for v,c,l,off in [(base,GR,'без признаков Hi-C',0.2),(hic,B,'+ E1, ΔE1, изоляция, вирусный контакт',0),(hicdc,O,'+ ещё Δконтакта HiChIP',-0.2)]:
    ax.plot(v,y+off,'o',ms=8,color=c,mec='white',mew=1.5,label=l)
ax.set_yticks(y); ax.set_yticklabels(ds); ax.axvline(0,color=INK2,lw=0.8); ax.set_xlim(-0.16,0.005); ax.set_ylim(-1.6,4.5); grid(ax)
ax.set_xlabel('штраф: коэффициент l_sum_cc'); ax.legend(frameon=False,fontsize=7.5,loc='lower left'); ax.set_title('А. Признаки Hi-C не объясняют штраф (−4…+6%)')
ax=axs[1]
for v,c,l,off in [(nodc,GR,'без потери контакта',0.12),(withdc,B,'+ потеря контакта гена (dC_gene)',-0.12)]:
    ax.plot(v,y+off,'o',ms=8,color=c,mec='white',mew=1.5,label=l)
ax.axvline(0,color=INK2,lw=0.8); grid(ax); ax.set_xlabel('штраф: коэффициент l_sum_cc')
ax.legend(frameon=False,fontsize=7.5,loc='lower left'); ax.set_title('Б. Потеря контакта объясняет ~10–17%')
fig.tight_layout(); fig.savefig(OUT+'fig11_penalty_hic.png'); plt.close()
print('done')
