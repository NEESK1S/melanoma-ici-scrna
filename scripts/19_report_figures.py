"""Draw the report figures and patient-level diagnostic from the saved data."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch
import numpy as np, csv, json, hashlib
from matplotlib.transforms import Bbox
from matplotlib import font_manager
OUT=Path(__file__).resolve().parent
import argparse
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--tables',type=Path,default=OUT.parent/'results/tables/revision4')
    cli.add_argument('--out',type=Path,default=OUT.parent/'results/figures/report')
    args=cli.parse_args()
    TABLES,OUT=args.tables,args.out
    OUT.mkdir(parents=True,exist_ok=True)
def read(path):
    with (TABLES/path).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def graph(w,h):
    global W,H,fig
    W,H=w*72,h*72
    fig=plt.figure(figsize=(w,h))
def axes(x,y,w,h):return fig.add_axes((x/W,y/H,w/W,h/H))
def label(x,y,t,sz=8,**kw):fig.text(x/W,y/H,t,fontsize=sz,va='center',**kw)
def save(n):
    fig.savefig(OUT/f'Figure_{n}.png',dpi=460,facecolor='white')
    fig.savefig(OUT/f'preview_{n}.png',dpi=155,facecolor='white')
    plt.close(fig)
def design():
    graph(6.6,1.60)
    a=axes(0,0,W,H);a.set_xlim(0,W);a.set_ylim(0,H);a.axis('off')
    stages=[
      ('1. Discovery','Liu cohort\nBulk RNA-seq\n118 patients'),
      ('2. Selection','8 gene selectors\n20 panel sizes\n5-fold CV × 10'),
      ('3. Final fit','Refit in Liu\nFix genes, scaling,\nweights and cutoff'),
      ('4. Validation','Hugo, Riaz, Gide\n118 patients'),
      ('5. Cell states','Single-cell data\nWhich cells express\nthe five genes?')]
    gap=11.4; w=(W-8-gap*4)/5
    checks=[]
    for i,(header,text) in enumerate(stages):
        x=4+(w+gap)*i
        a.add_patch(FancyBboxPatch((x,8),w,H-16,boxstyle='round,pad=0,rounding_size=2.9',facecolor=('#DCE7F9' if i<3 else '#E3F1DE' if i==3 else '#EFE4F4'),lw=.9,edgecolor='#545454'))
        for line,fontsize,y,weight in [(header,9.15,88,'bold'),(text,8.03,43,'normal')]:
            obj=a.text(x+w/2,y,line,fontsize=fontsize,ha='center',va='center',linespacing=1.41,weight=weight)
            checks.append((obj,w-5.2))
        if i:a.add_patch(FancyArrowPatch((x-gap+.85,H/2),(x-.75,H/2),arrowstyle='-|>',lw=1.1,color='#555555',mutation_scale=8,shrinkA=0,shrinkB=0))
    fig.canvas.draw()
    for ob,limit in checks:
        width=ob.get_window_extent().width/fig.dpi*72
        if width>limit:ob.set_fontsize(ob.get_fontsize()*limit/width)
    save(1)
def results():
    graph(6.9,2.607)
    methods=['ANOVA F (t-test)','Mutual information','Spearman correlation','Recursive elimination','L1 logistic regression','Elastic net','Random forest','Gradient boosted trees']
    cv=read('cv_summary.tsv')
    byname={r['method'].split(': ')[1].lower():r['method'] for r in cv}
    order=[byname[m.lower().replace('recursive elimination','recursive feature elimination')] for m in methods]
    cols=list(range(5,101,5))
    out={(r['method'],int(r['n_genes'])):float(r['balanced_accuracy']) for r in cv}
    values=np.array([[out[k,c] for c in cols] for k in order])
    sel,=[r for r in cv if r['chosen']=='True']
    peak=max(cv,key=lambda v:float(v['balanced_accuracy']))
    assert (sel['n_genes'],peak['n_genes'])==('5','95') and len(out)==160
    assert .5 <= values.min() and values.max() <= .62
    assert (sel['method'],sel['balanced_accuracy'])==('Filter: Spearman correlation','0.594')
    assert (peak['method'],peak['balanced_accuracy'])==('Filter: ANOVA F (t-test)','0.604')
    label(5,177,'a',10.4,weight='bold')
    label(83,177,'Gene selection in Liu',9.0,weight='bold')
    a=axes(83,31,141,133)
    grid=a.pcolormesh(np.arange(21)-.5,np.arange(9)-.5,values,cmap='Blues',
                      vmin=.50,vmax=.62,shading='flat',edgecolors='face',linewidth=.05)
    a.invert_yaxis()
    shown={'ANOVA F (t-test)':'ANOVA F','Spearman correlation':'Spearman','L1 logistic regression':'L1 logistic','Gradient boosted trees':'Gradient boosting'}  # labels as in Table 2
    a.set_xticks(range(0,20,2),range(5,100,10));a.set_yticks(range(8),[shown.get(m,m) for m in methods])
    a.set_xlabel('Genes per panel (5–100)',fontsize=8.1,labelpad=3.2)
    a.tick_params(axis='y',length=0,pad=3.65,labelsize=7.55)
    a.tick_params(axis='x',length=2.4,width=.53,pad=2.8,labelsize=7.4)
    for spine in a.spines.values():spine.set_visible(False)
    for y in [2.5,3.5]:a.axhline(y,color='white',lw=1.4)
    for row,c in ((sel,orange),(peak,'#101820')):
        x=cols.index(int(row['n_genes']));y=order.index(row['method'])
        for stroke,wt in [('white',2.05),(c,1.33)]:
            a.add_patch(Rectangle((x-.42,y-.46),.84,.92,fill=False,edgecolor=stroke,
                                  lw=wt,clip_on=False,joinstyle='miter'))
    cb=fig.colorbar(grid,cax=axes(230,31,6.2,133),ticks=[.50,.54,.58,.62],format='%.2f')
    cb.solids.set_rasterized(False)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7.35,length=2.4,pad=2.2,width=.55)
    cb.set_label('Mean balanced accuracy',fontsize=7.7,labelpad=3.7)
    b=axes(0,0,W,H);b.set_xlim(0,W);b.set_ylim(0,H);b.axis('off')
    label(283,177,'b',10.4,weight='bold')
    label(300,177,'Observed and predicted response rates',9,weight='bold')
    b.plot(308,158,marker='o',ms=5.9,mfc=blue,mec=blue)
    label(316,158,'Observed',7.8)
    b.plot(377,158,marker='D',ms=5.3,mfc=orange,mec=orange)
    label(385,158,'Predicted (cutoff 0.5)',7.8)
    left,width=326,151
    def scale(proportion):return left+width*proportion
    for j,(name,n,scores,obs,pred) in enumerate(cohorts):
        row=125-36*j
        label(289,row,name,8.2,weight='bold')
        b.plot([scale(obs.mean()),scale(pred.mean())],[row,row],lw=1.55,
               color='#9CAAB5',solid_capstyle='butt',zorder=1)
        for flags,mark,col,sz in [(obs,'o',blue,6.3),(pred,'D',orange,5.65)]:
            x=scale(flags.mean())
            b.plot(x,row,marker=mark,ms=sz,mfc=col,mec=col,zorder=3)
            label(x,row+10.4,f'{flags.sum()}/{n}',7.8,ha='center')
    b.plot([left,scale(1)],[31,31],lw=.64,color=ink)
    for q in [0,.25,.5,.75,1]:
        b.plot([scale(q)]*2,[31,28.5],lw=.54,color=ink)
        label(scale(q),21.6,str(round(100*q)),7.4,ha='center')
    label(scale(.5),11.4,'Responders (% of patients)',8.1,ha='center')
    export_art('Figure_2','Gene selection in Liu and observed versus predicted response rates in three external cohorts')
    fig.savefig(OUT/'preview_2.png',dpi=175,facecolor='white')
    fig.savefig(OUT/'Figure_2b.png',bbox_inches=Bbox.from_extents(277/72,0,W/72,H/72),dpi=260,facecolor='white')
    plt.close(fig)

def export_art(file,description):
    fig.savefig(OUT/f'{file}.png',dpi=600,facecolor='white',metadata={'Description':description})
    fig.savefig(OUT/f'{file}.pdf',facecolor='white',metadata={'CreationDate':None,'Title':description})
    fig.savefig(OUT/f'{file}.svg',facecolor='white',metadata={'Date':None,'Title':description})
def read_patients():
    modelpath=TABLES/'locked_model.json'
    provenance=json.loads((TABLES/'external/provenance.json').read_text())
    assert hashlib.sha256(modelpath.read_bytes()).hexdigest()==provenance['model_sha256']
    cut=json.loads(modelpath.read_text())['threshold']
    rows=read('external/validation_predictions.tsv')
    assert cut==.5 and len(rows)==len({(r['cohort'],r['sample']) for r in rows})==118
    data=[]
    with (OUT/'Figure_2b_data.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['cohort','n','observed_R','predicted_R','observed_percent','predicted_percent',
                    'cutoff','true_positive','false_positive','true_negative','false_negative'])
        for cohort in read('external/validation.tsv'):
            c=cohort['cohort']
            part=sorted([r for r in rows if c in (r['cohort'],'pooled')],key=lambda r:-float(r['prob_responder']))
            n=len(part);p=np.array([float(r['prob_responder']) for r in part])
            y=np.array([int(r['response']) for r in part])
            assert set(y)=={0,1} and ((p>=0)&(p<=1)).all()
            z=(p>=cut).astype(int)
            tp=int(z[y==1].sum());fp=int(z[y==0].sum())
            tn=int((1-z[y==0]).sum());fn=int((1-z[y==1]).sum())
            assert int(cohort['n'])==n and int(cohort['responders'])==y.sum()
            gt=p[y==1,None]-p[y==0]
            assert np.allclose([(tp+tn)/n,tp/(tp+fn),tn/(tn+fp),np.mean(gt>0)+.5*np.mean(gt==0)],
                               [float(cohort[k]) for k in ('accuracy','sensitivity','specificity','AUROC')])
            if c=='pooled':
                assert (tp,fp,tn,fn)==(23,45,30,20)
                continue
            w.writerow([c.title(),n,int(y.sum()),int(z.sum()),f'{100*y.mean():.4f}',f'{100*z.mean():.4f}',
                        cut,tp,fp,tn,fn])
            data.append((c.title(),n,p,y,z))
    assert [(c,n,y.sum(),z.sum()) for c,n,p,y,z in data]==[('Hugo',26,14,26),('Riaz',51,10,42),('Gide',41,19,0)]
    return data

def patient_detail():
    """Diagnostic view with a common 0–1 score axis and one column per patient in each cohort."""
    graph(6.9,4.76)
    a=axes(0,0,W,H);a.set_xlim(0,W);a.set_ylim(0,H);a.axis('off')
    left,right=81,449
    label(7,H-12,'Observed and predicted response by patient',11.2,weight='bold')
    label(7,H-28,'Each column is one patient. Within each cohort, patients are ordered from highest to lowest model score.',8.35)
    light='#D6DFE5'
    for xx,c,txt in [(81,blue,'Response'),(156,light,'No response')]:
        a.add_patch(Rectangle((xx,H-48),9,7,facecolor=c,ec='none'))
        label(xx+13,H-44.5,txt,8.1)
    a.plot([242,257],[H-44.5]*2,lw=1.4,color=orange)
    label(262,H-44.5,'Model score',8.05)
    a.plot([348,363],[H-44.5]*2,lw=.8,ls=(0,(3,1.8)),color=grey)
    label(367,H-44.5,'Cutoff (0.5)',8.05)
    label(474,H-44.5,'R / n',8.05,ha='center')
    for j,(name,n,scores,obs,pred) in enumerate(cohorts):
        base=H-98-j*91
        ht=34;dx=(right-left)/n
        x=left+dx*(.5+np.arange(n))
        label(7,base+ht-1,name,9.45,weight='bold')
        a.plot([left,left],[base,base+ht],lw=.55,color=ink)
        for t in [0,.5,1]:
            h=base+ht*t
            a.plot([left-2.8,left],[h,h],lw=.55,color=ink)
            label(left-5.5,h,f'{t:g}',7.6,ha='right')
        a.plot([left,right],[base+ht*.5]*2,lw=.8,ls=(0,(3,1.8)),color=grey)
        a.plot(x,base+ht*scores,lw=1.05,color=orange,marker='o',ms=2.1,mew=.2,mfc=orange,mec=orange)
        for row,who,flag in [(base-13,'Observed',obs),(base-26,'Predicted',pred)]:
            label(left-6,row,who,8,ha='right')
            for i,r in enumerate(flag):
                a.add_patch(Rectangle((left+i*dx+.26,row-5.95),dx-.52,11.90,
                                      facecolor=blue if r else light,edgecolor='none'))
            label(474,row,f'{flag.sum()}/{n}',8.55,ha='center')
    label(7,9,'R / n gives the observed or predicted number of responders out of all patients in that cohort.',7.9)
    export_art('Patient_detail','Model scores, observed and predicted response by patient in Hugo, Riaz and Gide')
    fig.savefig(OUT/'Patient_detail_preview.png',dpi=175,facecolor='white')
    plt.close(fig)
if __name__=='__main__':
    design()
    ink,blue,orange,grey='#16212B','#115B88','#C55219','#596873'
    available={f.name for f in font_manager.fontManager.ttflist}
    family=next(t for t in ['Arial','Liberation Sans','DejaVu Sans'] if t in available)
    settings={'font.family':family,'text.color':ink,'axes.labelcolor':ink,
              'axes.edgecolor':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,
              'svg.fonttype':'none','svg.hashsalt':'CMUgroup8'}
    with matplotlib.rc_context(settings):
        cohorts=read_patients()
        results()
        patient_detail()
