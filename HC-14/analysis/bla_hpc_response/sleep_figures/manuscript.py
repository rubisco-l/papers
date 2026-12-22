"""Paper numbering. Run from project root with the original caches."""
from zipfile import ZipFile, ZIP_DEFLATED
import numpy as np
import pandas as pd
import plot
from panels import layouts
root=plot.P/'manuscript'
root.mkdir(exist_ok=True)
def render(f,name):
 first=name=='fig1'
 groups=layouts[name]
 txt=list(f.texts)
 extras={}
 def note(key,x,y,s):
  extras.setdefault(key,[]).append(f.text(x,y,s,ha='center',fontsize=9,color=plot.muted))
 def legend(i,x,y):
  f.legends[i].set_bbox_to_anchor((x,y),transform=f.transFigure)
 if first:
  keys=['1D','3A','3B','3C','3D']
  legend(0,.879,.657)
  legend(1,.264,.022)
  note('3D',.754,.022,'Bars show medians. Phase P values vs. shuffle are unadjusted.')
 else:
  keys=['4A','4B',None,'4C','4D']
  v=pd.read_csv(plot.P/'fig2/units.csv').query('type==2').reset_index(drop=True)
  ordered=v.sort_values(['post_class','post_z'],ascending=False,kind='stable')
  assert ordered.post_class.value_counts().to_dict()=={1:2,0:89,-1:15}
  ordered[['session','shank','cluster','post_class','pre_z','post_z']].to_csv(root/'row_order.csv',index=False)
  for i in [2,5]:
   a=f.axes[i];im=a.images[0];im.set_data(im.get_array()[ordered.index,:])
   for y in [2.5,91.5]:a.axhline(y,color=plot.ink,lw=.75)
   for lo,hi,c in [(.5,2.5,plot.red),(2.5,91.5,'#bdcbd6'),(91.5,106.5,plot.blue)]:
    a.plot([-261,-261],[lo,hi],color=c,lw=3,clip_on=False,solid_capstyle='butt')
   a.tick_params(axis='y',pad=7)
  txt[7].set_text('Post class   /   Up (2) · Not significant (89) · Down (15)')
  txt[7].set_fontsize(9)
  note('4A',.294,.551,'Solid, real events   /   Dashed, shuffle   /   Gray band, 95% range')
  note('4B',.765,.551,'Both phases sorted by Post class, then by decreasing Post Z')
  for i,x,y in [(12,.043,.504),(13,.076,.504),(14,.27,.11),(15,.53,.504),(16,.563,.504),(17,.757,.11)]:
   txt[i].set_position((x,y))
  txt[16].set_text('Hippocampal SWR modulation in Post')
  txt[17].set_fontsize(8.5)
  f.axes[8].set_position([.114,.202,.32,.258])
  f.axes[9].set_position([.606,.289,.32,.166])
  f.axes[10].set_position([.56,.118,.401,.101])
  legend(0,.27,.145)
  f.legend(handles=[plot.Line2D([],[],marker='o',ls='',color=c,label=r) for r,c in plot.rats.items()],ncol=3,loc='center',bbox_to_anchor=(.765,.243),fontsize=9)
 for key,(_,tt) in zip(keys,groups):
  if key:txt[tt[0]].set_text(key[-1])
 number='3' if first else '4'
 for target in [k for k in keys if k]+[number]:
  full=len(target)==1
  ix=[j for j,k in enumerate(keys) if k and k.startswith(target)]
  for i,a in enumerate(f.axes):a.set_visible(any(i in groups[j][0] for j in ix))
  for i,t in enumerate(txt):t.set_visible(any(i in groups[j][1] for j in ix))
  for k,notes in extras.items():
   for t in notes:t.set_visible(k.startswith(target))
  for i,l in enumerate(f.legends):
   if first:
    l.set_visible(full or (target in ('3A','3B') if i==0 else target in ('3C','3D')))
    if i==0:legend(i,.395 if target=='3A' else .879,.657)
    else:legend(i,.75 if target=='3D' else .264,.022)
   else:l.set_visible(full or target==['4C','4D'][i])
  if first and target=='3C':note('3C',.264,-.006,'Bars show medians. Phase P values vs. shuffle are unadjusted.')
  if first and target=='3D':extras['3D'][0].set_y(-.006)
  if first and full:
   extras['3C'][0].set_visible(False);extras['3D'][0].set_y(.022)
  dest=root/('Fig'+target[0]);dest.mkdir(exist_ok=True)
  for ext in ['png','pdf','svg']:
   f.savefig(dest/f'Fig{target}.{ext}',dpi=320,bbox_inches='tight',pad_inches=.16,facecolor='white')
 plot.plt.close(f)
if __name__=='__main__':
 plot.save=render
 plot.check(write_tables=False)
 with ZipFile(root/'Figures.zip','w',ZIP_DEFLATED) as z:
  for p in sorted(root.glob('Fig?/*.*')):z.write(p,p.relative_to(root))
  assert len(z.namelist())==33
  z.write(root/'row_order.csv','row_order.csv')
