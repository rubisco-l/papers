"""Redraw individual panels from the original artists, retaining vector text."""
from zipfile import ZipFile, ZIP_DEFLATED
import matplotlib.pyplot as plt
import plot

# Axes and figure-level text in construction order.
layouts={
 'fig1': [([0],[2,3]),([1,2],[4,5,6]),([4,5],[9,10,11]),([3],[7,8]),([6],[12,13])],
 'fig2': [([0,1,3,4],[2,3,4,8]),([2,5,6],[5,6,7,9]),([7],[10,11]),([8],[12,13,14]),([9,10],[15,16,17])]
}
root=plot.P/'panels'
def export(f,name):
 folder=root/name
 folder.mkdir(exist_ok=True,parents=True)
 original=list(f.texts)
 for letter,(aa,tt) in zip('ABCDE',layouts[name]):
  assert original[tt[0]].get_text()==letter
  for i,a in enumerate(f.axes):a.set_visible(i in aa)
  for i,t in enumerate(original):t.set_visible(i in tt)
  for l in f.legends:l.set_visible(False)
  x,y=original[tt[0]].get_position()
  notes=[]
  def note(xx,yy,s):
   notes.append(f.text(xx,yy,s,ha='center',fontsize=9,color=plot.muted))
  if name=='fig1':
   if letter in 'BC':
    l=f.legends[0];l.set_bbox_to_anchor((x+.352,y),transform=f.transFigure);l.set_visible(True)
   if letter in 'DE':
    l=f.legends[1];l.set_bbox_to_anchor((x+.233,.026),transform=f.transFigure);l.set_visible(True)
    note(x+.233,-.006,'Bars show medians. Phase P values vs. shuffle are unadjusted.')
  elif letter=='A':
   note(.294,.548,'Solid line, real events   /   Dashed line, shuffle   /   Gray band, 95% range')
  elif letter=='C':f.legends[0].set_bbox_to_anchor((.27,.272),transform=f.transFigure);f.legends[0].set_visible(True)
  elif letter=='D':
   l=f.legends[0];l.set_bbox_to_anchor((.765,.251),transform=f.transFigure);l.set_visible(True)
   original[14].set_position((.765,.224))
  elif letter=='E':
   handles=[plot.Line2D([],[],marker='o',ls='',color=c,label=r) for r,c in plot.rats.items()]
   f.legend(handles=handles,ncol=3,loc='center',bbox_to_anchor=(.27,.012),fontsize=9)
  for ext in ['png','pdf','svg']:
   f.savefig(folder/f'{name}{letter}.{ext}',dpi=320,bbox_inches='tight',pad_inches=.16,facecolor='white')
  for t in notes:t.remove()
 plt.close(f)

if __name__=='__main__':
 plot.save=export
 plot.check(write_tables=False)
 with ZipFile(root/'figures_1_2.zip','w',ZIP_DEFLATED) as z:
  for file in sorted(root.glob('fig?/*.*')):
   if file.suffix in ('.png','.pdf','.svg'):z.write(file,file.relative_to(root))
  assert len(z.namelist())==30
