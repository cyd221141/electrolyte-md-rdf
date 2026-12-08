from pathlib import Path
import argparse,json
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def main():
 p=argparse.ArgumentParser();p.add_argument('--csv',required=True);p.add_argument('--out',required=True);p.add_argument('--weak-sites',nargs='*',default=[]);a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True);d=pd.read_csv(a.csv)
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False,'legend.frameon':False})
 for field,name in [('g_r','RDF'),('CN_cumulative','coordination')]:
  fig,ax=plt.subplots(figsize=(6,3.6))
  for i,(site,g) in enumerate(d.groupby('site',sort=False)):ax.plot(g.r_A,g[field],label=site,lw=1.2,ls=['-','--',':','-.'][i%4])
  ax.set(xlabel='Distance (Å)',ylabel='g(r)' if field=='g_r' else 'Cumulative coordination');lo,hi=ax.get_ylim();ax.set_ylim(min(-.01,lo),hi);ax.legend(fontsize=7);fig.tight_layout()
  for ext in ['png','svg','pdf']:fig.savefig(out/f'{name}.{ext}',dpi=600,bbox_inches='tight')
  plt.close(fig)
 if a.weak_sites:
  fig,ax=plt.subplots(figsize=(6,3.6))
  for i,site in enumerate(a.weak_sites):
   g=d[d.site.eq(site)]
   if len(g):ax.plot(g.r_A,g.g_r,label=site,ls=['--',':','-.','-'][i%4])
  ax.set(xlabel='Distance (Å)',ylabel='g(r)');ax.legend(fontsize=7);fig.tight_layout()
  for ext in ['png','svg','pdf']:fig.savefig(out/f'RDF_weak.{ext}',dpi=600,bbox_inches='tight')
  plt.close(fig)
if __name__=='__main__':main()
