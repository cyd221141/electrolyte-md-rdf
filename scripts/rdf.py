from pathlib import Path
import argparse,json,hashlib,tempfile,shutil
import numpy as np,pandas as pd
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
def main():
 p=argparse.ArgumentParser();p.add_argument('--config',required=True);p.add_argument('--out',required=True);a=p.parse_args();cfg=Path(a.config).resolve();c=json.loads(cfg.read_text(encoding='utf8'));out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
 if (out/'audit.json').exists():raise RuntimeError('Existing audit preserved: choose another output directory')
 root=cfg.parent;top=(root/c['topology']).resolve();traj=(root/c['trajectory']).resolve();cent=np.array(c['centers'],dtype=int);sels={k:np.array(v,dtype=int) for k,v in c['selections'].items()};assert len(cent)>0 and len(set(cent))==len(cent)
 seen=set(cent)
 for key,idx in sels.items():assert not seen.intersection(idx) and len(set(idx))==len(idx),'Selections must be disjoint';seen.update(idx)
 step=float(c.get('bin_A',.05));rmax=float(c.get('rmax_A',8));cut=float(c.get('cutoff_A',3));assert 0<cut<=rmax and 0<step<rmax
 edges=np.arange(0,rmax+step*.5,step);assert np.isclose(edges[-1],rmax);r=(edges[:-1]+edges[1:])/2;dv=4*np.pi/3*np.diff(edges**3)
 molecule_ids=np.asarray(c['molecule_ids'],dtype=int) if 'molecule_ids' in c else None
 hist={k:np.zeros(len(r)) for k in sels};norm={k:np.zeros(len(r)) for k in sels};pairs={k:[] for k in sels};unique={k:[] for k in sels};minimum={k:np.inf for k in sels};frames=[];n=0
 with tempfile.TemporaryDirectory(prefix='rdf_read_') as temp:
  local=Path(temp)/('trajectory'+traj.suffix);shutil.copy2(traj,local);u=mda.Universe(str(top),str(local));assert min(seen)>=0 and max(seen)<len(u.atoms)
  if molecule_ids is not None:assert len(molecule_ids)==len(u.atoms)
  start=int(c.get('start',0));stop=int(c.get('stop',len(u.trajectory)));stride=int(c.get('stride',1));assert 0<=start<stop<=len(u.trajectory) and stride>0
  for ts in u.trajectory[start:stop:stride]:
   assert np.allclose(ts.dimensions[3:],90,atol=1e-4),'Only orthorhombic cells supported';L=ts.dimensions[:3];assert rmax<min(L)/2
   x=ts.positions;row={'frame':int(ts.frame),'time_ps':float(ts.time)}
   for k,idx in sels.items():
    if not len(idx):continue
    d=x[cent,None,:]-x[idx][None,:,:];d-=L*np.round(d/L);d=np.linalg.norm(d,axis=-1);ind=distance_array(x[cent],x[idx],box=ts.dimensions);assert np.array_equal(d<cut,ind<cut),'Independent cutoff disagreement'
    hist[k]+=np.histogram(d,edges)[0];norm[k]+=len(cent)*len(idx)/float(np.prod(L))*dv;minimum[k]=min(minimum[k],float(d.min()));pairs[k].append(int((d<cut).sum()));row[k]=pairs[k][-1]/len(cent)
    if molecule_ids is not None:unique[k].append(float(np.mean([len(set(molecule_ids[idx][dd<cut])) for dd in d])))
   frames.append(row);n+=1
  u.trajectory.close()
 rows=[];summary=[]
 for k,idx in sels.items():
  if not len(idx):summary.append({'site':k,'selected_atoms':0,'status':'absent','CN':None});continue
  cn=np.cumsum(hist[k])/(n*len(cent));direct=sum(pairs[k])/(n*len(cent));bins_at=np.where(np.isclose(edges,cut))[0]
  if len(bins_at):assert abs(cn[bins_at[0]-1]-direct)<1e-12
  summary.append({'site':k,'selected_atoms':len(idx),'centers':len(cent),'frames':n,'cutoff_A':cut,'atom_pair_sum':sum(pairs[k]),'CN':direct,'frame_SD':float(np.std(np.asarray(pairs[k])/len(cent),ddof=1)) if n>1 else None,'minimum_distance_A':minimum[k],'unique_neighbour_molecules':float(np.mean(unique[k])) if unique[k] else None,'status':'computed_zero' if direct==0 else 'computed'})
  rows.extend({'site':k,'r_A':rr,'g_r':y,'CN_cumulative':z} for rr,y,z in zip(r,hist[k]/norm[k],cn))
 pd.DataFrame(rows).to_csv(out/'rdf.csv',index=False);pd.DataFrame(summary).to_csv(out/'coordination.csv',index=False);pd.DataFrame(frames).to_csv(out/'frames.csv',index=False)
 hashes={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in [cfg,top,traj]};(out/'audit.json').write_text(json.dumps({'frames':n,'independent_cutoff_check':True,'normalization':'sum pair counts / sum(Ncenter*Nsite/V*shell volume)','source_sha256':hashes,'summary':summary},indent=2));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
