"""Small known-answer PBC/RDF and optional real PACKMOL/OpenMM smoke test."""
from pathlib import Path
import argparse,json,subprocess,sys,tempfile,hashlib
import numpy as np
import openmm as mm
from openmm import app,unit
HERE=Path(__file__).resolve().parent
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--packmol');a=p.parse_args();root=Path(a.out).resolve();root.mkdir(parents=True,exist_ok=True)
 def call(*args,success=True):
  run=subprocess.run([sys.executable,*map(str,args)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding='utf-8',errors='replace')
  if success:assert run.returncode==0,run.stdout
  else:assert run.returncode!=0
  return run.stdout
 top=app.Topology();ch=top.addChain();res=top.addResidue('TST',ch)
 for e in ['Li','Li','O','O','O','N']:top.addAtom(e,app.Element.getBySymbol(e),res)
 vec=(mm.Vec3(2,0,0),mm.Vec3(0,2,0),mm.Vec3(0,0,2))*unit.nanometer;top.setPeriodicBoxVectors(vec);x=np.array([[.1,0,0],[1.,0,0],[1.2,0,0],[1.25,0,0],[1.9,0,0],[1.6,0,0]])*unit.nanometer
 with (root/'initial.pdb').open('w') as f:app.PDBFile.writeFile(top,x,f)
 with (root/'production.dcd').open('wb') as f:
  d=app.DCDFile(f,top,.001*unit.picosecond)
  for _ in range(2):d.writeModel(x,periodicBoxVectors=vec)
 cfg={'topology':'initial.pdb','trajectory':'production.dcd','centers':[0,1],'selections':{'ether_O':[4],'anion_O':[2,3],'triazine_N':[5],'carbonyl_O':[]},'molecule_ids':[0,1,2,2,3,4],'rmax_A':8,'bin_A':.05,'cutoff_A':3}
 (root/'analysis.json').write_text(json.dumps(cfg));call(HERE/'rdf.py','--config',root/'analysis.json','--out',root/'rdf')
 audit=json.loads((root/'rdf/audit.json').read_text());s={x['site']:x for x in audit['summary']};assert s['ether_O']['CN']==.5 and s['anion_O']['CN']==1 and s['anion_O']['unique_neighbour_molecules']==.5 and s['triazine_N']['CN']==0 and s['carbonyl_O']['status']=='absent'
 call(HERE/'plot_rdf.py','--csv',root/'rdf/rdf.csv','--out',root/'figures','--weak-sites','triazine_N');call(HERE/'rdf.py','--config',root/'analysis.json','--out',root/'rdf',success=False)
 result={'PBC_known_answer':True,'atom_vs_molecule_counts':True,'zero_vs_absent':True,'RDF_direct_count_agreement':True,'output_protection':True}
 if a.packmol:
  comp={'name':'Ar','xyz':[[0,0,0]],'atoms':[{'element':'Ar','mass':39.948,'charge':0,'sigma':3.4,'epsilon':.238}],'bonds':[],'angles':[],'torsions':[],'impropers':[],'coul14':.5,'lj14':.5};(root/'Ar.json').write_text(json.dumps(comp))
  job={'components':[{'path':'Ar.json','count':4}],'box_A':30,'seed':1729,'dt_fs':1,'report_steps':5,'stages':[{'name':'smoke','ensemble':'NVT','temperature_K':298.15,'ns':.00002,'trajectory':True}]};(root/'job.json').write_text(json.dumps(job))
  call(HERE/'md_job.py','prepare','--config',root/'job.json','--out',root/'run','--packmol',a.packmol);call(HERE/'md_job.py','run','--config',root/'job.json','--out',root/'run','--platform','Reference')
  before=hashlib.sha256((root/'run/smoke.csv').read_bytes()).hexdigest();call(HERE/'md_job.py','run','--config',root/'job.json','--out',root/'run','--platform','Reference');assert before==hashlib.sha256((root/'run/smoke.csv').read_bytes()).hexdigest()
  job['seed']=1730;(root/'job.json').write_text(json.dumps(job));call(HERE/'md_job.py','run','--config',root/'job.json','--out',root/'run',success=False);result['PACKMOL_OpenMM_smoke']=True;result['completed_rerun_noop']=True;result['changed_config_rejected']=True
 (root/'test_results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
if __name__=='__main__':main()
