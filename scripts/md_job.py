"""Prepare and stage-resume an explicit reviewed component model."""
from pathlib import Path
import argparse,json,hashlib,os,subprocess,tempfile,shutil,math
import numpy as np
import openmm as mm
from openmm import app,unit
from component_engine import assemble,xyz_write
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','run']);p.add_argument('--config',required=True);p.add_argument('--out',required=True);p.add_argument('--packmol');p.add_argument('--platform',default='CPU');a=p.parse_args()
 cfg=Path(a.config).resolve();c=json.loads(cfg.read_text(encoding='utf-8'));out=Path(a.out).resolve();out.mkdir(parents=True,exist_ok=True)
 comps=[];counts=[];inputs={str(cfg):digest(cfg)}
 for x in c['components']:
  f=(cfg.parent/x['path']).resolve();inputs[str(f)]=digest(f);cp=json.loads(f.read_text());assert x['count']>0 and isinstance(x['count'],int)
  assert len(cp['xyz'])==len(cp['atoms']);assert 0<=cp['lj14']<=1 and 0<=cp['coul14']<=1
  comps.append(cp);counts.append(x['count'])
 charge=sum(sum(x['charge'] for x in cp['atoms'])*n for cp,n in zip(comps,counts));assert abs(charge)<1e-6,'Periodic model must be neutral'
 signature=hashlib.sha256(json.dumps(inputs,sort_keys=True).encode()).hexdigest();mark=out/'inputs.json'
 if mark.exists():assert json.loads(mark.read_text())['signature']==signature,'Changed input: create another output directory'
 if a.action=='prepare':
  if (out/'system.xml').exists():print('Existing prepared model preserved');return
  assert a.packmol,'--packmol must identify a reviewed PACKMOL binary'
  if any(out.glob('packmol*')):raise RuntimeError('Incomplete prior preparation: use a new output directory')
  L=float(c['box_A']);assert L>20
  with tempfile.TemporaryDirectory(prefix='md_pack_') as temp:
   temp=Path(temp);text=f'tolerance 2.0\nfiletype xyz\noutput packed.xyz\nseed {c["seed"]}\n'
   for i,(cp,n) in enumerate(zip(comps,counts)):
    xyz_write(temp/f'c{i}.xyz',cp);text+=f'structure c{i}.xyz\n number {n}\n inside box 1 1 1 {L-1} {L-1} {L-1}\nend structure\n'
   (temp/'packmol.inp').write_text(text)
   with (temp/'packmol.inp').open('rb') as inp,(temp/'packmol.log').open('w') as log:
    code=subprocess.run([str(Path(a.packmol).resolve())],cwd=temp,stdin=inp,stdout=log,stderr=subprocess.STDOUT,timeout=600).returncode
   for f in temp.glob('pack*'):shutil.copy2(f,out/f.name)
   assert code==0 and 'Success!' in (out/'packmol.log').read_text(),'PACKMOL failed'
   xyz=np.loadtxt(temp/'packed.xyz',skiprows=2,usecols=(1,2,3))
  system,top,atoms=assemble(comps,counts,L,constraints=c.get('constrain_H',True));assert len(xyz)==len(atoms)
  molids=[];mid=0
  for cp,n in zip(comps,counts):
   for _ in range(n):molids.extend([mid]*len(cp['atoms']));mid+=1
  (out/'system.xml').write_text(mm.XmlSerializer.serialize(system))
  with (out/'initial.pdb').open('w') as f:app.PDBFile.writeFile(top,xyz/10*unit.nanometer,f)
  (out/'model.json').write_text(json.dumps({'atoms':atoms,'molecule_ids':molids,'mass_Da':sum(x['mass'] for x in atoms),'net_charge':charge},indent=2))
  mark.write_text(json.dumps({'signature':signature,'hashes':inputs},indent=2));print('Prepared',out);return
 assert mark.exists() and (out/'system.xml').exists()
 statefile=out/'progress.json';done=json.loads(statefile.read_text())['completed'] if statefile.exists() else []
 stages=c['stages'];names=[x['name'] for x in stages];assert len(set(names))==len(names) and all(n.replace('_','').isalnum() for n in names)
 if done==names:print('All stages completed; preserved');return
 top=app.PDBFile(str(out/'initial.pdb'));s=mm.XmlSerializer.deserialize((out/'system.xml').read_text());bar=mm.MonteCarloBarostat(c.get('pressure_bar',1)*unit.bar,stages[0]['temperature_K']*unit.kelvin,25);bar.setRandomNumberSeed(c['seed']+1);s.addForce(bar)
 dt=float(c.get('dt_fs',1));assert 0<dt<=2,'Validate larger timesteps separately'
 it=mm.LangevinMiddleIntegrator(stages[0]['temperature_K']*unit.kelvin,1/unit.picosecond,dt*.001*unit.picosecond);it.setRandomNumberSeed(c['seed']);it.setConstraintTolerance(1e-6)
 plat=mm.Platform.getPlatformByName(a.platform);sim=app.Simulation(top.topology,s,it,plat,{'Precision':'mixed'} if a.platform=='CUDA' else {})
 if done:sim.loadCheckpoint(str(out/'checkpoint.chk'))
 else:sim.context.setPositions(top.positions);sim.minimizeEnergy(maxIterations=3000);sim.context.setVelocitiesToTemperature(stages[0]['temperature_K']*unit.kelvin,c['seed'])
 for stage in stages:
  name=stage['name']
  if name in done:continue
  for suffix in ['csv','dcd']:
   f=out/f'{name}.{suffix}'
   if f.exists():shutil.copy2(f,out/f'{name}.{suffix}.interrupted.bak')
  it.setTemperature(stage['temperature_K']);bar.setFrequency(25 if stage['ensemble']=='NPT' else 0);assert stage['ensemble'] in ['NPT','NVT'];sim.context.reinitialize(preserveState=True);sim.context.setParameter(mm.MonteCarloBarostat.Temperature(),stage['temperature_K'])
  steps=round(stage['ns']*1e6/dt);interval=int(c.get('report_steps',1000));assert steps>=interval>0
  sim.reporters=[app.StateDataReporter(str(out/f'{name}.csv'),interval,step=True,time=True,potentialEnergy=True,temperature=True,volume=True,density=True)]
  if stage.get('trajectory',False):sim.reporters.append(app.DCDReporter(str(out/f'{name}.dcd'),interval,enforcePeriodicBox=False))
  print('Running',name,steps,flush=True);sim.step(steps);st=sim.context.getState(getPositions=True,getEnergy=True);assert math.isfinite(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole));sim.reporters=[]
  sim.saveCheckpoint(str(out/'checkpoint.chk'));sim.saveState(str(out/'state.xml'));sim.topology.setPeriodicBoxVectors(st.getPeriodicBoxVectors())
  with (out/'final.pdb').open('w') as f:app.PDBFile.writeFile(sim.topology,st.getPositions(),f)
  done.append(name);statefile.write_text(json.dumps({'completed':done,'signature':signature},indent=2))
 (out/'complete.json').write_text(json.dumps({'completed':done,'status':'trajectory_generated_requires_equilibration_and_analysis_checks'}))
if __name__=='__main__':main()
