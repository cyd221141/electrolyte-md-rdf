import importlib,importlib.util,json,shutil,sys
result={'python':sys.executable,'version':sys.version,'modules':{},'tools':{k:shutil.which(k) for k in ['packmol','orca','lmp']}}
for name in ['numpy','openmm','MDAnalysis','matplotlib','scipy','rdkit']:
 try:
  m=importlib.import_module(name);result['modules'][name]=getattr(m,'__version__','installed')
 except Exception as e:result['modules'][name]={'error':str(e)}
try:
 import openmm as mm
 result['openmm_platforms']=[mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
except ImportError:pass
print(json.dumps(result,ensure_ascii=False,indent=2))
