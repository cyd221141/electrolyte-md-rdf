"""Transparent GAFF2/Amber-format to OpenMM converter and exploratory runner."""
import argparse, json, pathlib, math, sys, time, subprocess, os
import numpy as np
import openmm as mm
from openmm import app, unit

def atom_name(element,index):
    digits='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ'; x=index; chars=''
    while x: chars=digits[x%36]+chars; x//=36
    return element[0]+(chars or '0').rjust(3,'0')

def assemble(components,counts,box_A=None,constraints=False):
    system=mm.System(); top=app.Topology(); atoms=[]; molids=[]
    bf=mm.HarmonicBondForce(); af=mm.HarmonicAngleForce()
    tf=mm.CustomTorsionForce('k*(1+cos(n*theta-phase))')
    imf=mm.CustomTorsionForce('k*(1+cos(n*theta-phase))')
    for f in [tf,imf]:
        for p in ['k','phase','n']: f.addPerTorsionParameter(p)
    nf=mm.NonbondedForce()
    if box_A:
        L=box_A/10; system.setDefaultPeriodicBoxVectors(mm.Vec3(L,0,0),mm.Vec3(0,L,0),mm.Vec3(0,0,L))
        top.setPeriodicBoxVectors((mm.Vec3(L,0,0),mm.Vec3(0,L,0),mm.Vec3(0,0,L))*unit.nanometer)
        nf.setNonbondedMethod(mm.NonbondedForce.PME); nf.setCutoffDistance(1.0)
        nf.setEwaldErrorTolerance(1e-4); nf.setUseDispersionCorrection(True)
    else: nf.setNonbondedMethod(mm.NonbondedForce.NoCutoff)
    allbonds=[]; exception_scales={}; offset=0; mid=0
    for comp,count in zip(components,counts):
        for _ in range(count):
            ch=top.addChain(); res=top.addResidue(comp['name'][:3].upper(),ch); ta=[]
            for i,a in enumerate(comp['atoms']):
                system.addParticle(a['mass']); nf.addParticle(a['charge'],a['sigma']/10,a['epsilon']*4.184)
                ta.append(top.addAtom(atom_name(a['element'],i),app.Element.getBySymbol(a['element']),res))
                atoms.append(dict(a,component=comp['name'])); molids.append(mid)
            for i,j,r,k in comp['bonds']:
                bf.addBond(i+offset,j+offset,r/10,k*2*4.184*100); top.addBond(ta[i],ta[j]); allbonds.append((i+offset,j+offset))
                if constraints and ('H' in (comp['atoms'][i]['element'],comp['atoms'][j]['element'])):
                    system.addConstraint(i+offset,j+offset,r/10)
            for i,j,k,theta,strength in comp['angles']: af.addAngle(i+offset,j+offset,k+offset,theta,2*4.184*strength)
            for field,force in [('torsions',tf),('impropers',imf)]:
                for i,j,k,l,amp,phase,n in comp[field]:
                    force.addTorsion(i+offset,j+offset,k+offset,l+offset,[amp*4.184,phase,n])
            exception_scales[mid]=(comp['coul14'],comp['lj14']); offset+=len(comp['atoms']); mid+=1
    nf.createExceptionsFromBonds(allbonds,1/1.2,0.5)
    for k in range(nf.getNumExceptions()):
        i,j,q,sig,eps=nf.getExceptionParameters(k); scale,ljscale=exception_scales[molids[i]]
        if q.value_in_unit(unit.elementary_charge**2)!=0 or eps.value_in_unit(unit.kilojoule_per_mole)!=0:
            nf.setExceptionParameters(k,i,j,q*scale/(1/1.2),sig,eps*ljscale/0.5)
    for gi,f in enumerate([bf,af,tf,imf,nf]): f.setForceGroup(gi); system.addForce(f)
    return system,top,atoms

def xyz_write(path,comp):
    lines=[str(len(comp['atoms'])),comp['name']]
    for a,p in zip(comp['atoms'],comp['xyz']): lines.append(a['element']+' '+' '.join(f'{v:.8f}' for v in p))
    pathlib.Path(path).write_text('\n'.join(lines)+'\n')

def energy(comp):
    s,t,atoms=assemble([comp],[1]); it=mm.VerletIntegrator(.001)
    cx=mm.Context(s,it,mm.Platform.getPlatformByName('Reference')); cx.setPositions(np.array(comp['xyz'])/10)
    en=[cx.getState(getEnergy=True,groups=1<<i).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) for i in range(5)]
    return en
