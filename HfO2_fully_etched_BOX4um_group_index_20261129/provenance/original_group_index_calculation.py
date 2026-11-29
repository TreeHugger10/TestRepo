"""Copy refined HfO2-only models, reduce only BOX to 4 um, track primary TE branch.

Original derivative recipe: 20 trials near n=2.03, E and H, double precision,
unchanged Metal boundaries / mesh SETTINGS, +/-1 and +/-2 nm centered derivatives.
The silicon handle is translated upward 6 um, retaining its 5 um thickness.
No original files are written. Checkpoints allow safe restart.
"""
from pathlib import Path
import csv, hashlib, json, shutil, sys
from datetime import datetime, timezone
import numpy as np
from scipy.io import loadmat, savemat
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0,'/opt/lumerical/v241/api/python')
import lumapi

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'VpiL_Optical_Handoff'
QX=np.linspace(17.4e-6,22.6e-6,209)
QY=np.linspace(-.5e-6,2.3e-6,113)
XX,YY=np.meshgrid(QX,QY,indexing='ij')
QP=np.column_stack((XX.ravel(),YY.ravel()))
GX=np.linspace(13e-6,27e-6,281)
GY=np.linspace(-5e-6,5.5e-6,211)
GXX,GYY=np.meshgrid(GX,GY,indexing='ij')
GP=np.column_stack((GXX.ravel(),GYY.ravel()))
OBJECTS=('SiHandle','SiO2Box','HfO2Fill','LNRib','Signal','Ground','RibMesh','FDE')
PROPS=('x min','x max','y min','y max','z','z span','material','index','vertices','mesh order','override mesh order from material database','enabled','dx','dy','dz','override x mesh','override y mesh','mesh cells x','mesh cells y','x min bc','x max bc','y min bc','y max bc','solver type','solver algorithm','use single precision','mesh refinement','min mesh step','grading factor','conformal meshing refinement')

def scalar(v):return np.asarray(v).ravel()[0].item()
def clean(v):
    if isinstance(v,np.ndarray):return v.tolist()
    if isinstance(v,np.generic):return v.item()
    return v
def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(path,data):path.write_text(json.dumps(data,indent=2))
def profile(x,y,arrays,grid=QP):
    v=np.stack([RegularGridInterpolator((x,y),a,bounds_error=False,fill_value=0)(grid) for a in arrays])
    assert np.all(np.isfinite(v)) and np.linalg.norm(v)>0
    return v/np.linalg.norm(v)
def audit(m):
    result={}
    for name in OBJECTS:
        available=str(m.getnamed(name)).strip().splitlines()
        result[name]={p:clean(m.getnamed(name,p)) for p in PROPS if p in available}
    return result

def prepare():
    for folder in ('source_copies','projects','results','fields','plots'): (ROOT/folder).mkdir(exist_ok=True)
    target=ROOT/'source_manifest.json'
    if target.exists():
        manifest=json.loads(target.read_text())
        for record in manifest:
            assert digest(Path(record['original']))==record['sha256']
            assert digest(ROOT/record['copy'])==record['sha256']
        return manifest
    manifest=[]
    files=[SOURCE/'projects'/(tag+'_metal_fine.lms') for tag in ('w1p2','w1p6')]
    files += [SOURCE/'optical_fields'/(tag+'_mode04_PRIMARY_optical.mat') for tag in ('w1p2','w1p6')]
    files += [SOURCE/'working_scripts'/'compute_group_index.py',SOURCE/'working_scripts'/'TFLN_yProp.mdf',SOURCE/'group_index_summary.csv']
    for original in files:
        copy=ROOT/'source_copies'/original.name
        shutil.copy2(str(original),str(copy))
        sha=digest(original)
        assert digest(copy)==sha
        manifest.append(dict(original=str(original),copy=str(copy.relative_to(ROOT)),sha256=sha))
    write(target,manifest)
    return manifest

def solve_width(tag):
    d=loadmat(ROOT/'source_copies'/(tag+'_mode04_PRIMARY_optical.mat'),squeeze_me=True)
    old_profile=profile(d['eo_x_m'].ravel(),d['eo_y_m'].ravel(),[d['eo_'+a] for a in ('ex','ey','ez')])
    old_global=profile(d['eo_x_m'].ravel(),d['eo_y_m'].ravel(),[d['eo_'+a] for a in ('ex','ey','ez')],GP)
    old_n=float(np.real(d['eo_neff']))
    center_profile=None;center_n=None
    points={}
    with lumapi.MODE(hide=True) as m:
        m.load(str(ROOT/'source_copies'/(tag+'_metal_fine.lms')))
        m.switchtolayout()
        before=audit(m)
        m.setnamed('SiO2Box','y min',-4e-6)
        # Translate the unchanged 5 um silicon handle to contact the thinner BOX.
        m.setnamed('SiHandle','y max',-4e-6)
        m.setnamed('SiHandle','y min',-9e-6)
        after=audit(m)
        changes=[]
        for name in before:
            for prop in before[name]:
                if before[name][prop]!=after[name][prop]:changes.append(dict(object=name,property=prop,before=before[name][prop],after=after[name][prop]))
        assert {(c['object'],c['property']) for c in changes}=={('SiO2Box','y min'),('SiHandle','y min'),('SiHandle','y max')},changes
        np.testing.assert_allclose(after['SiO2Box']['y max']-after['SiO2Box']['y min'],4e-6,atol=1e-15,rtol=0)
        write(ROOT/'results'/(tag+'_geometry_audit.json'),dict(before=before,after=after,changes=changes,all_other_audited_settings_identical=True))
        for offset in (0,-1,1,-2,2):
            nm=1550+offset
            key=tag+'_lambda%d_nm'%nm
            target=ROOT/'results'/(key+'.json')
            if target.exists():
                result=json.loads(target.read_text());assert result['complete']
                print('REUSE '+key,flush=True)
                if offset==0:
                    center_profile=np.load(ROOT/'fields'/(key+'_tracking.npz'))['profile']
                    center_global=np.load(ROOT/'fields'/(key+'_tracking.npz'))['global_profile']
                    center_n=result['neff_real']
                points[offset]=result
                continue
            print('START '+key+'; 20 trials, original refined mesh settings',flush=True)
            m.switchtolayout();m.select('FDE')
            for prop,value in [('wavelength',nm*1e-9),('solver algorithm','E and H'),('use single precision',0),('track current mode',0),('number of trial modes',20),('search','near n'),('use max index',0),('n',2.03),('calculate group index',0)]:m.setanalysis(prop,value)
            if offset==0:m.save(str(ROOT/'projects'/(tag+'_BOX4um_1550nm.lms')))
            m.eval('box4_count=findmodes;')
            count=int(scalar(m.getv('box4_count')))
            assert count>0
            reference=old_profile if offset==0 else center_profile
            global_reference=old_global if offset==0 else center_global
            ref_n=old_n if offset==0 else center_n
            candidates=[];best=None
            for k in range(1,count+1):
                path='FDE::data::mode%d'%k
                n=complex(scalar(m.getdata(path,'neff')))
                te=float(np.real(scalar(m.getdata(path,'TE polarization fraction'))))
                if not(np.isfinite(n) and np.isfinite(te) and te>.8 and abs(n.real-ref_n)<.03):continue
                x=np.asarray(m.getdata(path,'x')).ravel();y=np.asarray(m.getdata(path,'y')).ravel()
                fields=[np.asarray(m.getdata(path,a)).squeeze() for a in ('Ex','Ey','Ez')]
                if not all(a.shape==(len(x),len(y)) and np.all(np.isfinite(a)) for a in fields):continue
                p=profile(x,y,fields)
                gp=profile(x,y,fields,GP)
                corr=float(abs(np.vdot(global_reference.ravel(),gp.ravel()))**2)
                local_corr=float(abs(np.vdot(reference.ravel(),p.ravel()))**2)
                c=dict(native_mode=k,neff_real=n.real,neff_imag=n.imag,TE_fraction=te,correlation=corr,local_correlation=local_corr)
                candidates.append(c)
                if best is None or corr>best[0]['correlation']:best=(c,x,y,fields,p,gp)
            assert best is not None,(tag,nm,count)
            c,x,y,fields,p,gp=best
            runner=max([v['correlation'] for v in candidates if v['native_mode']!=c['native_mode']],default=0.)
            assert c['correlation']>=.99 and c['correlation']-runner>.01,(key,c,runner)
            path='FDE::data::mode%d'%c['native_mode']
            actual_lambda=299792458/float(np.real(scalar(m.getdata(path,'f'))))
            np.testing.assert_allclose(actual_lambda,nm*1e-9,rtol=0,atol=1e-14)
            ln=after['LNRib']['material']
            nxyz=[complex(scalar(m.getmodeindex(ln,299792458/(nm*1e-9),i))) for i in (1,2,3)]
            result=dict(complete=True,tag=tag,width_um=float(d['eo_ridge_width_m']*1e6),BOX_um=4,wavelength_nm=nm,**c,runner_up_correlation=runner,returned_modes=count,trial_modes=20,LN_index_xyz_real=[a.real for a in nxyz],candidates=candidates,reference='10 um BOX primary mode 4' if offset==0 else '4 um BOX 1550 nm tracked primary',created_UTC=datetime.now(timezone.utc).isoformat())
            np.savez_compressed(ROOT/'fields'/(key+'_tracking.npz'),profile=p,x=QX,y=QY,global_profile=gp,global_x=GX,global_y=GY)
            if offset==0:
                center_profile=p;center_global=gp;center_n=c['neff_real']
                full=dict(x_m=x,y_m=y,**dict(zip(('Ex','Ey','Ez'),fields)))
                for a in ('Hx','Hy','Hz'):full[a]=np.asarray(m.getdata(path,a)).squeeze()
                full.update(wavelength_m=nm*1e-9,neff=c['neff_real']+1j*c['neff_imag'],TE_fraction=c['TE_fraction'],native_mode=c['native_mode'])
                # Confirm actual silicon/BOX material map within the unchanged solver window.
                mx=np.asarray(m.getdata('FDE::data::material','x')).ravel()
                my=np.asarray(m.getdata('FDE::data::material','y')).ravel()
                ix=np.asarray(m.getdata('FDE::data::material','index_x')).squeeze()
                assert ix.shape==(len(mx),len(my))
                i=int(np.argmin(abs(mx-20e-6)))
                si=complex(ix[i,int(np.argmin(abs(my+4.5e-6)))])
                box=complex(ix[i,int(np.argmin(abs(my+2e-6)))])
                np.testing.assert_allclose(si,3.476,atol=1e-10,rtol=0)
                np.testing.assert_allclose(box,1.444,atol=1e-10,rtol=0)
                result['material_map_check']=dict(silicon_at_minus4p5um=si.real,SiO2_at_minus2um=box.real,passed=True)
                np.savez_compressed(ROOT/'fields'/(tag+'_material_map.npz'),x_m=mx,y_m=my,index_x=ix)
                savemat(ROOT/'fields'/(tag+'_BOX4um_1550nm_optical.mat'),full,do_compression=True)
                m.save(str(ROOT/'projects'/(tag+'_BOX4um_1550nm.lms')))
            write(target,result);points[offset]=result
            print('PASS %s: mode %d, neff=%.12f, correlation=%.10f'%(key,c['native_mode'],c['neff_real'],c['correlation']),flush=True)
    return points

def summarize(all_points,manifest):
    baseline={r['tag']:r for r in csv.DictReader((ROOT/'source_copies'/'group_index_summary.csv').open()) if r['primary'].lower()=='true'}
    rows=[]
    for tag,p in all_points.items():
        n=lambda o:p[o]['neff_real']
        ng=n(0)-1550*(n(1)-n(-1))/2
        ng2=n(0)-1550*(n(2)-n(-2))/4
        error=abs(ng-ng2)
        assert np.isfinite(ng) and ng>0 and error<5e-4,(tag,ng,ng2)
        old=float(baseline[tag]['group_index'])
        rows.append(dict(tag=tag,width_um=p[0]['width_um'],BOX_um=4,wavelength_nm=1550,neff_real=n(0),group_index=ng,group_index_2nm_step=ng2,wavelength_step_difference=error,wavelength_step_check_passed=True,group_index_BOX10um=old,change_from_BOX10um=ng-old,native_mode=p[0]['native_mode'],TE_fraction=p[0]['TE_fraction'],old_to_new_field_correlation=p[0]['correlation'],min_wavelength_tracking_correlation=min(p[o]['correlation'] for o in (-2,-1,1,2)),group_velocity_m_s=299792458/ng,group_delay_ps_cm=1e10*ng/299792458))
        print('%s: ng(4um BOX)=%.10f; old=%.10f; difference=%+.8g; step check=%.3g'%(tag,ng,old,ng-old,error),flush=True)
    write(ROOT/'results'/'group_index_results.json',rows)
    with (ROOT/'results'/'group_index_results.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    sweep=[]
    for tag,p in all_points.items():
        for o in (-2,-1,0,1,2):sweep.append({k:p[o][k] for k in ('tag','width_um','BOX_um','wavelength_nm','native_mode','neff_real','neff_imag','TE_fraction','correlation')})
    with (ROOT/'results'/'wavelength_sweep.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(sweep[0]));w.writeheader();w.writerows(sweep)
    for record in manifest:
        assert digest(Path(record['original']))==record['sha256']
        assert digest(ROOT/record['copy'])==record['sha256']
    write(ROOT/'results'/'completion.json',dict(complete=True,widths=2,wavelength_solves=10,all_wavelength_step_checks_passed=True,original_files_unchanged=True,copies_match_original_hashes=True,only_geometry_changes='SiO2 BOX 10 to 4 um; translate unchanged 5 um Si handle upward 6 um',solver_and_mesh_settings_unchanged=True,open_boundary_loss_certification=False))

if __name__=='__main__':
    manifest=prepare()
    all_points={tag:solve_width(tag) for tag in ('w1p2','w1p6')}
    summarize(all_points,manifest)
