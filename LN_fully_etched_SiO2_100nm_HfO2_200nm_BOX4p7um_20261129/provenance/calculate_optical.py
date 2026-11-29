"""Fully etched LN: inner 100 nm SiO2 + outer 200 nm HfO2, 4.7 um BOX.

Read-only inputs from the completed 300 nm HfO2-only study. Two nested
normal-offset envelopes implement the 100/200 nm conformal bilayer. Au stays
at its original coordinates. The inherited 7.5 nm mesh is extended vertically
to cover the coating. Substrate modes are rejected by LN localization and
full-window complex-vector field matching. No source projects are changed.
"""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,csv,sys
import numpy as np
from scipy.io import loadmat,savemat
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0,'/opt/lumerical/v241/api/python')
import lumapi

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'LN_fully_etched_HfO2_conformal300nm_BOX4p7um_20261129'
THICKNESS=300e-9
ANGLE=np.deg2rad(75.)
GX=np.linspace(13e-6,27e-6,281);GY=np.linspace(-5e-6,5.5e-6,211)
XX,YY=np.meshgrid(GX,GY,indexing='ij');QUERY=np.column_stack((XX.ravel(),YY.ravel()))
NAMES=('SiHandle','SiO2Box','HfO2Conformal','LNRib','Signal','Ground','RibMesh','FDE')
PROPS=('x min','x max','y min','y max','x','y','z','z span','vertices','material','index','mesh order','dx','dy','mesh cells x','mesh cells y','x min bc','x max bc','y min bc','y max bc','solver type','mesh refinement','use single precision','solver algorithm')

def scalar(v):return np.asarray(v).ravel()[0].item()
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(p,data):p.write_text(json.dumps(data,indent=2)+'\n')
def audit(m,names=NAMES):
    out={}
    for name in names:
        available=str(m.getnamed(name)).strip().splitlines()
        out[name]={}
        for p in PROPS:
            if p in available:
                v=m.getnamed(name,p)
                out[name][p]=v.tolist() if isinstance(v,np.ndarray) else v
    return out
def coating(width,t=THICKNESS):
    h=.6e-6;a=width/2;b=a+h/np.tan(ANGLE);xc=20e-6
    right_join=b+t/np.sin(ANGLE)-t/np.tan(ANGLE)
    right_angles=np.linspace(np.pi/2-ANGLE,np.pi/2,46)
    left_angles=np.linspace(np.pi/2,np.pi/2+ANGLE,46)
    v=[[-2.5e-6,0],[2.5e-6,0],[2.5e-6,t],[right_join,t]]
    v.extend(np.column_stack((a+t*np.cos(right_angles),h+t*np.sin(right_angles))).tolist())
    v.extend(np.column_stack((-a+t*np.cos(left_angles),h+t*np.sin(left_angles))).tolist())
    v.extend([[-right_join,t],[-2.5e-6,t]])
    v=np.asarray(v);v[:,0]+=xc
    # Chord approximation differs from the ideal rounded contour by <0.04 nm.
    sagitta=t*(1-np.cos((right_angles[1]-right_angles[0])/2))
    assert sagitta<.04e-9
    return v,sagitta
def profile(x,y,e):
    q=np.stack([RegularGridInterpolator((x,y),a,bounds_error=False,fill_value=0)(QUERY) for a in e])
    assert np.all(np.isfinite(q)) and np.linalg.norm(q)>0
    return q/np.linalg.norm(q)
def weights(x,y):
    xe=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]]
    ye=np.r_[y[0],(y[:-1]+y[1:])/2,y[-1]]
    return np.diff(np.clip(xe,13e-6,27e-6))[:,None]*np.diff(np.clip(ye,-5e-6,5.5e-6))[None,:]
def set_solver(m,wavelength,seed):
    m.select('FDE')
    for p,v in [('wavelength',wavelength),('solver algorithm','E and H'),('use single precision',0),('track current mode',0),('number of trial modes',20),('search','near n'),('use max index',0),('n',seed),('calculate group index',0)]:m.setanalysis(p,v)
def candidates(m,count,width,ref):
    records=[];best=None
    for k in range(1,count+1):
        path='FDE::data::mode%d'%k
        n=complex(scalar(m.getdata(path,'neff')))
        te=float(np.real(scalar(m.getdata(path,'TE polarization fraction'))))
        if not(np.isfinite(n) and np.isfinite(te) and te>.8):continue
        x=np.asarray(m.getdata(path,'x')).ravel();y=np.asarray(m.getdata(path,'y')).ravel()
        e=[np.asarray(m.getdata(path,c)).squeeze() for c in ('Ex','Ey','Ez')]
        if not all(a.shape==(len(x),len(y)) and np.isfinite(a).all() for a in e):continue
        intensity=sum(abs(a)**2 for a in e);w=weights(x,y)
        X,Y=np.meshgrid(x,y,indexing='ij')
        ln=(Y>=0)&(Y<=.6e-6)&(abs(X-20e-6)<=width/2+(.6e-6-Y)/np.tan(ANGLE))
        total=np.sum(intensity*w)
        if total<=0:continue
        fraction=float(np.sum(intensity*ln*w)/total)
        centroid=float(np.sum(X*intensity*w)/total)
        p=profile(x,y,e);corr=float(abs(np.vdot(ref.ravel(),p.ravel()))**2)
        record=dict(native_mode=k,neff_real=n.real,neff_imag=n.imag,TE_fraction=te,LN_E2_fraction_nodal=fraction,x_centroid_m=centroid,correlation=corr)
        records.append(record)
        # Silicon eigenmodes can have convincing near-ridge tails but negligible LN energy.
        if fraction>.25 and abs(centroid-20e-6)<.25e-6:
            if best is None or corr>best[0]['correlation']:best=(record,x,y,e,p)
    return records,best

def solve_width(tag,width):
    source=SOURCE/'projects'/(tag+'_conformal300nm_1550nm.lms')
    raw=SOURCE/'fields'/(tag+'_conformal300nm_1550nm_optical.mat')
    original=loadmat(raw,squeeze_me=True)
    old=profile(original['x_m'],original['y_m'],[original[c] for c in ('Ex','Ey','Ez')])
    layout=ROOT/'projects'/(tag+'_bilayer100Si200Hf_layout.lms')
    points={};center=None;seed=None
    with lumapi.MODE(hide=True) as m:
        m.load(str(source));m.switchtolayout();before=audit(m)
        outer,sagitta=coating(width)
        inner,inner_sagitta=coating(width,100e-9)
        # Existing HfO2 is the unchanged 300 nm outer envelope. The lower
        # mesh-order inner SiO2 overrides its inner 100 nm; LN overrides both.
        m.setnamed('HfO2Conformal','name','HfO2OuterEnvelope')
        m.addpoly();m.set('name','SiO2InnerEnvelope');m.set('x',0);m.set('y',0)
        m.set('vertices',inner);m.set('z',0);m.set('z span',1e-6)
        m.set('material','<Object defined dielectric>');m.set('index',1.444)
        m.set('override mesh order from material database',1);m.set('mesh order',2)
        after=audit(m,('SiHandle','SiO2Box','HfO2OuterEnvelope','SiO2InnerEnvelope','LNRib','Signal','Ground','RibMesh','FDE'))
        np.testing.assert_allclose(np.array(after['HfO2OuterEnvelope']['vertices']),outer,rtol=0,atol=1e-15)
        for name in ('SiHandle','SiO2Box','LNRib','Signal','Ground','RibMesh','FDE'):
            assert before[name]==after[name],name
        write(ROOT/'results'/(tag+'_geometry.json'),dict(before=before,after=after,BOX_thickness_m=4.7e-6,SiO2_inner_normal_thickness_m=100e-9,HfO2_outer_normal_thickness_m=200e-9,total_normal_thickness_m=300e-9,arc_chord_max_error_m=sagitta,inner_arc_chord_max_error_m=inner_sagitta,layer_order='LN -> SiO2 100 nm -> HfO2 200 nm -> air',coating_scope='Ridge top/sidewalls and exposed BOX in electrode gap; Au positions unchanged; no coating of Au top surfaces',core_mesh_extent_change='None: inherited 7.5 nm core mesh covers both layers'))
        m.save(str(layout))
        for offset in (0,-1,1,-2,2):
            nm=1550+offset;key=tag+'_lambda%d_nm'%nm
            target=ROOT/'results'/(key+'.json')
            if target.exists():
                point=json.loads(target.read_text());assert point['complete']
                if offset==0:center=np.load(ROOT/'fields'/(key+'_tracking.npz'))['profile'];seed=point['neff_real']
                points[offset]=point;print('REUSE '+key,flush=True);continue
            reference=old if offset==0 else center
            reference_n=float(np.real(original['neff']))
            seeds=(reference_n-.03,reference_n-.055,reference_n,reference_n-.08,reference_n-.105) if offset==0 else (seed,)
            selected=None
            for trial_seed in seeds:
                print('START %s; 20 trials near n=%.7f'%(key,trial_seed),flush=True)
                m.switchtolayout();set_solver(m,nm*1e-9,trial_seed)
                m.eval('conformal_mode_count=findmodes;')
                count=int(scalar(m.getv('conformal_mode_count')))
                records,best=candidates(m,count,width,reference)
                write(ROOT/'results'/(key+'_search_%.3f.json'%trial_seed),dict(seed=trial_seed,returned_modes=count,candidates=records))
                threshold=.70 if offset==0 else .99
                if best is not None and best[0]['correlation']>=threshold:
                    others=[r['correlation'] for r in records if r['native_mode']!=best[0]['native_mode'] and r['LN_E2_fraction_nodal']>.25]
                    runner=max(others,default=0.)
                    if best[0]['correlation']-runner>.05: selected=(best,records,count,runner,trial_seed);break
            if selected is None:raise RuntimeError('No unambiguous LN-localized TE branch found: '+key)
            (record,x,y,e,p),records,count,runner,trial_seed=selected
            path='FDE::data::mode%d'%record['native_mode']
            frequency=float(np.real(scalar(m.getdata(path,'f'))))
            np.testing.assert_allclose(299792458/frequency,nm*1e-9,atol=1e-14,rtol=0)
            nxyz=[complex(scalar(m.getmodeindex(after['LNRib']['material'],frequency,i))) for i in (1,2,3)]
            point=dict(complete=True,tag=tag,width_um=width*1e6,SiO2_inner_thickness_nm=100,HfO2_outer_thickness_nm=200,total_coating_thickness_nm=300,BOX_um=4.7,wavelength_nm=nm,seed=trial_seed,returned_modes=count,runner_up_correlation=runner,reference='300 nm HfO2-only primary' if offset==0 else '100 nm SiO2 / 200 nm HfO2 bilayer 1550 nm primary',LN_index_xyz_real=[n.real for n in nxyz],**record)
            np.savez_compressed(ROOT/'fields'/(key+'_tracking.npz'),profile=p,x=GX,y=GY)
            if offset==0:
                center=p;seed=record['neff_real']
                full=dict(x_m=x,y_m=y,**dict(zip(('Ex','Ey','Ez'),e)))
                for c in ('Hx','Hy','Hz'):full[c]=np.asarray(m.getdata(path,c)).squeeze()
                full.update(wavelength_m=nm*1e-9,neff=record['neff_real']+1j*record['neff_imag'],TE_fraction=record['TE_fraction'],native_mode=record['native_mode'])
                mx=np.asarray(m.getdata('FDE::data::material','x')).ravel();my=np.asarray(m.getdata('FDE::data::material','y')).ravel()
                index=np.asarray(m.getdata('FDE::data::material','index_x')).squeeze()
                def index_at(xp,yp):return complex(index[np.argmin(abs(mx-xp)),np.argmin(abs(my-yp))])
                side_x=20e-6+width/2+.3e-6/np.tan(ANGLE)
                checks={'ridge':(20e-6,.3e-6,nxyz[0].real),
                        'inner_top_SiO2':(20e-6,.65e-6,1.444),
                        'outer_top_HfO2':(20e-6,.8e-6,2.056),
                        'air_above':(20e-6,1.1e-6,1.),
                        'inner_floor_SiO2':(21.8e-6,.05e-6,1.444),
                        'outer_floor_HfO2':(21.8e-6,.2e-6,2.056),
                        'air_above_floor':(21.8e-6,.5e-6,1.),
                        'BOX':(20e-6,-2e-6,1.444),'Si':(20e-6,-4.85e-6,3.476),
                        'inner_side_SiO2':(side_x+.05e-6*np.sin(ANGLE),.3e-6+.05e-6*np.cos(ANGLE),1.444),
                        'outer_side_HfO2':(side_x+.2e-6*np.sin(ANGLE),.3e-6+.2e-6*np.cos(ANGLE),2.056),
                        'air_outside_side':(side_x+.4e-6*np.sin(ANGLE),.3e-6+.4e-6*np.cos(ANGLE),1.)}
                observed={}
                for name,(xp,yp,expected) in checks.items():
                    value=index_at(xp,yp);np.testing.assert_allclose(value,expected,atol=1e-8,rtol=0);observed[name]=value.real
                point['material_map_checks']=observed
                np.savez_compressed(ROOT/'fields'/(tag+'_material_map.npz'),x_m=mx,y_m=my,index_x=index)
                savemat(ROOT/'fields'/(tag+'_bilayer100Si200Hf_1550nm_optical.mat'),full,do_compression=True)
                m.save(str(ROOT/'projects'/(tag+'_bilayer100Si200Hf_1550nm.lms')))
            write(target,point);points[offset]=point
            print('PASS %s: mode %d, neff=%.11f, LN |E|2=%.3f, overlap=%.8f'%(key,record['native_mode'],record['neff_real'],record['LN_E2_fraction_nodal'],record['correlation']),flush=True)
    return points

def main():
    for folder in ('projects','results','fields','plots'): (ROOT/folder).mkdir(exist_ok=True)
    originals=[SOURCE/'projects'/(tag+'_conformal300nm_1550nm.lms') for tag in ('w1p2','w1p6')]
    originals += [SOURCE/'fields'/(tag+'_conformal300nm_1550nm_optical.mat') for tag in ('w1p2','w1p6')]
    hashes={str(p):sha(p) for p in originals}
    write(ROOT/'source_manifest.json',hashes)
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        futures={tag:pool.submit(solve_width,tag,width) for tag,width in (('w1p2',1.2e-6),('w1p6',1.6e-6))}
        all_points={tag:future.result() for tag,future in futures.items()}
    baseline={r['tag']:r for r in json.loads((SOURCE/'results'/'group_index_results.json').read_text())}
    rows=[]
    for tag,p in all_points.items():
        n=lambda o:p[o]['neff_real']
        ng=n(0)-1550*(n(1)-n(-1))/2;ng2=n(0)-1550*(n(2)-n(-2))/4
        diff=abs(ng-ng2);assert np.isfinite(ng) and ng>0 and diff<5e-4
        row=dict(tag=tag,width_um=p[0]['width_um'],SiO2_inner_thickness_nm=100,HfO2_outer_thickness_nm=200,total_coating_thickness_nm=300,BOX_um=4.7,wavelength_nm=1550,neff_real=n(0),neff_imag=p[0]['neff_imag'],group_index=ng,group_index_2nm_step=ng2,wavelength_step_difference=diff,wavelength_step_check_passed=True,HfO2_only_group_index=baseline[tag]['group_index'],group_index_change=ng-baseline[tag]['group_index'],native_mode=p[0]['native_mode'],TE_fraction=p[0]['TE_fraction'],LN_E2_fraction_nodal=p[0]['LN_E2_fraction_nodal'],min_wavelength_correlation=min(p[o]['correlation'] for o in (-2,-1,1,2)))
        rows.append(row);print('RESULT '+json.dumps(row),flush=True)
    write(ROOT/'results'/'group_index_results.json',rows)
    with (ROOT/'results'/'group_index_results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for p,expected in hashes.items():assert sha(Path(p))==expected
    write(ROOT/'results'/'completion.json',dict(complete=True,wavelength_points=10,all_step_checks_passed=True,original_files_unchanged=True,SiO2_inner_thickness_nm=100,HfO2_outer_thickness_nm=200,total_coating_thickness_nm=300,fully_etched_LN_height_nm=600,BOX_um=4.7,open_boundary_loss_certification=False))
if __name__=='__main__':main()
