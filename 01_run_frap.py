#!/usr/bin/env python3
"""Run TIFF -> preprocessing -> fitted radius -> recovery curve -> KWW.
Keep this file and 02_frap_functions.py in the same directory. Run only this file.
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
from datetime import datetime
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse, csv, hashlib, importlib.util, io, json, os, re, traceback
import numpy as np
import scipy
from scipy.optimize import curve_fit
import tifffile

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('frap_functions', HERE / '02_frap_functions.py')
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
S = C
NOW = lambda: datetime.now().astimezone().isoformat(timespec='seconds')

def default(x):
    if isinstance(x, np.generic): return x.item()
    if isinstance(x, Path): return str(x)
    raise TypeError(type(x).__name__)

def js(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2, default=default) + '\n', encoding='utf-8')

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write_csv(path, rows):
    if not rows: return
    with Path(path).open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader(); writer.writerows(rows)

def read_inputs(path, mass=None):
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        required = {'mass', 'condition', 'diameter_px', 'N', 'repeat', 'path'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError('CSV columns must include: ' + ', '.join(sorted(required)))
        source = list(reader)
    rows, seen = [], set()
    for line, row in enumerate(source, 2):
        if not any((v or '').strip() for v in row.values()): continue
        row = {k: (v or '').strip() for k, v in row.items()}
        if mass and row['mass'] != mass: continue
        for key in ['mass', 'condition']:
            if not row[key] or Path(row[key]).name != row[key] or row[key] in ['.', '..']:
                raise ValueError(f'Invalid {key} on CSV line {line}')
        folder = Path(row['path']).expanduser()
        if not folder.is_absolute(): folder = path.parent / folder
        folder = folder.resolve()
        name = folder.name.removesuffix('.tif.frames')
        r = dict(mw=row['mass'], condition=row['condition'], dataset=name, path=str(folder))
        for old, new in [('diameter_px', 'diameter'), ('N', 'N'), ('repeat', 'repeat')]:
            r[new] = int(row[old])
            if r[new] <= 0: raise ValueError(f'{old} must be positive on CSV line {line}')
        key = (r['mw'], name)
        if key in seen: raise ValueError('Duplicate measurement name within mass: ' + str(key))
        seen.add(key); rows.append(r)
    if not rows: raise ValueError('No measurements selected; edit input.csv or --mass')
    return sorted(rows, key=lambda r: (r['mw'], r['condition'], r['diameter'], r['N'], r['repeat'], r['dataset']))

def check_input(r):
    folder, name = Path(r['path']), r['dataset']
    if not folder.is_dir(): return 'Folder not found: ' + str(folder)
    metadata = folder / (name + '.txt')
    if not metadata.is_file(): return 'Metadata not found: ' + str(metadata)
    text = metadata.read_text(errors='replace')
    tm = re.search(r'T Dimension["\t\s]+"?(\d+),\s*0\.000\s*-\s*([\d.]+)\s*\[s\]', text)
    pm = re.search(r'X Dimension[^\n]*?([\d.]+)\s*\[um/pixel\]', text)
    if not tm or not pm: return 'Missing time/pixel metadata: ' + str(metadata)
    if int(tm.group(1)) <= 14 or float(tm.group(2)) <= 0 or float(pm.group(1)) <= 0:
        return 'Invalid frame count, duration or pixel size: ' + str(metadata)
    pattern = re.compile(re.escape(name) + r'_C001T(\d+)\.tif$', re.I)
    ids, unexpected = [], []
    for filename in os.listdir(folder):
        if filename.startswith('.'): continue
        match = pattern.fullmatch(filename)
        if match: ids.append(int(match.group(1)))
        elif filename.lower().endswith(('.tif', '.tiff')) and not re.search(r'\(\d+\)', filename):
            unexpected.append(filename)
    if unexpected: return 'TIFF filenames must match the measurement name: ' + str(folder)
    if sorted(ids) != list(range(1, int(tm.group(1)) + 1)):
        return 'Frame numbers do not match metadata 1..N: ' + str(folder)
    return None

def process_record(rec,root,resume):
 mass=rec['mw'];condition=rec['condition'];name=rec['dataset'];folder=Path(rec['path']);cache=root/'run_info/measurements'/(name+'.json')
 if resume and cache.exists():
  old=json.loads(cache.read_text())
  if old.get('complete'):return old
 info=dict(mass=mass,condition=condition,dataset=name,source_dataset=str(folder),started_at_JST=NOW(),complete=False)
 try:
  names=os.listdir(folder)
  meta=folder/(name+'.txt')
  file_prefix=name
  if not meta.is_file():raise FileNotFoundError('Missing metadata: '+str(meta))
  pattern=re.compile(re.escape(file_prefix)+r'_C001T(\d+)\.tif$',re.I)
  canonical=[];copy_names=[];sidecar_count=0;other_tiffs=[]
  for n in names:
   if n.startswith('.'):
    sidecar_count+=n.startswith('._');continue
   m=pattern.fullmatch(n)
   if m:canonical.append((int(m.group(1)),n))
   elif n.lower().endswith(('.tif','.tiff')):
    (copy_names if re.search(r'\(\d+\)',n) else other_tiffs).append(n)
  canonical.sort();text=meta.read_text(errors='replace')
  tm=re.search(r'T Dimension["\t\s]+"?(\d+),\s*0\.000\s*-\s*([\d\.]+)\s*\[s\]',text)
  pm=re.search(r'X Dimension[^\n]*?([\d.]+)\s*\[um/pixel\]',text)
  assert tm and pm,'Missing required time/pixel metadata'
  nmeta,total=int(tm.group(1)),float(tm.group(2));dt=total/(nmeta-1);pixel=float(pm.group(1));ids=[x[0] for x in canonical]
  assert len(canonical)==nmeta and ids==list(range(1,nmeta+1)),'Canonical frame IDs must exactly match metadata 1..N'
  assert not other_tiffs,'Unrecognized TIFF names require explicit review: '+str(other_tiffs[:3])
  nuse=int(min(nmeta,np.floor(200/dt+1e-9)+1));assert nuse>14
  files=[folder/n for _,n in canonical[:nuse]];digest=hashlib.sha256()
  def read(p):
   data=p.read_bytes();digest.update(p.name.encode()+b'\0');digest.update(hashlib.sha256(data).digest());im=tifffile.imread(io.BytesIO(data))
   if im.ndim==3:im=im[:,:,1]
   assert im.shape==(256,256),'Unexpected image shape '+str(im.shape)
   return im.astype(float)
  preframes=np.array([read(p) for p in files[:10]]);pre=preframes.mean(axis=0);post=read(files[10]);P0=float(preframes.mean());assert P0>0
  deficit=(pre-post)/P0;profile=np.bincount(S.bins[S.inside],weights=deficit[S.inside],minlength=60)/S.counts
  sf,pred=S.fit(profile);w=sf['w'];maskf=S.rad<=w;d=int(rec['diameter']);maskset=S.rad<=d/2
  means=np.empty((nuse,2))
  for i,im in enumerate(preframes):means[i]=[im[maskf].mean(),im[maskset].mean()]
  means[10]=[post[maskf].mean(),post[maskset].mean()]
  for i in range(11,nuse):
   im=read(files[i]);means[i]=[im[maskf].mean(),im[maskset].mean()]
  baselines=means[:10].mean(axis=0);assert np.all(baselines>0);norm=means/baselines
  time=np.arange(nuse)*dt;posttime=time[10:]-time[10];fitpred=np.full((nuse,2),np.nan);fitrows=[]
  for j,roi in enumerate(['fitted_1e2','setting']):
   y=norm[10:,j];radius=(w if j==0 else d/2)*pixel
   row=dict(mass=mass,condition=condition,dataset=name,roi_definition=roi,setting_diameter_px=d,N=int(rec['N']),repeat=int(rec['repeat']),radius_um=radius,radius_squared_um2=radius**2,fitted_radius_um=w*pixel,setting_radius_um=d/2*pixel,pixel_size_um=pixel,dt_s=dt,n_frames_available=nmeta,n_frames_used=nuse,fit_window_post_s=float(posttime[-1]),P0_spatial_fullframe= P0,P0_recovery_own_ROI=float(baselines[j]),reference_ring_normalization=False,spatial_fit_success=sf['success'],spatial_fit_at_bound=sf['bound'],spatial_radial_R2=sf['R2'],half_time_s=np.nan,tau_kww_s=np.nan,beta=np.nan,A=np.nan,B=np.nan,fit_R2=np.nan,fit_status='NOT_FIT',half_time_in_observation=False,parameter_at_bound=False,included=True)
   try:
    par,cov=curve_fit(C.kww_recovery,posttime,y,p0=[y[-1],max(y[-1]-y[0],1e-3),10.,.6],bounds=C.KWW_BOUNDS,maxfev=20000)
    A,B,tau,beta=map(float,par);yfit=C.kww_recovery(posttime,*par);fitpred[10:,j]=yfit;th=C.half_recovery_time(tau,beta);noise=np.std(np.diff(y))/np.sqrt(2);res=y-yfit
    assert np.isclose(C.kww_recovery(np.array([th]),*par)[0],A-B/2,atol=1e-9,rtol=1e-8)
    before=int(np.searchsorted(posttime,th));tail=posttime>=.8*posttime[-1];slope=float(np.polyfit(posttime[tail],y[tail],1)[0]);change=slope*.2*posttime[-1]/B if B>0 else np.nan
    sd=np.sqrt(np.diag(cov));bound=bool(A<1e-6 or A>2-1e-6 or B<1e-6 or B>2-1e-6 or tau<=.001001 or beta<=.100001 or beta>=1.999999)
    row.update(half_time_s=th,tau_kww_s=tau,beta=beta,A=A,B=B,fit_R2=float(C.r_squared(y,yfit)),fit_status='FIT_OK',half_time_in_observation=bool(0<th<posttime[-1]),post_points_before_half=before,post_points_after_half=max(0,len(posttime)-before),parameter_at_bound=bound,RMSE=float(np.sqrt(np.mean(res**2))),residual_RMS_over_noise=float(np.sqrt(np.mean(res**2))/noise) if noise>0 else np.nan,late20_change_over_B=change,late20_gap_to_fitted_A_over_B=float((A-y[tail].mean())/B) if B>0 else np.nan,tau_fit_SE_conditional=float(sd[2]),beta_fit_SE_conditional=float(sd[3]),model_remaining_fraction_at_end=float(np.exp(-(posttime[-1]/(1.5*tau))**beta)))
   except Exception as e:row.update(fit_status='FIT_FAILED',fit_error=str(e))
   fitrows.append(row)
  trace=root/'curves'/('trace_'+name+'.csv')
  np.savetxt(trace,np.column_stack([time,time-time[10],means,norm,fitpred]),delimiter=',',header='time_acquisition_s,time_from_first_post_s,mean_fitted_ROI_DN,mean_setting_ROI_DN,normalized_fitted_ROI,normalized_setting_ROI,fit_fitted_ROI,fit_setting_ROI',comments='')
  spatial=root/'spatial';np.savetxt(spatial/('radial_'+name+'.csv'),np.column_stack([np.arange(60),np.arange(1,61),profile,pred,profile-pred]),delimiter=',',header='radial_bin_lower_px,radial_bin_upper_px,observed_deficit_over_fullframe_P0,annular_mean_Gaussian,residual',comments='')
  np.savez_compressed(spatial/('pre_post_deficit_'+name+'.npz'),pre_mean=pre.astype('float32'),post1=post.astype('float32'),relative_deficit=deficit.astype('float32'))
  info.update(complete=True,ended_at_JST=NOW(),source_metadata=str(meta),source_metadata_sha256=sha(meta),canonical_frame_count=len(canonical),n_frames_read=nuse,read_frame_list=[p.name for p in files],read_frames_aggregate_sha256=digest.hexdigest(),excluded_parenthesized_copies=copy_names,excluded_sidecar_files=sidecar_count,spatial_fit=sf,fitrows=fitrows,trace_csv=str(trace),source_dtype='converted_to_float_for_calculation')
 except Exception as e:
  info.update(ended_at_JST=NOW(),processing_error=str(e),traceback=traceback.format_exc(),fitrows=[dict(mass=mass,condition=condition,dataset=name,roi_definition=roi,setting_diameter_px=rec['diameter'],N=rec['N'],repeat=rec['repeat'],fit_status='PROCESSING_FAILED',processing_error=str(e),included=True) for roi in ['fitted_1e2','setting']])
 js(cache,info);return info



def export_results(output, done):
    rows = [q for r in done for q in r['fitrows']]
    tables = output / 'tables'
    tables.mkdir(exist_ok=True)
    write_csv(tables / 'all_measurements_both_ROI.csv', rows)
    for roi in ['fitted_1e2', 'setting']:
        write_csv(tables / ('all_measurements_' + roi + '.csv'), [r for r in rows if r['roi_definition'] == roi])
    spatial = []
    for r in done:
        if r.get('complete'):
            row = dict(mass=r['mass'], condition=r['condition'], dataset=r['dataset'], radius_um=r['fitrows'][0]['fitted_radius_um'])
            row.update(r['spatial_fit']); spatial.append(row)
    write_csv(tables / 'spatial_fit_summary.csv', spatial)
    status = dict(ended_at=NOW(), measurements=len(done), image_processing_failures=sum(not r.get('complete', False) for r in done),
                  fit_failures=sum(r.get('fit_status') != 'FIT_OK' for r in rows), ROI_rows=len(rows),
                  automatic_rejection=False, size_selection=False, diffusion_coefficient_calculated=False)
    js(output / 'run_info' / 'status.json', status)
    return status

def main():
    parser = argparse.ArgumentParser(description='TIFF -> radius and KWW results. Run only 01_run_frap.py.')
    parser.add_argument('--input', type=Path, default=HERE / 'input.csv', help='Measurement list CSV')
    parser.add_argument('--output', type=Path, default=Path('results/run_01'), help='New results directory')
    parser.add_argument('--mass', help='Optional mass label to select, e.g. 20kDa; default: all CSV rows')
    parser.add_argument('--check', action='store_true', help='Check input names/metadata only; do not read TIFF pixels or fit')
    parser.add_argument('--resume', action='store_true', help='Resume the same output with matching input/code/settings')
    args = parser.parse_args()
    csv_path = args.input.expanduser().resolve()
    try:
        records = read_inputs(csv_path, args.mass)
        problems = [p for r in records if (p := check_input(r))]
    except (ValueError, OSError, KeyError) as error:
        parser.exit(2, 'Input error: ' + str(error) + '\n')
    if problems:
        parser.exit(2, 'Input check failed. Edit the CSV and check the files.\n' + '\n'.join(problems[:8]) + '\n')
    print(f'Input check OK: {len(records)} measurements', flush=True)
    if args.check: return 0
    output = args.output.expanduser().resolve()
    if output == HERE or output in HERE.parents:
        parser.exit(2, 'Choose a separate results subdirectory; do not overwrite the source folder.\n')
    for record in records:
        raw = Path(record['path'])
        if output == raw or raw in output.parents or output in raw.parents:
            parser.exit(2, 'Output must be separate from input folders and their parents.\n')
    signature = dict(version='frap_flat_1', records=records, code_sha256={name: sha(HERE / name) for name in ['01_run_frap.py', '02_frap_functions.py']},
                     numpy=np.__version__, scipy=scipy.__version__, tifffile=tifffile.__version__, python=sys.version,
                     pre_frames=10, acquisition_window_s=200, center_xy_zero_based=[131, 131], gamma=C.KWW_GAMMA,
                     KWW_lower_bounds=C.KWW_BOUNDS[0], KWW_upper_bounds=C.KWW_BOUNDS[1])
    marker = output / 'run_info' / 'settings.json'
    if output.exists() and any(output.iterdir()):
        if not args.resume or not marker.is_file() or json.loads(marker.read_text()) != signature:
            parser.exit(2, 'Output is not empty. Choose a new --output, or use --resume for an identical run.\n')
    (output / 'run_info').mkdir(parents=True, exist_ok=True)
    js(marker, signature)
    done = []
    for mass in sorted({r['mw'] for r in records}):
        root = output / mass
        for directory in ['curves', 'spatial', 'run_info/measurements']:
            (root / directory).mkdir(parents=True, exist_ok=True)
        selected = [r for r in records if r['mw'] == mass]
        with ThreadPoolExecutor(max_workers=2) as pool:
            futures = [pool.submit(process_record, r, root, args.resume) for r in selected]
            for future in as_completed(futures):
                result = future.result(); done.append(result)
                print(f'{len(done)}/{len(records)} {mass}: {result["dataset"]} ' + ('OK' if result.get('complete') and all(q.get('fit_status') == 'FIT_OK' for q in result['fitrows']) else 'FAILED'), flush=True)
    done.sort(key=lambda r: (r['mass'], r['condition'], r['dataset']))
    status = export_results(output, done)
    print('Saved:', output, flush=True)
    return 1 if status['image_processing_failures'] or status['fit_failures'] else 0

if __name__ == '__main__':
    raise SystemExit(main())
