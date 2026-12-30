"""Register MOLAB visits from a local ZIP. No network requests."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path
import re
import threading
import zipfile

import nibabel as nib
import numpy as np
import pandas as pd
import SimpleITK as sitk
FLIP = np.diag([-1., -1., 1.])

def physical_image(nii, sample_mm):
    spacing = np.linalg.norm(nii.affine[:3,:3],axis=0)
    stride = np.maximum(1, np.rint(sample_mm / spacing).astype(int)) if sample_mm else np.ones(3,int)
    data = np.asanyarray(nii.dataobj[tuple(slice(None,None,int(k)) for k in stride)]).astype(np.float32)
    if data.ndim != 3:
        raise ValueError('Expected a three-dimensional volume')
    x = sitk.GetImageFromArray(data.transpose(2, 1, 0))
    aff = FLIP @ nii.affine[:3, :]
    aff[:, :3] = aff[:, :3] * stride
    scale = np.linalg.norm(aff[:, :3], axis=0)
    unit = aff[:, :3] / scale
    left, _, right = np.linalg.svd(unit)
    rot = left @ right
    if np.max(np.abs(rot - unit)) > .002:
        raise ValueError('Nonorthogonal image grid')
    x.SetOrigin(tuple(aff[:, 3]))
    x.SetSpacing(tuple(scale))
    x.SetDirection(tuple(rot.ravel()))
    return x

def fit(base, image):
    initial = sitk.CenteredTransformInitializer(base, image, sitk.Euler3DTransform(), sitk.CenteredTransformInitializerFilter.GEOMETRY)
    reg = sitk.ImageRegistrationMethod()
    reg.SetMetricAsMattesMutualInformation(32)
    reg.SetMetricSamplingStrategy(reg.REGULAR)
    reg.SetMetricSamplingPercentage(.10, 42)
    reg.SetInterpolator(sitk.sitkLinear)
    reg.SetOptimizerAsRegularStepGradientDescent(2., .01, 120, gradientMagnitudeTolerance=1e-7)
    reg.SetOptimizerScalesFromPhysicalShift()
    reg.SetShrinkFactorsPerLevel([4,2,1])
    reg.SetSmoothingSigmasPerLevel([2.,1.,0.])
    reg.SmoothingSigmasAreSpecifiedInPhysicalUnitsOn()
    reg.SetInitialTransform(initial, inPlace=False)
    return reg.Execute(base,image).GetInverse(), reg.GetMetricValue()

def run(args):
    sitk.ProcessObject.SetGlobalDefaultNumberOfThreads(1)
    work=args.work
    work.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(args.masks) as maskzip:
        mnames={tuple(Path(p).name.split('_')[:2]):p for p in maskzip.namelist() if p.startswith('NIFTIs_Masks/') and p.endswith('.nii') and '/.' not in p}
    ids=sorted({a for a,b in mnames})
    visits=pd.read_csv(args.inputs/'molab_visits.csv')
    obs=pd.read_csv(args.inputs/'molab.csv')
    local=threading.local()
    def images():
        if not hasattr(local,'z'):
            local.z=zipfile.ZipFile(args.images)
            local.members={tuple(Path(p).name.split('_')[:2]):p for p in local.z.namelist() if '__MACOSX' not in p and '/.' not in p and p.endswith(('.nii','.nii.gz'))}
        return local.z,local.members
    def one(code):
        out=work/(code+'.csv')
        if out.exists():return
        print('starting',code,flush=True)
        pid=ids[int(code[1:])-1]
        dates=sorted(b for a,b in mnames if a==pid)
        measured=sorted(visits.loc[visits.series==code,'visit'])
        rows=[]
        with zipfile.ZipFile(args.masks) as mz:
            base=None
            for vi in measured:
                key=(pid,dates[vi])
                iz,names=images()
                if key not in names: raise ValueError('Image missing for '+code+' visit '+str(vi))
                if args.image_cache and (f:=args.image_cache/code/(str(vi)+'.nii')).is_file():
                    n=nib.load(f)
                else:
                    raw=iz.read(names[key])
                    if names[key].endswith('.gz'):
                        import gzip
                        raw=gzip.decompress(raw)
                    n=nib.Nifti1Image.from_bytes(raw)
                    del raw
                mask=nib.Nifti1Image.from_bytes(mz.read(mnames[key]))
                if n.shape!=mask.shape or not np.allclose(n.affine,mask.affine,atol=.001,rtol=1e-6):
                    raise ValueError('Source mask/image grid mismatch in '+code+' visit '+str(vi))
                im=physical_image(n,args.sample_mm)
                del n,mask
                if base is None:
                    base=im; inv=None; score=None
                else:
                    inv,score=fit(base,im)
                scan=obs[(obs.series==code)&(obs.visit==vi)].copy()
                xyz=scan[['x_mm','y_mm','z_mm']].to_numpy()
                if inv is not None:
                    xyz=np.array([FLIP@np.array(inv.TransformPoint(tuple(FLIP@v))) for v in xyz]).reshape(-1,3)
                scan[['x_mm','y_mm','z_mm']]=xyz
                scan['mi_objective']=score
                rows.append(scan)
                print('visit',code,vi,flush=True)
                del im
        temp=out.with_suffix('.tmp')
        pd.concat(rows).to_csv(temp,index=False,float_format='%.6f')
        temp.replace(out)
        print(code,len(measured),'complete',flush=True)
    def safe(code):
        try: one(code)
        except Exception as e:
            print('FAILED',code,type(e).__name__,str(e)[:220],flush=True)
    with ThreadPoolExecutor(args.workers) as ex:
        selected=[c for c in sorted(visits.series.unique()) if args.begin<=int(c[1:])<=args.end]
        list(ex.map(safe,selected))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,default=Path('inputs'))
    p.add_argument('--masks',type=Path,required=True)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--image-cache',type=Path)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--begin',type=int,default=1);p.add_argument('--end',type=int,default=75)
    p.add_argument('--sample-mm',type=float,default=2.,help='Nominal native sampling for expanded registration; zero uses full resolution')
    p.add_argument('--images',type=Path,required=True)
    run(p.parse_args())
