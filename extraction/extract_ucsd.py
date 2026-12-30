"""External cohorts. Operates on released, co-registered segmentations and an independent visit schedule."""
from pathlib import Path
import re
import numpy as np,pandas as pd
from scipy import ndimage
def save(df,out,name):
    df.to_csv(out/(name+'.csv'),index=False)

def ucsd(inputs,out,mask_root):
    schedule=pd.read_csv(inputs/'ucsd_public_schedule.csv')
    patients=schedule.groupby('series').size().rename('published_visits').reset_index()
    paths={}
    if mask_root is not None:
        for p in Path(mask_root).rglob('*-seg.nii*'):
            m=re.fullmatch(r'(BMETS\d{4})_(\d+)-seg\.nii(?:\.gz)?',p.name)
            if not m:continue
            k=(m[1],int(m[2]))
            if k in paths:raise ValueError('Duplicate UCSD mask for '+str(k))
            paths[k]=p
    known=set(map(tuple,schedule[['series','visit']].to_numpy()))
    if paths.keys()-known:raise ValueError('Mask visit absent from the released UCSD schedule')
    patients['masks_available']=[sum((ss,v) in paths for v in schedule.loc[schedule.series.eq(ss),'visit']) for ss in patients.series]
    patients['complete_mask_series']=patients.published_visits.eq(patients.masks_available)
    patients['three_or_more_scheduled']=patients.published_visits.ge(3)
    save(patients,out,'external_ucsd_access')
    if not paths:return False
    import nibabel as nib
    obs=[];vis=[]
    for ss in patients.loc[patients.complete_mask_series,'series']:
        first=None
        for v in schedule.loc[schedule.series.eq(ss),'visit'].sort_values():
            img=nib.load(paths[ss,v]);aff=np.asarray(img.affine);unit=img.header.get_xyzt_units()[0]
            if unit not in ('mm','unknown') or len(img.shape)!=3:raise ValueError('Expected 3D MRI in mm')
            if not np.isfinite(aff).all() or abs(np.linalg.det(aff[:3,:3]))<1e-9:raise ValueError('Invalid NIfTI affine')
            if first is None:first=(img.shape,aff)
            # The provider registers these masks to the first T1c. Different
            # sampling grids can still represent the same physical coordinate frame.
            same_grid=(img.shape==first[0] and np.allclose(first[1],aff,atol=.05,rtol=1e-5))
            data=np.asanyarray(img.dataobj)
            if not np.isin(np.unique(data),[0,1,2,3,4]).all():raise ValueError('Unexpected UCSD tissue labels')
            components,n=ndimage.label(data==3,structure=np.ones((3,3,3),bool));vol=abs(np.linalg.det(aff[:3,:3]))
            sizes=np.bincount(components.ravel(),minlength=n+1)
            kept=np.flatnonzero(sizes[1:]*vol>=14)+1
            if len(kept):
                centers=np.atleast_2d(ndimage.center_of_mass(data==3,components,kept))
                xyz=nib.affines.apply_affine(aff,centers)
                for d,(label,point) in enumerate(zip(kept,xyz),1):
                    obs.append(dict(series=ss,visit=v,detection=d,x_mm=point[0],y_mm=point[1],z_mm=point[2],volume_mm3=sizes[label]*vol))
            vis.append(dict(series=ss,visit=v,width=len(kept),coordinate_frame='published_first_scan_T1c',same_voxel_grid_as_first=bool(same_grid),header_spatial_unit=unit))
    if not vis:return False
    pd.DataFrame(obs,columns=['series','visit','detection','x_mm','y_mm','z_mm','volume_mm3']).to_csv(inputs/'ucsd.csv',index=False,float_format='%.6f')
    pd.DataFrame(vis).to_csv(inputs/'ucsd_visits.csv',index=False)
    save(pd.DataFrame(vis),out,'ucsd_mask_visits_processed')
    return bool(obs)


if __name__=='__main__':
    import argparse,shutil
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--schedule',required=True,type=Path)
    parser.add_argument('--masks',required=True,type=Path)
    parser.add_argument('--out',default=Path('ucsd_output'),type=Path)
    args=parser.parse_args()
    df=pd.read_csv(args.schedule)
    if df.empty or df[['series','visit']].isna().any().any() or df.duplicated(['series','visit']).any():
        raise ValueError('Invalid or duplicate series and visit')
    args.out.mkdir(parents=True,exist_ok=False)
    shutil.copyfile(args.schedule,args.out/'ucsd_public_schedule.csv')
    if not ucsd(args.out,args.out,args.masks):raise SystemExit('No usable complete scheduled series with retained points')
