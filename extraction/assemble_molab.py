"""Combine registered observations after validating coverage of all source patients and visits."""
from pathlib import Path
import argparse,numpy as np,pandas as pd
def assemble(inputs,parts,results):
    obs=pd.read_csv(inputs/'molab.csv');v=pd.read_csv(inputs/'molab_visits.csv')
    expected=set(v.series);observed={f.stem for f in parts.glob('M*.csv')}
    if expected!=observed:raise ValueError(f'Missing completed registrations: {sorted(expected-observed)}')
    frames=[pd.read_csv(parts/(s+'.csv')) for s in sorted(expected)]
    full=pd.concat(frames,ignore_index=True)
    keys=['series','visit','detection']
    assert len(full)==len(obs) and not full.duplicated(keys).any() and set(map(tuple,full[keys].to_numpy()))==set(map(tuple,obs[keys].to_numpy()))
    assert np.isfinite(full[['x_mm','y_mm','z_mm']]).all().all()
    fits=full[['series','visit','mi_objective']].drop_duplicates().sort_values(['series','visit'])
    assert len(fits)==len(v)
    first=fits.visit==fits.groupby('series').visit.transform('min')
    assert fits.loc[~first,'mi_objective'].notna().all()
    fits.to_csv(results/'molab_expanded_registration_fits.csv',index=False)
    full.drop(columns='mi_objective').to_csv(inputs/'molab_expanded.csv',index=False,float_format='%.6f')
    v=v.copy();v['coordinate_frame']='first_available_annotated_MRI_rigid_approx_2mm_sampling'
    v.to_csv(inputs/'molab_expanded_visits.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,default=Path('inputs'));p.add_argument('--registrations',type=Path,required=True);p.add_argument('--results',type=Path,default=Path('results'));a=p.parse_args();assemble(a.inputs,a.registrations,a.results)
