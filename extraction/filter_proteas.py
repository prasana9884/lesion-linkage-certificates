"""Perform the analysis reader's inclusive stored-volume test. Preserve IDs."""
from pathlib import Path
import pandas as pd
from fractions import Fraction
root=Path(__file__).resolve().parent/'out'
df=pd.read_csv(root/'proteas.csv',dtype=str)
if not df.volume_mm3.notna().all()or df.duplicated(['series','visit','detection']).any():
    raise ValueError('Incomplete volume column or duplicate detection key')
df.loc[df.volume_mm3.map(Fraction)>=14].to_csv(root/'proteas_filtered.csv',index=False,float_format='%.6f')
