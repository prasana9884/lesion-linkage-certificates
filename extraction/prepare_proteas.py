"""Extract only tumor masks from previously authorized local series archives."""
import argparse,json,shutil,zipfile
from pathlib import Path
def run(root):
    base=Path(__file__).resolve().parent/'raw'/'masks'
    sources=sorted(root.glob('P*.zip'))
    if not sources:raise ValueError('Expected P*.zip in the specified folder')
    for p in sources:
        with zipfile.ZipFile(p) as z:
            names=[s for s in z.namelist()if not s.startswith('__MACOSX/')and not Path(s).name.startswith('._')]
            chosen=[s for s in names if s.lower().endswith(('.nii','.nii.gz'))and ('tumor_mask'in s.lower()or 'tumor_segmentation/'in s.lower())]
            if not chosen:raise ValueError('No tumor masks in '+p.name)
            if len({Path(s).name.casefold()for s in chosen})!=len(chosen):raise ValueError('Duplicate mask name in '+p.name)
            dest=base/p.stem
            dest.mkdir(parents=True,exist_ok=False)
            for name in chosen:
                if '\\'in name:raise ValueError('Invalid member name')
                with z.open(name)as i,(dest/Path(name).name).open('xb')as o:shutil.copyfileobj(i,o)
            (dest/'members.json').write_text(json.dumps(chosen))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    run(p.parse_args().folder)
