"""Read published mask affines and export detection-local coordinates and an isolated reference key."""

from pathlib import Path
import sys, re, json, zipfile, hashlib, csv
from collections import defaultdict, Counter
import nibabel as nib
import numpy as np
import pandas as pd
from scipy import ndimage

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
OUT = HERE / "out"
columns = [
    "cohort",
    "series",
    "visit",
    "detection",
    "x_mm",
    "y_mm",
    "z_mm",
    "volume_mm3",
    "voxel_count",
]


def write(name, rows, cols=None):
    df = pd.DataFrame(rows, columns=cols)
    df.to_csv(OUT / name, index=False, float_format="%.6f")


def read_molab():
    source = pd.read_excel(RAW / "OpenBTAI_MORPHOLOGICAL_MEASUREMENTS.xlsx")
    by_key = defaultdict(list)
    for row in source[["PATIENT", "TIME POINT", "LESION", "TOTALVOLUME"]].itertuples(
        index=False, name=None
    ):
        try:
            by_key[(int(row[0]), int(row[1]), int(row[2]))].append(float(row[3]) * 1000)
        except (ValueError, TypeError):
            pass
    docs = []
    observations = []
    refs = []
    meta = []
    with zipfile.ZipFile(RAW / "NIFTIs_Masks.zip") as z:
        index = defaultdict(list)
        for f in z.namelist():
            if (
                f.startswith("NIFTIs_Masks/")
                and f.lower().endswith(".nii")
                and "/." not in f
            ):
                mm = re.match(r"(\d+)_(\d+)_", Path(f).name)
                if not mm:
                    raise ValueError(f)
                index[tuple(map(int, mm.groups()))].append(f)
        ids = sorted({k[0] for k in index})
        for si, key in enumerate(ids, 1):
            ss = f"M{si:03d}"
            for vi, (_, dt) in enumerate(sorted(k for k in index if k[0] == key)):
                fl = index[key, dt]
                if len(fl) != 1:
                    meta.append(
                        dict(
                            series=ss,
                            visit=vi,
                            reason="duplicate_native_scan_names",
                            files=len(fl),
                        )
                    )
                    continue
                im = nib.Nifti1Image.from_bytes(z.read(fl[0]))
                arr = np.asanyarray(im.dataobj)
                ijk = np.column_stack(np.nonzero(arr))
                values = arr[tuple(ijk.T)].astype("int64")
                ids_int = np.unique(values)
                if any(v % 10 not in (1, 2) or v // 10 < 1 for v in ids_int):
                    meta.append(
                        dict(
                            series=ss,
                            visit=vi,
                            reason="nonconforming_mask_labels",
                            files=len(fl),
                        )
                    )
                    continue
                raw = np.abs(np.linalg.det(im.affine[:3, :3]))
                obs = []
                for code in sorted(set(values // 10)):
                    x = ijk[values // 10 == code]
                    center = nib.affines.apply_affine(im.affine, x.mean(axis=0))
                    actual = len(x) * raw
                    vols = by_key.get((key, dt, code), [])
                    corroborated = bool(
                        len(vols) == 1
                        and abs(vols[0] - actual) <= max(1.1 * raw, 0.02 * actual)
                    )
                    obs.append((center, actual, len(x), int(code), corroborated))
                docs.append(
                    dict(
                        cohort="MOLAB",
                        series=ss,
                        visit=vi,
                        width=len(obs),
                        coordinate_frame="native",
                    )
                )
                for di, (center, vol, count, code, ok) in enumerate(
                    sorted(obs, key=lambda a: tuple(a[0])), 1
                ):
                    observations.append(["MOLAB", ss, vi, di, *center, vol, count])
                    refs.append(
                        dict(
                            series=ss,
                            visit=vi,
                            detection=di,
                            published_mask_lesion=code,
                            volume_confirmed=int(ok),
                        )
                    )
    print(
        "MOLAB",
        len(ids),
        len(index),
        len(docs),
        len(observations),
        "ref confirmation",
        sum(t["volume_confirmed"] for t in refs),
        "exclude",
        len(meta),
        flush=True,
    )
    write("molab.csv", observations, columns)
    write("molab_visits.csv", docs)
    write("molab_ref.csv", refs)
    write("molab_qc.csv", meta, ["series", "visit", "reason", "files"])


def read_proteas():
    rows = []
    visits = []
    small = 0
    labelhist = Counter()
    anomalies = []
    reference_affine = None
    for fold in sorted((RAW / "masks").glob("P*")):
        if not (fold / "members.json").exists():
            continue
        files = []
        for f in fold.glob("*.nii*"):
            v = re.search(r"(?:baseline|fu[_\s-]?(\d+))", f.name.lower())
            if v is None:
                anomalies.append((fold.name, f.name, "unrecognized visit"))
                continue
            files.append((int(v.group(1) or 0), f))
        if len({v for v, f in files}) != len(files):
            raise ValueError(f"duplicate {fold.name}")
        for vi, f in sorted(files):
            im = nib.load(f)
            arr = np.asanyarray(im.dataobj)
            if reference_affine is None:
                reference_affine = im.affine
            if not np.allclose(im.affine, reference_affine):
                anomalies.append((fold.name, f.name, "different affine"))
            labelhist.update(set(np.unique(arr).tolist()))
            raw = np.abs(np.linalg.det(im.affine[:3, :3]))
            obj = (arr == 1) | (arr == 2)
            idx = np.where(obj)
            # Label only the tight crop, maintaining the original voxel indices.
            blobs = []
            if idx[0].size:
                lo = np.array([a.min() for a in idx])
                hi = np.array([a.max() + 1 for a in idx])
                roi = obj[tuple(slice(i, j) for i, j in zip(lo, hi))]
                lab, num = ndimage.label(roi, np.ones((3, 3, 3), dtype=bool))
                pos = np.column_stack(np.nonzero(lab))
                vs = lab[tuple(pos.T)]
                for j in range(1, num + 1):
                    s = pos[vs == j]
                    center = nib.affines.apply_affine(im.affine, s.mean(axis=0) + lo)
                    blobs.append((center, len(s) * raw, len(s)))
                    small += int(len(s) * raw < 14)
            visits.append(
                dict(
                    cohort="PROTEAS",
                    series=fold.name,
                    visit=vi,
                    width=len(blobs),
                    coordinate_frame="published_BraTS",
                )
            )
            for di, (center, vol, nv) in enumerate(
                sorted(blobs, key=lambda a: tuple(a[0])), 1
            ):
                rows.append(["PROTEAS", fold.name, vi, di, *center, vol, nv])
    print(
        "PROTEAS",
        len(visits),
        len(rows),
        "tiny components (<14 mm3)",
        small,
        "labels per mask",
        dict(labelhist),
        "other",
        anomalies,
        flush=True,
    )
    write("proteas.csv", rows, columns)
    write("proteas_visits.csv", visits)
    (OUT / "proteas_qc.json").write_text(
        json.dumps({"labels_per_mask": labelhist, "anomalies": anomalies})
    )


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    if "molab" in sys.argv:
        read_molab()
    if "proteas" in sys.argv:
        read_proteas()
