# From existing observations to centroids

Use a private working copy outside any public repository. Run with assertions enabled, in this directory. Files in raw, out, ucsd_output, fits and qc, including the MOLAB crosswalk, remain local. These tools contain no scans or download code. Use only already authorized files. The dependency pins are a suggested environment for Python 3.12. An end-to-end image rerun has not been demonstrated.

    python3 -m pip install -r requirements.txt

## UCSD-BMETS-Longitudinal

Use the published visit schedule with columns series and visit, one unique row per scheduled visit. Use the original BMETS#### series codes and integer visits. The local loader expects BMETS####_n-seg.nii or .nii.gz and checks scheduled series for completeness. Do not derive the schedule by listing the available masks.

    python3 extract_ucsd.py --schedule /path/to/ucsd_public_schedule.csv --masks /path/to/mask_directory

Outputs include ucsd_output/ucsd.csv and ucsd_visits.csv. Processing uses label 3, 26-connectivity and at least 14 cubic millimetres before numbering. The original cohort function is retained with a local CSV writer and a stand-alone interface.

## PROTEAS

Use the authorized local directory of series archives named P*.zip. Work from a fresh directory to avoid mixing collections. Inspect out/proteas_qc.json before using the points.

    python3 prepare_proteas.py /path/to/series_archives
    python3 extract.py proteas
    python3 filter_proteas.py

The local adapter preserves the original mask member rule. The original extractor handles the visit identifiers, crop, labels 1 and 2, 26-connected components, affine transforms, sorting and numbering. The final step keeps stored volumes of at least 14 cubic millimetres and preserves the detection IDs. Retain out/proteas_visits.csv including visits with no surviving point.

## MOLAB Expanded

In raw/ place NIFTIs_Masks.zip and OpenBTAI_MORPHOLOGICAL_MEASUREMENTS.xlsx. Supply the original image ZIP separately with --images. Use the documented first-available-scan registration defaults. The registration driver operates on source series numbers 1 through 75 by default. Assembly checks all expected series, visits and detection keys. Inspect QC and the identity of the source releases.

    python3 extract.py molab
    mkdir -p fits qc
    python3 register_molab.py --inputs out --masks raw/NIFTIs_Masks.zip --images /path/to/images.zip --work fits --workers 1 --sample-mm 2
    python3 assemble_molab.py --inputs out --registrations fits --results qc

The extraction and assembly scripts retain the original arithmetic. Only the archive interface and documentation of the registration driver were changed for local use. Retain out/molab_expanded.csv and out/molab_expanded_visits.csv. The file molab_ref.csv links to source identifiers. Never add it to a public archive.

## Interpretation

These steps generate collection-specific point tables. They do not reconstruct a selection ledger, guarantee identical historical transforms, establish the 577 input decisions or reproduce timings. Section S3 describes the additional inclusion rules. The proof checker starts from stored integer points in a different, reduced format. No row of an independently extracted CSV should be treated as a verified match to a study row without checking provenance, visit, label and frame.
