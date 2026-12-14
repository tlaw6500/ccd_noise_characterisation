# CCD Noise Characterization (MATLAB)

Detector calibration and photon transfer curve analysis completed for Cornell University Department of Astronomy coursework (February 2025).

## What This Repo Contains
- `REPORT/ccd_noise_characterisation.m`: Extracts PDS image headers, subtracts zero-exposure bias frames across flux levels and exposure times, masks the central detector region by Bayer RGB channel, and fits spatial gain via weighted least squares (`lscov`).
- `REPORT/*.png`: Output diagnostic plots (`Spatial_Gain.png`, `Linearity_Flux.png`, `Linearity_Time.png`, `Responsitivity.png`).
- `SUBROUTINES/`: Course-provided PDS/ISIS label parsing and image-reading utilities (`pds_label_parse_v2.m`, `pds_label_parse_v3.m`, `read_isis.m`, authored by Alex Hayes).
