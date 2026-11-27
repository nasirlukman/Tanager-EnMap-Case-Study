# Data folder (not tracked by git)

Notebook 1 downloads and preprocesses imagery into this folder. Everything here
except this README is ignored by git. Expected layout for the Salt Lake City
example:

```
data/
  salt_lake/
    TANAGER/
      20250911_191547_88_4001_ortho_sr_hdf5.h5     # downloaded by notebook 1
      20250911_191547_88_4001_ortho_beta_udm.tif   # downloaded by notebook 1
      TANAGER_preprocessed.tif                     # written by notebook 1
    ENMAP/
      ENMAP01-____L2A-DT0000148670_20250823T185008Z_006_*-SPECTRAL_IMAGE.TIF
      ENMAP01-____L2A-DT0000148670_20250823T185008Z_006_*-METADATA.XML
      ENMAP01-____L2A-DT0000148670_20250823T185008Z_006_*-QL_QUALITY_CLOUD.TIF
      ENMAP01-____L2A-DT0000148670_20250823T185008Z_006_*-QL_QUALITY_CLOUDSHADOW.TIF
      ENMAP01-____L2A-DT0000148670_20250823T185008Z_006_*-QL_QUALITY_CIRRUS.TIF
      ENMAP_preprocessed.tif                       # written by notebook 1
```

The EnMAP scene is ordered from https://eoweb.dlr.de (collection
`ENMAP_HSI_L2A`) and unpacked into `ENMAP/` by hand.

Notebook 2 only needs the two `*_preprocessed.tif` files (about 75 MB and
20 MB). Point it to another folder with the `SALT_LAKE_DIR` environment
variable.
