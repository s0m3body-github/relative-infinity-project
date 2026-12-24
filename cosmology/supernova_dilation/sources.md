# Input records and provenance

The photometry comes from the authors’ public release at revision `8ebec41f9a4c82dbccd0eaea700ac4ba91e5baca`. Four `?BAND_pickled_data` files give per-filter widths. Three `power_dispersion_pickle_?` files give individual reference-curve dispersions over trial exponents. The extraction takes the median of positive scatter values per band at each trial. The three band medians are subsequently averaged with equal weight to reproduce the combined scan. The authors’ repository is distributed under [its GPL v3 license](inputs/White-LICENSE). [Original repository](https://github.com/ryanwhite1/DES-Time-Dilation/tree/8ebec41f9a4c82dbccd0eaea700ac4ba91e5baca) · [Paper](https://arxiv.org/abs/2406.05050)

The DES five-year release supplies calibrated photometry and metadata. Two pinned editions supply the files below. The light-curve export includes flux measurements and model samples side by side. Select DATA_MODEL = 1 and read only SNID, BAND, MJD, FLUXCAL and FLUXCALERR. This retains the upstream quality selection. The HEAD FITS supplies the spectroscopic Ia flag (SNTYPE = 1). The 2024 metadata table supplies the DES survey indicator (IDSURVEY = 10), zHEL, PKMJD, HOST_LOGMASS and PROBCC_BEAMS. Rows with core-collapse posterior below 0.5 enter the direct analysis. No distance moduli, SALT widths, synthetic fluxes or rest-frame phases are used as dependent variables. [DES data release](https://arxiv.org/abs/2406.05046) · [Released light curves and headers](https://github.com/des-science/DES-SN5YR/tree/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/0_DATA) · [2024 metadata dictionary](https://github.com/des-science/DES-SN5YR/tree/09601a96fcd608d0f7b58c3fe2162c4e186b05e5/4_DISTANCES_COVMAT)

To recreate the portable inputs, use a work directory beneath the project and these filenames. The analysis itself runs entirely offline from the bundled CSV files.

```sh
mkdir -p build/des-originals
git clone https://github.com/ryanwhite1/DES-Time-Dilation.git build/des-originals/white
git -C build/des-originals/white checkout --detach 8ebec41f9a4c82dbccd0eaea700ac4ba91e5baca
curl -fL https://raw.githubusercontent.com/des-science/DES-SN5YR/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/0_DATA/DES5YR_SALT3_LCFIT.LCPLOT.gz -o build/des-originals/LC.gz
curl -fL https://raw.githubusercontent.com/des-science/DES-SN5YR/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/0_DATA/DES-SN5YR_DES/DES-SN5YR_DES_HEAD.FITS.gz -o build/des-originals/HEAD.FITS.gz
curl -fL https://raw.githubusercontent.com/des-science/DES-SN5YR/09601a96fcd608d0f7b58c3fe2162c4e186b05e5/4_DISTANCES_COVMAT/DES-SN5YR_HD%2BMetaData.csv -o build/des-originals/meta.csv
(cd build/des-originals && sha256sum -c ../../cosmology/supernova_dilation/source_hashes.txt)
build/des-env/bin/python -m cosmology.supernova_dilation.prepare build/des-originals --out build/des-originals/csv
```
