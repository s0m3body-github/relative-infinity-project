# Public inputs for J0348+0432

| Record | What is archived here | Retrieval |
| --- | --- | --- |
| Antoniadis et al. (2013), Table 1 and supplementary Figs. 5 and 6 | 31 polarization angles, their errors, 8,121 residuals in orbital phase and the same 8,121 in approximate date. The last two columns of the timing CSV give the plotted standard error and the error-bar midpoint. | [Authors’ PDF](https://arxiv.org/pdf/1304.6875) |
| Spiewak et al., MeerTime census | Unmodified J0348 PSRFITS profile, eight channels, in the authors’ calibrated Stokes convention. The authors distribute the data under CC BY 4.0. | [Dataset, creators and license](https://zenodo.org/records/5347875) · [Study](https://arxiv.org/abs/2204.04115) |
| Lower et al., UTMOST release | Original arrival times, fitted parameters and observatory clock at revision e6c36c2, with its MIT license. The cadence and 41 errors are independent of the three-telescope plot. | [Telescope release](https://github.com/Molonglo/TimingDataRelease1/tree/e6c36c26b54749d89d29c148da98f0919b3ce5a8) · [Publication](https://arxiv.org/abs/2002.12481) |
| JPL DE405 and GPS clock | Kernel SHA-256 verified on download. The 1,020 daily GPS-to-UTC rows in the local file bracket the observation times. Use PINT 1.1.5, its Molonglo ITRF position and TT(TAI). | [JPL kernel](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de405.bsp) · [IPTA clock archive](https://github.com/ipta/pulsar-clock-corrections/blob/main/T2runtime/clock/gps2utc.clk) |
| Curyło et al. (2023), Table 2 and Fig. 7 | Orbital axis and error, 22 retained wideband arrival dates. Figure 7 is rasterized. The archive comparison uses its date coordinates. | [Journal article](https://doi.org/10.3847/1538-4357/aca535) · [Institutional copy of journal PDF](https://research-management.mq.edu.au/ws/portalfiles/portal/333991338/333187295.pdf) |
| CSIRO Parkes archive | Frozen 424-row source manifest. Selecting raw Medusa pulsar scans, dropping duplicate processing and joining file sections gives 89 observations. | [Archive query service](https://data.csiro.au/psrdavo/tap/examples) · [Archive description](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/parkes-observatory-pulsar-data-archive/2784D514AA4258F5048E1DA2F9F9DF57) |
| Saffer et al. (2025), Table 1 and projected-axis drift | New mass function, proper motion, orbital axis and its derivative. The fit includes earlier telescope data. | [Journal article](https://doi.org/10.3847/2041-8213/adc25e) |
| Freire and Wex (2010), Reardon et al. (2020) | Harmonic timing parametrization and an independent inclination measurement for another pulsar through scintillation. | [Timing](https://arxiv.org/abs/1007.0933) · [Scintillation](https://arxiv.org/abs/2009.12757) |

To retrieve the Parkes manifest use the following ADQL query at the archive’s synchronous TAP endpoint with CSV format. A later archive can contain additional observing runs. The local reduction uses the frozen manifest. [CSIRO TAP](https://data.csiro.au/psrdavo/tap)

```sql
SELECT projid,date_obs,src_name,frontend,backend,obs_mode,obsfreq,obsbw,
       obsnchan,filename,filesize,obs_length,stt_imjd,stt_smjd,doi,filepath,
       data_collection_id
FROM psrda.pulsar_obs
WHERE src_name='J0348+0432' OR src_name='0348+0432'
ORDER BY stt_imjd,stt_smjd
```

The phase and time residual tables come from the line coordinates in Poppler’s SVG rendering of PDF page 40. The independent small circles supply the residual centres. Error-bar midpoints give an alternative graphical estimate. Page 39 supplies the 31 measured points in the angle panel. Most of the quoted timing precision resides in the Arecibo data. The archives do not provide the covariance needed to combine the figure analysis with the paper's fitted harmonic as separate measurements. [Extraction code](archive.py) · [Input and result hashes](results/replay.json)
