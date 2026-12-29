[README.md](https://github.com/user-attachments/files/36956622/README.md)
# Seagrass, pH and dissolved oxygen: data and R code for a meta-analysis

Data, R scripts and supplementary tables for a systematic review and meta-analysis comparing pH and dissolved oxygen (DO) in seagrass, other vegetated and unvegetated coastal habitats. The literature search covered studies published up to December 2022.

This work forms Chapter 2 of the PhD thesis of Ahmed H. Mohamed and is published as:

> Mohamed, A. H., Diele, K., Fusi, M., Huxham, M. (2026). The role of seagrass in modifying dissolved oxygen and pH in coastal systems: A meta-analysis. *Estuarine, Coastal and Shelf Science*, 336, 109845. https://doi.org/10.1016/j.ecss.2026.109845

The script was revised after publication. Some values therefore differ from the article. For example, one repeated row was removed from the pH effect sizes, and a GAM with habitat was added.

## Files

| File | Contents |
|---|---|
| `data.csv` | Records extracted from the published studies, one row per record (300 rows) |
| `data_pH.csv` | Paired seagrass and non-seagrass comparisons used for the pH effect sizes |
| `data_DO.csv` | Paired seagrass and non-seagrass comparisons used for the DO effect sizes |
| `chapter2_analysis.R` | Runs all analyses and makes Figures 4 to 7, Tables 2 and 3, and the supplementary tables made in R |
| `seacarb r script.R` | Converts pH from the NBS scale to the total scale with the package seacarb |
| `Chapter2_tables_supplementary materials.xlsx` | Supplementary tables, one per sheet |

## How to run the analysis

1. Download the repository and keep the three data files in the same folder as `chapter2_analysis.R`.
2. Open the script in R or RStudio and set the working directory to that folder.
3. Run the whole script. Missing packages are installed automatically.

Results are saved in a new folder called `output`. It contains the figures, an Excel file with the tables, and a text file with the R and package versions.

Two settings at the top of the script can be changed:

- `remove_outliers_for_tests`: removes values beyond 1.5 times the interquartile range before testing pH range, DO range and H+ change. The default is `TRUE`.
- `remove_duplicate_rows`: drops exact copies of rows in the two effect size files. The default is `TRUE`.

R packages used: dplyr, ggplot2, patchwork, ggbeeswarm, mgcv, emmeans, FSA, meta, openxlsx, png and seacarb.

## Columns in `data.csv`

R replaces the spaces in column names with dots, so `Mean pH` becomes `Mean.pH`. Empty cells are missing values. The file uses Windows-1252 text encoding.

| Column | Meaning |
|---|---|
| `Identifier` | Study (authors and year) |
| `Location`, `Latitude`, `Longitudes` | Study site. Coordinates are in decimal degrees where available |
| `Variability` | Type of variability reported: diel, hourly, discrete, spatial or seasonal. Seasonal records are excluded by the script |
| `season`, `Season aggreagated` | Season as reported, and grouped |
| `Habitat` | Habitat as described in the study |
| `Treatment` | Habitat group used in the analysis: seagrass, other vegetated habitat or unvegetated |
| `RV1` | pH variable or scale as reported |
| `Mean pH`, `Min pH`, `Max pH` | Mean, minimum and maximum pH |
| `pH Range` | pH range. In some records this is the range given by the study, not maximum minus minimum |
| `sample size` | Sample size for pH |
| `nighttime pH change`, `daytime pH change` | Minimum minus mean pH, and maximum minus mean pH |
| `Initial H` | H+ concentration calculated from mean pH |
| `H elevation`, `percentage H elevation` | Night-time increase in H+, and as a percentage of the initial value |
| `H reduction`, `percentage H reduction` | Daytime decrease in H+, and as a percentage of the initial value (negative) |
| `RV2` | DO variable and unit as reported |
| `mean DO` | Mean DO in the reported unit (see `RV2`) |
| `mean DO mg l` | Mean DO converted to mg/L |
| `mean DO concentration` | Mean DO as percentage saturation |
| `n DO` | Sample size for DO |
| `min DO`, `max DO`, `DO range mg l` | Minimum, maximum and range of DO in mg/L (see the exceptions below) |
| `light mean`, `light umol m s` | Light in the reported unit, and in µmol m⁻² s⁻¹ |
| `Temperature mean`, `Salinity mean` | Mean temperature (°C) and salinity |
| `Depth (m)` | Water depth in metres |
| `Species` | Plant species reported |
| `research type` | Field, laboratory or model |
| `Paper title` | Title of the source study |
| Last column (no name) | Notes on data extraction |

## Columns in `data_pH.csv` and `data_DO.csv`

| Column | Meaning |
|---|---|
| `ID` | Study (authors and year) |
| `year` | Year of publication (pH file only) |
| `Treatment` | Habitat compared with the control (seagrass) |
| `sg_mean`, `sg_sd`, `sg_n` | Mean, standard deviation and sample size in seagrass |
| `nsg_mean`, `nsg_sd`, `nsg_n` | Mean, standard deviation and sample size in the non-seagrass control |
| `se`, `C se` | Standard error for seagrass and control, where reported (pH file only) |

DO values are in mg/L. Some studies give more than one comparison.

## Notes on the data

- pH values reported without a scale were assumed to be on the total scale.
- The seagrass group includes four records of *Vallisneria americana*, a mainly freshwater plant (Su et al. 2020 and Findlay et al. 2006).
- One record (Chou et al. 2021) has 0 for both temperature and salinity. These are missing values.
- Minimum, maximum or range of DO is still in the reported unit, not mg/L, in a few records: Berg et al. 2019, Sfriso and Marcomini 1997, Howarth et al. 2014, Kindeberg et al. 2020, Staudinger et al. 2018, Lee et al. 2019 and Hume et al. 2011.
- Sample sizes for some studies are numbers of sensor readings, which are not independent replicates.

## Licence

Code: MIT License. Data and tables: Creative Commons Attribution 4.0 International (CC BY 4.0).

The data were extracted from published studies. Please also cite the original study when using individual records.

## How to cite

Please cite the article above and this repository:

> Mohamed, A. H., Diele, K., Fusi, M., Huxham, M. (2026). Seagrass, pH and dissolved oxygen: data and R code for a meta-analysis (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25745796

## Contact

Ahmed H. Mohamed, [ahmed.mohamed@napier.ac.uk]
