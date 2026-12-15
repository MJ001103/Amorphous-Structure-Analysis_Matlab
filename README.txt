# Amorphous Structure Analysis MATLAB

MATLAB code for batch structural analysis of amorphous atomic models.

The code analyzes XYZ structures and outputs RDF, coordination number (CN), bond-angle distribution function (BADF), local atomic environments, and tetrahedral order parameters.

## Requirements

- MATLAB R2019a or later
- No additional toolbox required

## Files

Keep the following files in the same folder:

```text
RUN_RDF_CN_BADF_batch_v37.m
RDF_CN_BADF_batch_v37.m
WRITE_Origin_blocks_v37.m
```

## How to Use

1. Prepare the atomic structures as `.xyz` files in one folder.
2. Place the three MATLAB files listed above in the same directory.
3. Open MATLAB and run:

```matlab
RUN_RDF_CN_BADF_batch_v37
```

4. Select the folder containing the `.xyz` files.
5. Enter the simulation cell dimensions `[a b c]` in Å when prompted.
6. Review and confirm the RDF-based cutoff distances.
7. The analysis is performed automatically.

## Output

Results are saved in:

```text
RDF_CN_BADF_results_v37/
```

Main outputs include:

```text
01_CN_Origin.csv
02_BADF_Origin.csv
03_Environment_Origin.csv
04_Structure_Trends_Origin.csv
05_BADF_Environment_Origin.csv
06_Tetrahedral_q_Origin.csv
RDF_COMMON_all_XYZ.csv
Cutoffs_COMMON.csv
ANALYSIS_ALL_IN_ONE.txt
```

The CSV files are formatted for convenient plotting in Origin, while `ANALYSIS_ALL_IN_ONE.txt` contains the detailed structural-analysis results.

## Notes

- The current version assumes three-dimensional orthorhombic periodic boundary conditions.
- Coordinates and cell dimensions should be provided in Å.
- Bonding is determined using the RDF-derived cutoff distances.