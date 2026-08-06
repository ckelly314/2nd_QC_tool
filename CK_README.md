# before running code, needed to:
1) download and install m_map for MATLAB: https://www-old.eoas.ubc.ca/~rich/mapug.html#p1
	- no need to also install high-res. coastlines or topography
2) download and install the MATLAB seawater toolbox (NOTE: NOT GSW, OLDER VERSION): https://www.cmar.csiro.au/datacentre/ext_docs/seawater.html
3) download GLODAP synthesis files: https://glodap.info/index.php/merged-and-adjusted-data-product-v2-2022/
	- EXPOCODES.txt
	- Merged Master File in both .csv and .mat formats
4) pre-process GLODAP reference data with glodap2_csv2mat to generate 'ReferencePositions_LookupTable.mat'
	- created short script to do this: CK_preprocessing.mat
5) you need the cruise hydrofiles to be in their original format

# setup for a new cruise: create .mat file
1. download the cruise hydrofile in its original format
2. set up the cruise_folder: goshipxovers/33RO20230413/ (replace with cruise expocode)
3. download the cruise hydrofile from CCHDO. Remove the headers such that the first row is the column names. Save as goshipxovers/33RO20230413/33RO20230413.csv
4. from the directory containing `GSreadreformatted.m`, run 
```matlab
cruise_folder = 'goshipxovers/33RO20230413';
GSreadreformatted(cruise_folder);
```

NOTE: `CKpreprocessing.m` is a legacy script that loops through crossovers when they were individually numbered.

# to run against full GLODAP dataset: run_2QC_toolbox_without_GUI
1. add paths to m_map, seawater, and 2nd_QC_tool paths
```matlab
addpath '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/m_map'; warning off
addpath '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/seawater_ver3_3.1'; warning off
addpath '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/2nd_QC_tool'; warning off
```
2. update path to GLODAP dataset
```matlab
ref_path='/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/data/GLODAP';
```
3. update path to cruise data
```matlab
data_folder='/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/2nd_QC_tool/goshipxovers/33RO20230413';
```
4. to use my plug-in, update the params of interest to:
```matlab
param={'SALNTY', 'OXYGEN', 'THETA', 'NITRAT', 'CTDSAL', 'CTDOXY', 'TCARBN'};
```
5. from the directory containing `run_2QC_toolbox_without_GUI.m`, run `run_2QC_toolbox_without_GUI.m`

# to run against N2O dataset: GSrun_2QC_toolbox_without_GUI.m
1. add paths to m_map, seawater, and 2nd_QC_tool paths
2. update path to GLODAP dataset
3. update path to cruise data
4. update param of interest

NEED TO MAKE SURE YOU'RE RUNNING FROM WITHIN "2nd_QC_tool" folder!