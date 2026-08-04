%cruise_folder = '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/data/GLODAP';
%datafile_name = 'GLODAPv2.2022_Merged_Master_File';
%expocode_file_name = 'EXPOCODES.txt';

%glodap2_csv2mat(cruise_folder,datafile_name,expocode_file_name)

%GS_folder = '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/data/GO-SHIP';
%GS_name = 'allgoshipn2o';

%goship_csv2mat(GS_folder,GS_name)

%xoverpath = '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/2nd_QC_tool/goshipxovers';

%expocode = '33RO20130803';


%cruise_folder = sprintf('%s%s%s', xoverpath, filesep, expocode);
%GSreadreformatted(cruise_folder)
%GSexcread(cruise_folder)

xoverpath = '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/2nd_QC_tool/goshipxovers';
crossovers = readtable('goshipxovers/crossovers.csv');
s = size(crossovers);
for i=1:s(1)
    expocode = crossovers.EXPOCODE{i};
    cruise_folder = sprintf('%s%s%s', xoverpath, filesep, expocode);
    if strcmp(crossovers.source{i}, 'cchdo') == 0
        GSreadreformatted(cruise_folder)
    else
        GSexcread(cruise_folder)
    end
end