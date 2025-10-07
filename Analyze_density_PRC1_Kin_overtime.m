function [time, MT_length_um, endzone_length_um, Density_full_PRC1, Density_full_Kin] = Analyze_density_PRC1_Kin_overtime(folderPath)
% Analyze_density_PRC1_Kin_overtime calcultaes PRC1 and Kinesin density vs
% time
%   INPUT:
%       folderPath - path to the folder containing kymographs of binarized MT, PRC1, and Kinesin 
%   OUTPUT:
%       time, MT_length_um, endzone_length_um, Density_Int_full_PRC1, Density_Int_full_Kin

%% Parameters
Pixel_size = 0.159;
total_time = 1330.2;
Number_frames = 400;
time_interval = total_time / Number_frames;
order = 4; framelen = 17;

%% Load Kymograph Images
F1 = fullfile(folderPath, dir(fullfile(folderPath, '*_Binary_inverted.tif')).name);
F2 = fullfile(folderPath, dir(fullfile(folderPath, '*_PRC1.tif')).name);
F3 = fullfile(folderPath, dir(fullfile(folderPath, '*_Kin.tif')).name);

MTImage   = imread(F1, 1);
PRC1Image = imread(F2, 1);
KinImage  = imread(F3, 1);

%% Detect Filament Boundaries
BW1 = edge(MTImage, 'log');
B = bwboundaries(BW1);       

if numel(B) > 2
    minsize = min(cellfun('size', B, 1));
    B(cellfun(@(x) size(x,1) < minsize + 1, B)) = [];
end

first  = unique(sortrows(B{1}), 'rows');
second = unique(sortrows(B{2}), 'rows');
first1  = first(:,2);
second1 = second(:,2);

%% Extract Intensity Profiles
[raw_time, ~] = size(PRC1Image);
counter = 0;
a = max(second(:,1));

PRC1_Int_all = {};
Kin_Int_all = {};

for t = 1:a
    num1 = find(first(:,1) == t);
    num2 = find(second(:,1) == t);

    if ~isempty(num1) && ~isempty(num2)
        x_start = first1(num1(1));
        x_end   = second1(num2(1));
        i = counter + 1;

        PRC1_Int_all{i} = double(PRC1Image(t, x_start:x_end))';
        Kin_Int_all{i}  = double(KinImage(t, x_start:x_end))';

        counter = counter + 1;
    end
end

%% Calculate Endzone Characteristics
% If the endzone formes over time, the detected peaks at the first few frames
% are not necessarly the endzone. To calculate the exact first frame that endzone
% appears, extra steps are required. The location of endzone at the
% end frames and the location of peak at initial frames could be compared
% to calculate the exact frame number that endzone establishs. Obviously, the endzone
% quantifications is valid from that frame and after. 

eff_time = raw_time - 2;
C_all = cell(1, eff_time);
Max_peak = NaN(eff_time,1);
halfMax = NaN(eff_time,1);
peak_loc = NaN(eff_time,1);
peak_widths = NaN(eff_time,1);
endzone_length_um = NaN(eff_time,1);

for tt = 1:eff_time
    if tt > length(PRC1_Int_all), continue; end

    C_all{tt} = sgolayfilt(PRC1_Int_all{tt}, order, framelen);
    [psor, lsor, widths, ~] = findpeaks(C_all{tt}, 'SortStr', 'descend');

    if ~isempty(psor)
        Max_peak(tt)      = psor(1);
        halfMax(tt)       = psor(1) / 2;
        peak_loc(tt)      = lsor(1);
        peak_widths(tt)   = widths(1);
        endzone_length_um(tt) = widths(1) * Pixel_size;
    end
end

%% Calculate Signals for PRC1 and Kinesin
time = (0:eff_time-1)' * time_interval;
Max_x = NaN(eff_time,1);
MT_length_um = NaN(eff_time,1);
Sum_Int_full_PRC1 = NaN(eff_time,1);
Density_full_PRC1 = NaN(eff_time,1);
Sum_Int_full_Kin = NaN(eff_time,1);
Density_full_Kin = NaN(eff_time,1);

for pp = 1:eff_time
    if pp > length(C_all) || isempty(C_all{pp}), continue; end

    y = C_all{pp};
    z = Kin_Int_all{pp};

    Max_x(pp) = numel(y);
    MT_length_um(pp) = Max_x(pp) * Pixel_size;

    half_max = halfMax(pp);
    if y(end) <= half_max
        RightIdx = find(y(peak_loc(pp):end) <= half_max, 1, 'first');
        RightIdx = peak_loc(pp) + RightIdx - 1;
    else
        RightIdx = Max_x(pp);
    end

    Sum_Int_full_PRC1(pp) = sum(y);
    Density_full_PRC1(pp) = Sum_Int_full_PRC1(pp) / MT_length_um(pp);

    Sum_Int_full_Kin(pp) = sum(z);
    Density_full_Kin(pp) = Sum_Int_full_Kin(pp) / MT_length_um(pp);
end

end
