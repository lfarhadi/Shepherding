function [Density_PRC1_endzone, Density_Kin_endzone, mean_endzone_length_um] = Analyze_endzone_density_steadystate(folderPath)
% Analyze_endzone_density_steadystate extracts and analyzes PRC1 and
% Kinesin signal in MT endzones.
%   INPUT:
%     folderPath - path to the folder containing kymographs with a few
%     frames of binarized MT, PRC1 and kinesin images.
%   OUTPUT:
%     Density_PRC1_endzone - Endzone density of PRC1
%     Density_Kin_endzone  - Endzone density of Kinesin
%     mean_endzone_length_um   - Mean endzone length (µm)

%% Parameters
Pixel_size = 0.159;
order = 4;
framelen = 29;

%% Load Kymograph Images
F1 = fullfile(folderPath, dir(fullfile(folderPath,'*_Binary_inverted.tif')).name);
F2 = fullfile(folderPath, dir(fullfile(folderPath,'*_PRC1.tif')).name);
F3 = fullfile(folderPath, dir(fullfile(folderPath,'*_Kin.tif')).name);

MTImage   = imread(F1,1);
PRC1Image = imread(F2,1);
KinImage  = imread(F3,1);

%% Detect Filament Boundaries
BW1 = edge(MTImage,'log');
B = bwboundaries(BW1);

if numel(B) > 2
    minsize = min(cellfun(@(x) size(x,1), B));
    B(cellfun(@(x) size(x,1) < minsize+1, B)) = [];
end

first  = sortrows(unique(B{1}, 'rows'));
second = sortrows(unique(B{2}, 'rows'));
first1  = first(:,2);
second1 = second(:,2);

%% Extract intensity profiles
a = max(second(:,1));
counter = 0;

for t = 1:a
    num1 = find(first(:,1)==t);
    num2 = find(second(:,1)==t);

    if ~isempty(num1) && ~isempty(num2)
        x_start = first1(num1(1));
        x_end   = second1(num2(1));
        i = counter + 1;

        PRC1_Int_all{i} = double(PRC1Image(t, x_start:x_end))';
        Kin_Int_all{i}  = double(KinImage(t, x_start:x_end))';
        %counter = i;
        counter = counter + 1;
    end
end

%% Calculate Endzone Charachteristics
for nn = 1:counter
    c{nn} = sgolayfilt(PRC1_Int_all{nn}, order, framelen);
    [psor{nn}, lsor{nn}, widths{nn}, ~] = findpeaks(c{nn}, 'SortStr', 'descend');
    endzone_length(nn,1) = widths{nn}(1);
    MaxPeak_x(nn,1) = lsor{nn}(1);
    MaxPeak_y(nn,1) = psor{nn}(1);
end

%% Calculated Values
mean_endzone_length = mean(endzone_length);
mean_endzone_length_um = mean_endzone_length * Pixel_size;
MaxPeak_x_mean_round = round(mean(MaxPeak_x));
halfMax = mean(MaxPeak_y) / 2;
MT_length_um = (second1(end) - first1(end)) * Pixel_size;

%% Stack all frame signals
lengths = cellfun(@(x) size(x,1), PRC1_Int_all);
common_length = mode(lengths);
valid_indices = find(lengths == common_length);

%fprintf('Valid frames with consistent size (%d rows):\n', common_length);
%disp(valid_indices);

for idx = 1:length(valid_indices)
    ee = valid_indices(idx);
    
    PRC1_Int_main(:,idx) = PRC1_Int_all{ee};  
    Kin_Int_main(:,idx) = Kin_Int_all{ee};  
end

%% Average across frames
Max_x = size(PRC1_Int_main, 1);
Mean_all_frames_Int_PRC1 = mean(PRC1_Int_main, 2);
Mean_all_frames_Int_Kin  = mean(Kin_Int_main, 2);

%% Identify endzone boundaries 
y = Mean_all_frames_Int_PRC1;
z = Mean_all_frames_Int_Kin;
mean_endzone_length_round = round(mean_endzone_length);

if y(end) <= halfMax
    RightIdx = find(y(MaxPeak_x_mean_round:end) <= halfMax, 1, 'first');
    RightIdx = round(MaxPeak_x_mean_round + RightIdx - 1);
else
    RightIdx = Max_x;
end

%% Calculate Signals for PRC1 and Kinesin in endzone
selected_PRC1 = y(RightIdx - mean_endzone_length_round : RightIdx);
selected_Kin  = z(RightIdx - mean_endzone_length_round : RightIdx);

Sum_Int_PRC1_endzone = sum(selected_PRC1);
Sum_Int_Kin_endzone  = sum(selected_Kin);

Density_PRC1_endzone = Sum_Int_PRC1_endzone / mean_endzone_length_um;
Density_Kin_endzone =  Sum_Int_Kin_endzone  / mean_endzone_length_um;

end
