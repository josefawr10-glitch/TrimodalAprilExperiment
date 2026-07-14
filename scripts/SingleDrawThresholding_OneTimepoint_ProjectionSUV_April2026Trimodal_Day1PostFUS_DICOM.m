%% Script for ROI Thresholding PET Images
% Modified by Dylan Borek 1/30/26

%% Load MRI and PET images

clear all;
clc;
close all;

% Colormap
pmod_cold = [0 0 0.5; 0 0 1; 0 1 1; 1 1 0; 1 0 0];
pet_cmap = interp1(linspace(0,1,size(pmod_cold,1)), pmod_cold, linspace(0,1,256));

% Required Inputs: PET .dcm files, MRI .dcm files

%cd('C:\Users\qkh9uu\OneDrive - University of Virginia\Zehra Demir\Experiments\BBBO_Trimodal_CT2A\2026.03.24_IgG vs DOTA_BBBO_Trimodal_CT2A_IC_M1-M20_BD, Autorad')
cd('C:\Users\zjr9bx\OneDrive - University of Virginia\Lab Projects\Trimodal Project\2026.03.24_IgG vs DOTA_BBBO_Trimodal_CT2A_IC_M1-M20_BD, Autorad')
addpath(genpath(pwd))

% load MRI (make sure folders are in your matlab path)
% Note: for April trimodal experiment, use files in 'New Export' folder
%[dicomFile,path] = uigetfile('*.*','Select DICOM','C:\Users\qkh9uu\OneDrive - University of Virginia\Zehra Demir\Experiments\BBBO_Trimodal_CT2A\2026.03.24_IgG vs DOTA_BBBO_Trimodal_CT2A_IC_M1-M20_BD, Autorad');
[dicomFile,path] = uigetfile('*.*','Select DICOM','C:\Users\zjr9bx\OneDrive - University of Virginia\Lab Projects\Trimodal Project\2026.03.24_IgG vs DOTA_BBBO_Trimodal_CT2A_IC_M1-M20_BD, Autorad\MRI Day 1 Post-FUS\New Export Renamed Day 1');

cd(path)
dicomImage = dicomread(dicomFile);
ImageInfo = medicalVolume(dicomFile);
ImageName = dicomFile;
xresolution = ImageInfo.VoxelSpacing(1);
yresolution = ImageInfo.VoxelSpacing(2);
sliceThickness = ImageInfo.VoxelSpacing(3);

% info = dicominfo(fullfile(path, dicomFile));
mri  = squeeze(dicomread(fullfile(path, dicomFile)));

% PET image (choose DICOM file exported from PMOD)
%[pet_dicomFile, pet_path] = uigetfile('*.*','Select PET Time 1','C:\Users\qkh9uu\OneDrive - University of Virginia\Zehra Demir\Experiments\BBBO_Trimodal_CT2A\2026.03.24_IgG vs DOTA_BBBO_Trimodal_CT2A_IC_M1-M20_BD, Autorad');
[pet_dicomFile, pet_path] = uigetfile('*.*','Select PET Time 1','C:\Users\zjr9bx\OneDrive - University of Virginia\Lab Projects\Trimodal Project\2026.03.24_IgG vs DOTA_BBBO_Trimodal_CT2A_IC_M1-M20_BD, Autorad\PET Data\Day 1 Post FUS\2026.04.03_CoRegistered');

pet_dicom_fullpath = fullfile(pet_path, pet_dicomFile);

% Read DICOM header + volume (mirrors the MRI import above)
petInfo = dicominfo(pet_dicom_fullpath);
petVol  = medicalVolume(pet_dicom_fullpath);

% Raw stored pixel values -> physical (%ID/cc) units using DICOM rescale tags.
%
% PMOD exports this as an Enhanced PET Image Storage object (one file,
% multiple frames). Unlike classic single-frame PET DICOMs, Enhanced PET
% objects do NOT carry top-level RescaleSlope/RescaleIntercept tags --
% those only exist PER FRAME, nested inside
% PerFrameFunctionalGroupsSequence.Item_N.PixelValueTransformationSequence.
% The previous isfield(petInfo,'RescaleSlope') check therefore always
% failed and silently fell back to slope=1/offset=0, which is why `img`
% held raw signed 16-bit stored values (roughly -2000) instead of
% %ID/cc (roughly 0.001-0.5). Each frame also has a slightly different
% slope/intercept (decay correction advances frame-to-frame), so the
% rescale has to be applied per slice, not with a single scalar.
nFrames = numel(fieldnames(petInfo.PerFrameFunctionalGroupsSequence));

if nFrames ~= size(petVol.Voxels, 3)
    error(['PerFrameFunctionalGroupsSequence has %d frames but petVol.Voxels ' ...
           'has %d slices -- frame order may not match slice order. Re-check ' ...
           'before trusting the rescaled values below.'], ...
          nFrames, size(petVol.Voxels, 3));
end

rescale_slope  = zeros(nFrames, 1);
rescale_offset = zeros(nFrames, 1);

for f = 1:nFrames
    frameInfo = petInfo.PerFrameFunctionalGroupsSequence.(sprintf('Item_%d', f));
    pvt = frameInfo.PixelValueTransformationSequence.Item_1;
    rescale_slope(f)  = pvt.RescaleSlope;
    rescale_offset(f) = pvt.RescaleIntercept;
end

% Pull the units PMOD actually wrote (e.g. '%{ID}/cm3') instead of assuming SUV
try
    pet_units = petInfo.PerFrameFunctionalGroupsSequence.Item_1 ...
        .RealWorldValueMappingSequence.Item_1.LUTLabel;
catch
    pet_units = '%ID/cc';
end

img = double(petVol.Voxels);
for f = 1:nFrames
    img(:,:,f) = img(:,:,f) * rescale_slope(f) + rescale_offset(f);
end

% NOTE ON ORIENTATION:
% The old .img path did img = permute(reshape(raw,[nx ny nz]), [2 1 3])
% to convert PMOD's on-disk (x,y,z) order into MATLAB's (row,col,slice).
% medicalVolume/dicomread typically already return the volume in
% (row,col,slice) anatomical order, so that permute is likely NOT needed
% here. Compare a slice of `img` against your prior .img-based output
% (or the PMOD display) after first running this — if it looks
% transposed or mirrored relative to what you expect, uncomment/adjust
% the line below to match:
img = permute(img, [2 1 3]);


% MRI slice browser for range selection

% Load MRI volume (already done earlier)
mv = medicalVolume(dicomFile);
mri = double(mv.Voxels);

% Rotate & flip to match PET orientation
for k = 1:size(mri,3)
    mri(:,:,k) = rot90(mri(:,:,k), -1);
end
mri = flip(mri,2);

nz_mri = size(mri,3);

% Intensity scaling
pLow  = prctile(mri(:), 2);
pHigh = prctile(mri(:), 98);

mri_min = pLow;
mri_max = pHigh;

%mri_min  = min(mri(:)); mri_max  = max(mri(:));
pet_min = min(img(:)); pet_max = 1.5; %max(img(:)); % adjust color

% Initial slice
slice = round(nz_mri/2);

figIntro = figure('Name','MRI Slice Browser – Select Tumor Range');

ax = axes(figIntro);
hImg = imagesc(mri(:,:,slice), [mri_min mri_max]);
axis image off;
colormap(gray);

title(sprintf('Slice %d / %d', slice, nz_mri));

% Button to confirm slice range
btn = uicontrol( ...
    'Style','pushbutton', ...
    'String','Select Slice Range', ...
    'Units','normalized', ...
    'Position',[0.35 0.02 0.3 0.05], ...
    'FontSize',11, ...
    'Callback',@selectRangeCallback);

% Store handles
handlesIntro.slice = slice;
handlesIntro.nz    = nz_mri;
handlesIntro.mri   = mri;
handlesIntro.hImg  = hImg;
handlesIntro.ax    = ax;
guidata(figIntro, handlesIntro);

% Enable scrolling & keys
set(figIntro,'WindowScrollWheelFcn',@scrollSliceIntro);
set(figIntro,'KeyPressFcn',@keySliceIntro);

uiwait(figIntro);  % pause execution until range is selected
handlesIntro = guidata(figIntro);
sliceRange = handlesIntro.sliceRange;
close(figIntro);

% Select background and calculate thresholded tumor volume in selected slice range

thresholdFactor_MRI = 1.25; % can play around with this
thresholdFactor_PET = 2;

disp('draw MRI ROIs:');
% run mri ROI drawing
[allMasks_MRI, bgMasksMRI, largeMasks, avgMRI_3D, stdMRI_3D, maxMRI_3D, sumMRI_3D, bgAvgMRI, bgStdMRI, bgMaxMRI, thresholdedVolumeMRI] = roiCreate(mri, sliceRange, thresholdFactor_MRI, xresolution, yresolution, gray, sliceThickness,mri_min,mri_max);

disp('draw t1 ROIs:');
% run PET ROI drawing
[allMasks, bgMasks, avgID_3D, stdID_3D, maxID_3D, sumID_3D, bgAvg, bgStd, bgMax, thresholdedVolume] = roiAuto(img, sliceRange, xresolution, yresolution, sliceThickness, bgMasksMRI,allMasks_MRI);

%%  Compute full ROI statistics tables
resultsTableMRI = table( ...
    sliceRange(1),... % first slice
    sliceRange(end),... % end slice
    thresholdFactor_MRI, ... % Threshold factor
    bgAvgMRI, ...           % Background average
    bgStdMRI, ...           % Background std
    thresholdedVolumeMRI, ... % Thresholded volume
    avgMRI_3D, ...          % Tumor side average
    stdMRI_3D, ...          % Tumor side std
    sumMRI_3D, ...          % Tumor side sum
    maxMRI_3D, ...          % Tumor side max
    'VariableNames', { ...
        'First Slice',...
        'End Slice',...
        'Threshold Factor', ...
        'Background Avg', ...
        'Background St. Dev.', ...
        'Thresholded_Volume_mm3', ...
        'Avg', ...
        'St. Dev.', ...
        'Sum',...
        'Maximum' ...
    } ...
);

resultsTableT1 = table( ...
    sliceRange(1),... % first slice
    sliceRange(end),... % end slice...
    thresholdFactor_PET, ...                % Threshold factor
    bgAvg, ...              % Background average
    bgStd, ...              % Background std
    thresholdedVolume, ...  % Thresholded volume
    avgID_3D, ...           % Tumor side average
    stdID_3D, ...           % Tumor side std
    sumID_3D,...           % Tumor side sum
    maxID_3D, ...           % Tumor side max
    'VariableNames', { ...
        'First Slice',...
        'End Slice',......
        'Threshold Factor', ...
        'Background Avg', ...
        'Background St. Dev.', ...
        'Thresholded_Volume_mm3', ...
        'Avg', ...
        'St. Dev.', ...
        'Sum', ...
        'Maximum' ...
    } ...
);


% Create source labels
resultsTableMRI.Image = "MRI";
resultsTableT1.Image  = "PET";
% resultsTableT2.Image  = "PET_T2";

% Move Source column to the first column
resultsTableMRI = movevars(resultsTableMRI,'Image','Before',1);
resultsTableT1  = movevars(resultsTableT1,'Image','Before',1);
% resultsTableT2  = movevars(resultsTableT2,'Image','Before',1);

% Combine into one table
resultsTableAll = [resultsTableMRI; resultsTableT1]


% PET load and plot MRI and PET side by side

close all;

%  Start conditions
pet = img;
slice = sliceRange(1); % round(nz/2); % pick slice
alpha_pet = 0.5; % 0 = PET, 1 = mri

%  Figure setup
fig = figure('Name','PET + MRI + Overlay Viewer');

t = tiledlayout(fig,1,3,'Padding','compact','TileSpacing','compact');
t.Position = [0.05 0.12 0.9 0.85];

ax1 = nexttile(1);
hmri = imagesc(mri(:,:,slice), [mri_min mri_max]);
axis image off; colormap(ax1, gray);
title('MRI');

ax2 = nexttile(2);
hPET = imagesc(pet(:,:,slice), [pet_min pet_max]);
axis image off; colormap(ax2, pet_cmap);
cb = colorbar; ylabel(cb, pet_units);
title('PET');

% ax4 = nexttile(3);
% ht2 = imagesc(t2(:,:,slice), [pet_min pet_max]);
% axis image off; colormap(ax4, pet_cmap);
% cb = colorbar; ylabel(cb, pet_units);
% title('PET T2');

% % Tile 4 SKIP
% axSkip = nexttile(4);
% axis off
%
% ax3 = nexttile(5);
% axis image off;
%
% ax5 = nexttile(6);
% axis image off;

% Normalize MRI once
mri_norm = (mri(:,:,slice)-mri_min)/(mri_max-mri_min);
mri_norm = min(max(mri_norm,0),1);
mri_rgb = repmat(mri_norm,[1 1 3]);

% T1 overlay
pet_norm = (pet(:,:,slice)-pet_min)/(pet_max-pet_min);
pet_norm = min(max(pet_norm,0),1);
pet_rgb = ind2rgb(im2uint8(pet_norm), pet_cmap);

ax3 = nexttile(3);
blendT1 = alpha_pet*mri_rgb + (1-alpha_pet)*pet_rgb;
hOverlayT1 = imshow(blendT1,'Parent',ax3);
title(ax3, 'Overlay');

% % T2 overlay
% pet_norm2 = (t2(:,:,slice)-pet_min)/(pet_max-pet_min);
% pet_norm2 = min(max(pet_norm2,0),1);
% pet_rgb2 = ind2rgb(im2uint8(pet_norm2), pet_cmap);
%
% blendT2 = alpha_pet*mri_rgb + (1-alpha_pet)*pet_rgb2;
% hOverlayT2 = imshow(blendT2,'Parent',ax5);
% title(ax5,'Overlay T2');

nz = nz_mri;

sgtitle(sprintf('Slice %d / %d', slice, nz));


% Callback functions


%  Transparency slider
slider = uicontrol('Style','slider', 'Min',0, 'Max',1, 'Value',alpha_pet,...
    'Units','normalized', 'Position',[0.32 0.02 0.3 0.03]);
uicontrol('Style','text', 'Units','normalized', 'Position',[0.32 0.055 0.3 0.03],...
    'String','PET Transparency');

%  Store handles
handles.slice = slice;
handles.nz = nz;

handles.mri = mri;
handles.pet = pet;
%handles.t2 = t2;

handles.hmri = hmri;
handles.hPET = hPET;
%handles.ht2 = ht2;

handles.hOverlayT1 = hOverlayT1;
%handles.hOverlayT2 = hOverlayT2;

handles.petcmap = pet_cmap;
handles.alphaPet = alpha_pet;

handles.mri_min = mri_min;
handles.mri_max = mri_max;
handles.pet_min = pet_min;
handles.pet_max = pet_max;

handles.fig = fig;

handles.ax1 = ax1;
handles.ax2 = ax2;
handles.ax3 = ax3;
% handles.ax4 = ax4;
% handles.ax5 = ax5;

handles.allMasks = allMasks;
handles.mriMasks = allMasks_MRI;
%handles.t2Masks = t2Masks;
handles.bgMasks = bgMasksMRI;

guidata(fig, handles);

updatePanels(handles);

pause(1);
% save slices
% saveSlicesAsImages(handles, sliceRange);


%  Interactions
set(fig,'WindowScrollWheelFcn',@(src,event) scrollSlice(src,event));
set(fig,'KeyPressFcn',@(src,event) keySlice(src,event));
set(slider,'Callback',@(src,event) updateOverlay(src,event));


function scrollSlice(~,event)
    handles = guidata(gcf);
    if event.VerticalScrollCount > 0
        handles.slice = min(handles.nz, handles.slice + 1);
    else
        handles.slice = max(1, handles.slice - 1);
    end
    updatePanels(handles);
    guidata(gcf, handles);
end

function keySlice(~,event)
    handles = guidata(gcf);
    switch event.Key
        case {'uparrow','rightarrow'}
            handles.slice = min(handles.nz, handles.slice + 1);
        case {'downarrow','leftarrow'}
            handles.slice = max(1, handles.slice - 1);
        otherwise
            return
    end
    updatePanels(handles);
    guidata(gcf, handles);
end

function updateOverlay(src,~)
    handles = guidata(gcf);
    handles.alphaPet = src.Value;
    slice = handles.slice;

    % MRI norm
    mri_norm = (handles.mri(:,:,slice)-handles.mri_min)/(handles.mri_max-handles.mri_min);
    mri_norm = min(max(mri_norm,0),1);
    mri_rgb = repmat(mri_norm,[1 1 3]);

    %  T1
    pet_norm = (handles.pet(:,:,slice)-handles.pet_min)/(handles.pet_max-handles.pet_min);
    pet_norm = min(max(pet_norm,0),1);
    pet_rgb = ind2rgb(im2uint8(pet_norm), handles.petcmap);
    blendT1 = handles.alphaPet*mri_rgb + (1-handles.alphaPet)*pet_rgb;
    set(handles.hOverlayT1,'CData',blendT1);

    %  T2
    % pet_norm2 = (handles.t2(:,:,slice)-handles.pet_min)/(handles.pet_max-handles.pet_min);
    % pet_norm2 = min(max(pet_norm2,0),1);
    % pet_rgb2 = ind2rgb(im2uint8(pet_norm2), handles.petcmap);
    % blendT2 = handles.alphaPet*mri_rgb + (1-handles.alphaPet)*pet_rgb2;
    % set(handles.hOverlayT2,'CData',blendT2);

    guidata(gcf,handles);



end


function updatePanels(handles)
    slice = handles.slice;

    % 1. Update Images
    set(handles.hmri, 'CData', handles.mri(:,:,slice));
    set(handles.hPET, 'CData', handles.pet(:,:,slice));
     % set(handles.ht2, 'CData', handles.t2(:,:,slice));


    % 2. Update Overlay
    % MRI norm
    mri_norm = (handles.mri(:,:,slice)-handles.mri_min)/(handles.mri_max-handles.mri_min);
    mri_norm = min(max(mri_norm,0),1);
    mri_rgb = repmat(mri_norm,[1 1 3]);

    % T1
    pet_norm = (handles.pet(:,:,slice)-handles.pet_min)/(handles.pet_max-handles.pet_min);
    pet_norm = min(max(pet_norm,0),1);
    pet_rgb = ind2rgb(im2uint8(pet_norm), handles.petcmap);
    blendT1 = handles.alphaPet*mri_rgb + (1-handles.alphaPet)*pet_rgb;
    set(handles.hOverlayT1,'CData',blendT1);

    % T2
    % pet_norm2 = (handles.t2(:,:,slice)-handles.pet_min)/(handles.pet_max-handles.pet_min);
    % pet_norm2 = min(max(pet_norm2,0),1);
    % pet_rgb2 = ind2rgb(im2uint8(pet_norm2), handles.petcmap);
    % blendT2 = handles.alphaPet*mri_rgb + (1-handles.alphaPet)*pet_rgb2;
    % set(handles.hOverlayT2,'CData',blendT2);


    % 3. ROI DISPLAY
    delete(findobj(handles.fig, 'Tag', 'roiBoundary'));


    % Draw on the MRI axis
    % MRI tumor ROI
    hold(handles.ax1,'on')
    hB1 = visboundaries(handles.ax1, handles.mriMasks(:,:,slice), 'Color','r','LineWidth',0.5);
    set(hB1,'Tag','roiBoundary')

    % MRI background circle
    %hBG1 = visboundaries(handles.ax1, handles.bgMasks(:,:,slice), 'Color','g','LineWidth',1);
    %set(hBG1,'Tag','roiBoundary')
    %
    % % PET T1 tumor
    hold(handles.ax2,'on')
    hB2 = visboundaries(handles.ax2, handles.allMasks(:,:,slice), 'Color','w','LineWidth',0.5);
    set(hB2,'Tag','roiBoundary')

    % PET T1 background
    %hBG2 = visboundaries(handles.ax2, handles.bgMasks(:,:,slice), 'Color','g','LineWidth',1);
    %set(hBG2,'Tag','roiBoundary')

    % PET T2 tumor
    % hold(handles.ax4,'on')
    % hB4 = visboundaries(handles.ax4, handles.t2Masks(:,:,slice), 'Color','y','LineWidth',1);
    % set(hB4,'Tag','roiBoundary')

    % PET T2 background
    %hBG4 = visboundaries(handles.ax4, handles.bgMasks(:,:,slice), 'Color','g','LineWidth',1);
    %set(hBG4,'Tag','roiBoundary')

    % Overlay T1
    hold(handles.ax3,'on')
    % hB3 = visboundaries(handles.ax3, handles.mriMasks(:,:,slice),'Color','r','LineWidth',1);
    % set(hB3,'Tag','roiBoundary')

    % hB3a = visboundaries(handles.ax3, handles.allMasks(:,:,slice),'Color','w','LineWidth',0.25);
    % set(hB3a,'Tag','roiBoundary')

    %hBG3 = visboundaries(handles.ax3, handles.bgMasks(:,:,slice),'Color','g','LineWidth',1);
    %set(hBG3,'Tag','roiBoundary')

    % Overlay T2
    % hold(handles.ax5,'on')
    % hB5 = visboundaries(handles.ax5, handles.mriMasks(:,:,slice),'Color','r','LineWidth',1);
    % set(hB5,'Tag','roiBoundary')
    %
    % hB5a = visboundaries(handles.ax5, handles.t2Masks(:,:,slice),'Color','y','LineWidth',1);
    % set(hB5a,'Tag','roiBoundary')

    %hBG5 = visboundaries(handles.ax5, handles.bgMasks(:,:,slice),'Color','g','LineWidth',1);
    %set(hBG5,'Tag','roiBoundary')


    sgtitle(sprintf('Slice %d / %d', slice, handles.nz));
end


function scrollSliceIntro(~,event)
    handles = guidata(gcf);
    if event.VerticalScrollCount > 0
        handles.slice = min(handles.nz, handles.slice + 1);
    else
        handles.slice = max(1, handles.slice - 1);
    end
    updateIntro(handles);
    guidata(gcf, handles);
end

function keySliceIntro(~,event)
    handles = guidata(gcf);
    switch event.Key
        case {'uparrow','rightarrow'}
            handles.slice = min(handles.nz, handles.slice + 1);
        case {'downarrow','leftarrow'}
            handles.slice = max(1, handles.slice - 1);
        otherwise
            return
    end
    updateIntro(handles);
    guidata(gcf, handles);
end

function updateIntro(handles)
    set(handles.hImg,'CData',handles.mri(:,:,handles.slice));
    title(handles.ax, sprintf('Slice %d / %d', handles.slice, handles.nz));
end

function selectRangeCallback(~,~)
    handles = guidata(gcf);

    prompt = {'Enter slice range with tumor (e.g., 25:40)'};
    dlgTitle = 'Select Slice Range';
    dims = [1 50];
    defInput = {'1:10'};
    answer = inputdlg(prompt, dlgTitle, dims, defInput);

    if isempty(answer)
        return
    end

    handles.sliceRange = eval(answer{1});
    guidata(gcf, handles);

    uiresume(gcf);   % release uiwait
    % DO NOT close the figure here
end



function [resultsTable] = buildTable(thresholdFactor, bgAvg, bgStd, thresholdedVolume, avgID_3D, stdID_3D, maxID_3D)

    resultsTable = table( ...
            double(thresholdFactor), ...
            double(bgAvg), ...
            double(bgStd), ...
            double(thresholdedVolume), ...
            double(avgID_3D), ...
            double(stdID_3D), ...
            double(maxID_3D), ...
            'VariableNames', { ...
                'Threshold_Factor', ...
                'Background_Avg', ...
                'Background_Std', ...
                'Thresholded_Volume_mm3', ...
                'Tumor_Side _Avg', ...
                'Tumor_Side_Std', ...
                'Tumor_Side_Max', ...
            } ...
    );

end

function saveSlicesAsImages(handles, sliceRange)

    % Ask user where to save
    saveDir = uigetdir(pwd, 'Select Folder to Save Slice Images');
    if saveDir == 0
        disp('User cancelled save.');
        return;
    end

    figHandle = handles.fig;   % <-- change if your figure handle name is different

    originalSlice = handles.slice;   % store current slice

    for idx = 1:length(sliceRange)

        slice = sliceRange(idx);

        % Update viewer slice
        handles.slice = slice;

        % Call your refresh / update display function
        updatePanels(handles);
        guidata(figHandle, handles);

        drawnow;   % force graphics update

        % Build filename
        filename = fullfile(saveDir, sprintf('Slice_%03d.png', slice));

        % Save figure
        exportgraphics(figHandle, filename, 'Resolution', 300);

        fprintf('Saved slice %d\n', slice);

    end

    % Restore original slice
    handles.slice = originalSlice;
    updatePanels(handles);
    guidata(figHandle, handles);

    disp('All slices saved.');

end

%% ROI selection function
function [allMasks_MRI, bgMasks, largeMasks, avgID_3D, stdID_3D,  maxID_3D, sumID_3D, bgAvg, bgStd, bgMax, thresholdedVolume] = roiCreate(img, sliceRange, thresholdFactor, xresolution, yresolution, pet_cmap, sliceThickness, img_min,img_max)

    % Preallocate outputs
    nSlices = length(sliceRange);

    avgIntensity = zeros(nSlices,1);
    numThresholdedPixels_1 = zeros(nSlices,1);
    ThresholdedArea_1 = zeros(nSlices,1);

    % Preallocate mask volumes (same XY size as image, full Z stack)
    allMasks_MRI = false(size(img));
    bgMasks  = false(size(img));
    largeMasks  = false(size(img));

    % PET loop
    figure('WindowState','maximized');

    for idx = 1:nSlices
        i = sliceRange(idx);

        % Display current slice
        imshow(img(:,:,i), [img_min img_max]);
        set(gcf,'WindowState','maximized')
        colormap(pet_cmap);
        title(['Slice ' num2str(i)]);

        % Ask user to draw a circle for background
        disp('Draw a circle over the background region...');
        h = drawcircle( ...
            'Center', [size(img,2)/2, size(img,1)/2], ...
            'Radius', 4, ...
            'Color', 'g');

        wait(h);

        % Create mask from circle
        mask = createMask(h);

        % Compute mean background intensity
        slice = img(:,:,i);
        backgroundMean = mean(slice(mask));
        disp(['Background mean intensity: ' num2str(backgroundMean)]);

        % User draws custom ROI
        disp('Now draw a custom region for thresholding and double-click to confirm.');
        hROI_1 = drawfreehand('Color', 'b');
        wait(hROI_1);

        roiMask_1 = createMask(hROI_1);

        % Threshold only inside ROI
        thresholdMask_1 = (slice > thresholdFactor * backgroundMean) & roiMask_1;

        % Overlay thresholded region
        hold on;
        visboundaries(thresholdMask_1, 'Color', 'r');
        hold off;

        % Store results (RETURNED VALUES)
        avgIntensity(idx) = backgroundMean;
        numThresholdedPixels_1(idx) = nnz(thresholdMask_1);
        ThresholdedArea_1(idx) = numThresholdedPixels_1(idx) * (xresolution * yresolution);

        % Store masks (RETURNED VOLUMES)
        allMasks_MRI(:,:,i) = thresholdMask_1;
        bgMasks(:,:,i) = mask;
        largeMasks(:,:,i) = roiMask_1;


        pause(1);
    end

    roiVoxels = img(allMasks_MRI);
    avgID_3D = mean(roiVoxels);
    stdID_3D = std(roiVoxels);
    maxID_3D = max(roiVoxels);
    sumID_3D = sum(roiVoxels);

    bgVoxels = img(bgMasks);
    bgAvg = mean(bgVoxels);
    bgStd = std(bgVoxels);
    bgMax = max(bgVoxels);

    voxelVolume_mm3 = xresolution * yresolution * sliceThickness; % mm^3
    thresholdedVolume = nnz(allMasks_MRI) * voxelVolume_mm3;

    close gcf;

end

%% ROI selection function - auto
function [allMasks, bgMasks, avgID_3D, stdID_3D,  maxID_3D, sumID_3D, bgAvg, bgStd, bgMax, thresholdedVolume] = roiAuto(img, sliceRange, xresolution, yresolution, sliceThickness, bgMasksMRI,allMasks_MRI)

    % Preallocate outputs
    nSlices = length(sliceRange);

    avgIntensity = zeros(nSlices,1);
    numThresholdedPixels_1 = zeros(nSlices,1);
    ThresholdedArea_1 = zeros(nSlices,1);

    % Preallocate mask volumes (same XY size as image, full Z stack)
    allMasks = false(size(img));
    bgMasks  = false(size(img));

    for idx = 1:nSlices
        i = sliceRange(idx);

        % Create mask from circle
        mask = bgMasksMRI(:,:,i);

        % Compute mean background intensity
        slice = img(:,:,i);
        backgroundMean = mean(slice(mask));
        disp(['Background mean intensity: ' num2str(backgroundMean)]);

        %roiMask_1 = allMasks_MRI(:,:,i);

        % Threshold only inside ROI
        %thresholdMask_1 = (slice > thresholdFactor * backgroundMean) & roiMask_1;
        thresholdMask_1 = allMasks_MRI(:,:,i);

        % Store results (RETURNED VALUES)
        avgIntensity(idx) = backgroundMean;
        numThresholdedPixels_1(idx) = nnz(thresholdMask_1);
        ThresholdedArea_1(idx) = numThresholdedPixels_1(idx) * (xresolution * yresolution);

        % Store masks (RETURNED VOLUMES)
        allMasks(:,:,i) = thresholdMask_1;
        bgMasks(:,:,i) = mask;

        pause(1);
    end

    roiVoxels = img(allMasks);
    avgID_3D = mean(roiVoxels);
    stdID_3D = std(roiVoxels);
    maxID_3D = max(roiVoxels);
    sumID_3D = sum(roiVoxels);

    bgVoxels = img(bgMasks);
    bgAvg = mean(bgVoxels);
    bgStd = std(bgVoxels);
    bgMax = max(bgVoxels);

    voxelVolume_mm3 = xresolution * yresolution * sliceThickness; % mm^3
    thresholdedVolume = nnz(allMasks) * voxelVolume_mm3;


end

function [ pctMRIinPET, pctPETinMRI] = percentMRIFilledByPET(mriMask, petMask)

% Validate sizes
if ~isequal(size(mriMask), size(petMask))
    error('Mask sizes must match');
end

% Ensure logical
mriMask = logical(mriMask);
petMask = logical(petMask);

mriVoxels = nnz(mriMask);
petVoxels = nnz(petMask);
overlapVoxels = nnz(mriMask & petMask);

if mriVoxels == 0
    pctMRIinPET = NaN;
else
    pctMRIinPET = 100 * overlapVoxels / mriVoxels;
end

if petVoxels == 0
    pctPETinMRI = NaN;
else
    pctPETinMRI = 100 * overlapVoxels / petVoxels;
end

end


function [dist1] = distMeasure(mri, mriMasks, pet, petMask, xresolution, yresolution, sliceThickness)

    clear props;
    clear props1;

    props = regionprops3(mriMasks, 'Centroid','Volume');
    [~, idx] = max(props.Volume);
    centroid = props.Centroid(idx, :);

    % Extract the coordinates
    if ~isempty(props)
        xm = centroid(1);
        ym = centroid(2);
        zm = centroid(3);
        fprintf(' Center of Mass MRI (x, y, z): (%.2f, %.2f, %.2f)%\n', xm, ym, zm);
    else
        disp('No weighted region found in the mask.');
    end

   props1 = regionprops3(petMask, 'Centroid','Volume');
   [~, idx1] = max(props1.Volume);
   centroid1 = props1.Centroid(idx1, :);

    if ~isempty(props1)
        xp = centroid1(1);
        yp = centroid1(2);
        zp = centroid1(3);
        fprintf(' Center of Mass PET (x, y, z): (%.2f, %.2f, %.2f)%\n', xp, yp, zp);
    else
        disp('No weighted region found in the mask.');
    end

    % distance calcs

    % Distances
    % dx = (xm - xp)  * xresolution;
    % dy = (ym - yp)  * yresolution;
    % dz = (zm - zp) * sliceThickness;
    % dist1 = sqrt(dx^2 + dy^2 +dz^2);
    % disp("distance:");
    % disp(dist1);

end

%% Compute similarity coefficients
% function [dice_time1, dice_time2] = dice_calculation(mriMasks, allMasks, t2Masks)
% dice_time1 = dice(mriMasks,allMasks)
% dice_time2 = dice(mriMasks,t2Masks)
% end
%
% function [jaccard_time1, jaccard_time2] = jaccard_calculation(mriMasks, allMasks, t2Masks)
% jaccard_time1 = jaccard(mriMasks,allMasks)
% jaccard_time2 = jaccard(mriMasks,t2Masks)
% end

%% Show different views of MRI
% figure
% colormap gray
%
% x = 110;
% imagesc(rot90(squeeze(mri(x,:,:))));
% axis image off
% title(sprintf('Coronal slice %d', x))
