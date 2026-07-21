%% Script for ROI Thresholding of Co-Registered MRI and PET Images
% University of Virginia, 2026
%
% This script runs interactively: it prompts you to select your MRI
% DICOM file and your PMOD-exported PET "Time 1"/"Time 2" .img files
% (each .img must have a matching .hdr Interfile header alongside it),
% then walks you through drawing ROIs on each slice.
%
% Nothing about a specific machine, user, or dataset is hardcoded --
% file paths are chosen interactively, and PET matrix size/data
% type/byte order are parsed automatically from each .hdr file. The only
% values you may want to edit are in the USER CONFIGURATION section
% immediately below.

%% Load MRI and PET images

clear all;
clc;
close all;

%% ==================== USER CONFIGURATION ====================
% Edit these values for your experiment. Nothing else in the script
% needs to change to run on a different machine or dataset.

% Folder the file-selection dialogs open in by default.
defaultDataFolder = pwd;

% ROI threshold = (background mean) + (factor * background std dev).
% Adjust per experiment/tracer.
thresholdFactor_MRI = 1.4;
thresholdFactor_PET = 1.4;

% Assumed PET intensity units, used only for axis/colorbar labeling.
% PMOD Interfile headers don't reliably store units, so this isn't
% parsed automatically -- update it if your PET data isn't %ID/ml.
pet_units = '%ID/ml';

% Initial upper limit of the PET color scale (same units as pet_units).
% Leave empty to auto-scale from the loaded data; this is also
% adjustable live with the "PET Max" slider in the viewer.
pet_max_display_init = [];

% Coronal slice index shown in the final summary figure. Leave empty to
% default to the volume's mid-slice.
coronalSliceIndex = [];

%% ===============================================================

% Colormap
pmod_cold = [0 0 0.5; 0 0 1; 0 1 1; 1 1 0; 1 0 0];
pet_cmap = interp1(linspace(0,1,size(pmod_cold,1)), pmod_cold, linspace(0,1,256));

% Required Inputs: PET .img/.hdr file pairs (PMOD Interfile format), MRI .dcm files

% load MRI (make sure folders are in your matlab path)
[dicomFile, path] = uigetfile('*.*', 'Select DICOM', defaultDataFolder);
if isequal(dicomFile, 0)
    error('No DICOM file selected.');
end

cd(path)
ImageInfo = medicalVolume(dicomFile);
xresolution = ImageInfo.VoxelSpacing(1);
yresolution = ImageInfo.VoxelSpacing(2);
sliceThickness = ImageInfo.VoxelSpacing(3);

mri = squeeze(dicomread(fullfile(path, dicomFile)));

% PET image Time 1 (choose .img file; its paired .hdr must be alongside it)
[pet_imgfile, pet_path] = uigetfile('*.img*', 'Select PET Time 1', defaultDataFolder);
if isequal(pet_imgfile, 0)
    error('No PET Time 1 image selected.');
end

[img, rescale_slope, rescale_offset] = loadPmodImage(fullfile(pet_path, pet_imgfile));

% PET image Time 2 (choose .img file; its paired .hdr must be alongside it)
[pet_imgfile2, pet_path2] = uigetfile('*.img*', 'Select PET Time 2', pet_path);
if isequal(pet_imgfile2, 0)
    error('No PET Time 2 image selected.');
end

[t2, rescale_slope2, rescale_offset2] = loadPmodImage(fullfile(pet_path2, pet_imgfile2));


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

pet_min = min(img(:));
if isempty(pet_max_display_init)
    pet_max = prctile(img(img > 0), 99.5);
    if ~isfinite(pet_max) || pet_max <= pet_min
        pet_max = max(img(:));
    end
else
    pet_max = pet_max_display_init;
end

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


%% Select background and calculate thresholded tumor volume in selected slice range

disp('draw MRI ROIs:');
% run mri ROI drawing
[mriMasks, bgMasksMRI, largeMasks, avgMRI_3D, stdMRI_3D, maxMRI_3D, bgAvgMRI, bgStdMRI, bgMaxMRI, thresholdedVolumeMRI] = roiCreate(mri, sliceRange, thresholdFactor_MRI, xresolution, yresolution, gray, sliceThickness,mri_min,mri_max);

disp('draw t1 ROIs:');
% run PET ROI drawing
[allMasks, bgMasks, avgID_3D, stdID_3D, maxID_3D, bgAvg, bgStd, bgMax, thresholdedVolume] = roiAuto(img, sliceRange, thresholdFactor_PET, xresolution, yresolution, sliceThickness, largeMasks, bgMasksMRI);


% run distance
[dist1,xp1,yp1,zp1,xm1,ym1,zm1] = distMeasure(mri, mriMasks, img, allMasks, xresolution, yresolution, sliceThickness);


disp('draw t2 ROIs:');
% run PET ROI drawing Time 2
[t2Masks, t2bgMasks, t2avg, t2std, t2max, t2bgAvg, t2bgStd, t2bgMax, t2threshVol] = roiAuto(t2, sliceRange, thresholdFactor_PET, xresolution, yresolution, sliceThickness, largeMasks, bgMasksMRI);


% run distance
[dist2,xp2,yp2,zp2,xm2,ym2,zm2] = distMeasure(mri, mriMasks, t2, t2Masks, xresolution, yresolution, sliceThickness);

% Dice coefficient
[dice_time1, dice_time2] = dice_calculation(mriMasks, allMasks, t2Masks);

% Jaccard coefficient
[jaccard_time1, jaccard_time2] = jaccard_calculation(mriMasks, allMasks, t2Masks);

%% compute overlap

[t1MRIinPET, t1PETinMRI] = percentMRIFilledByPET(mriMasks, allMasks);

disp("t1 % mri in pet:")
disp(t1MRIinPET);

disp("t1 % pet in mri:")
disp(t1PETinMRI);

[t2MRIinPET, t2PETinMRI] = percentMRIFilledByPET(mriMasks, t2Masks);

disp("t2 % mri in pet:")
disp(t2MRIinPET);

disp("t2 % pet in mri:")
disp(t2PETinMRI);


%%  Compute full ROI statistics tables
disp("MRI Results:");
resultsTableMRI = buildTable(thresholdFactor_MRI, bgAvgMRI, bgStdMRI, thresholdedVolumeMRI, avgMRI_3D, stdMRI_3D, maxMRI_3D);
disp(resultsTableMRI);

disp("T1 Results:");
resultsTablet1 = buildTable(thresholdFactor_PET, bgAvg, bgStd, thresholdedVolume, avgID_3D, stdID_3D, maxID_3D);
disp(resultsTablet1);

disp("T2 Results:");
resultsTablet2 = buildTable(thresholdFactor_PET, t2bgAvg, t2bgStd, t2threshVol, t2avg, t2std, t2max);
disp(resultsTablet2);

disp("Spatial Overlap Results:");
T = table();
row1 = table("Time 1", thresholdFactor_MRI, xm1,ym1,zm1,xp1,yp1,zp1,dist1, t1MRIinPET, t1PETinMRI, dice_time1, jaccard_time1, ...
    'VariableNames', {'Time','Threshold_Factor','MRI_Centroid_X','MRI_Centroid_Y','MRI_Centroid_Z','PET_Centroid_X','PET_Centroid_Y','PET_Centroid_Z','Distance','MRIinPET','PETinMRI','Dice','Jaccard'});
row2 = table("Time 2",thresholdFactor_MRI, xm2,ym2,zm2,xp2,yp2,zp2,dist2, t2MRIinPET, t2PETinMRI, dice_time2, jaccard_time2, ...
    'VariableNames', {'Time','Threshold_Factor','MRI_Centroid_X','MRI_Centroid_Y','MRI_Centroid_Z','PET_Centroid_X','PET_Centroid_Y','PET_Centroid_Z','Distance','MRIinPET','PETinMRI','Dice','Jaccard'});
T = [row1; row2];
disp(T)


%%  PET load

close all;

%  Start conditions
pet = img;
slice = sliceRange(1); % round(nz/2); % pick slice
alpha_pet = 0.5; % 0 = PET, 1 = mri
nz = nz_mri; % MRI and PET share slice count after PMOD co-registration

%%  Figure setup
fig = figure('Name','PET + MRI + Overlay Viewer');

t = tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');
t.Position = [0.05 0.12 0.9 0.85];

ax1 = nexttile(1);
hmri = imagesc(mri(:,:,slice), [mri_min mri_max]);
axis image off; colormap(ax1, gray);
title('MRI');

ax2 = nexttile(2);
hPET = imagesc(pet(:,:,slice), [pet_min pet_max]);
axis image off; colormap(ax2, pet_cmap);
cb = colorbar; ylabel(cb, pet_units);
title('PET T1');

ax4 = nexttile(3);
ht2 = imagesc(t2(:,:,slice), [pet_min pet_max]);
axis image off; colormap(ax4, pet_cmap);
cb = colorbar; ylabel(cb, pet_units);
title('PET T2');

% Tile 4 SKIP
axSkip = nexttile(4);
axis off

ax3 = nexttile(5);
axis image off;

ax5 = nexttile(6);
axis image off;

% Normalize MRI once
mri_norm = (mri(:,:,slice)-mri_min)/(mri_max-mri_min);
mri_norm = min(max(mri_norm,0),1);
mri_rgb = repmat(mri_norm,[1 1 3]);

% T1 overlay
pet_norm = (pet(:,:,slice)-pet_min)/(pet_max-pet_min);
pet_norm = min(max(pet_norm,0),1);
pet_rgb = ind2rgb(im2uint8(pet_norm), pet_cmap);

blendT1 = alpha_pet*mri_rgb + (1-alpha_pet)*pet_rgb;
hOverlayT1 = imshow(blendT1,'Parent',ax3);
title(ax3, 'Overlay T1');

% T2 overlay
pet_norm2 = (t2(:,:,slice)-pet_min)/(pet_max-pet_min);
pet_norm2 = min(max(pet_norm2,0),1);
pet_rgb2 = ind2rgb(im2uint8(pet_norm2), pet_cmap);

blendT2 = alpha_pet*mri_rgb + (1-alpha_pet)*pet_rgb2;
hOverlayT2 = imshow(blendT2,'Parent',ax5);
title(ax5,'Overlay T2');


sgtitle(sprintf('Slice %d / %d', slice, nz));


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  Callback functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%  Transparency slider
slider = uicontrol('Style','slider', 'Min',0, 'Max',1, 'Value',alpha_pet,...
    'Units','normalized', 'Position',[0.32 0.02 0.3 0.03]);
uicontrol('Style','text', 'Units','normalized', 'Position',[0.32 0.055 0.3 0.03],...
    'String','PET Transparency');

%%  PET color scale (max) slider
petMaxLimit = max([pet(:); t2(:)], [], 'omitnan');   % upper bound for the slider
if ~isfinite(petMaxLimit) || petMaxLimit <= pet_min
    petMaxLimit = pet_min + 1;                        % guard against a degenerate range
end

petMaxSlider = uicontrol('Style','slider', 'Min',pet_min, 'Max',petMaxLimit, 'Value',pet_max,...
    'Units','normalized', 'Position',[0.68 0.02 0.25 0.03]);
petMaxLabel = uicontrol('Style','text', 'Units','normalized', 'Position',[0.68 0.055 0.25 0.03],...
    'String',sprintf('PET Max: %.3g %s', pet_max, pet_units));

%%  Store handles
handles.slice = slice;
handles.nz = nz;

handles.mri = mri;
handles.pet = pet;
handles.t2 = t2;

handles.hmri = hmri;
handles.hPET = hPET;
handles.ht2 = ht2;

handles.hOverlayT1 = hOverlayT1;
handles.hOverlayT2 = hOverlayT2;

handles.petcmap = pet_cmap;
handles.alphaPet = alpha_pet;

handles.mri_min = mri_min;
handles.mri_max = mri_max;
handles.pet_min = pet_min;
handles.pet_max = pet_max;

handles.petMaxLabel = petMaxLabel;
handles.pet_units = pet_units;

handles.fig = fig;

handles.ax1 = ax1;
handles.ax2 = ax2;
handles.ax3 = ax3;
handles.ax4 = ax4;
handles.ax5 = ax5;

handles.allMasks = allMasks;
handles.mriMasks = mriMasks;
handles.t2Masks = t2Masks;
handles.mribg = bgMasks;
handles.petbg = bgMasks;

guidata(fig, handles);

updatePanels(handles);

pause(1);
% save slices
% saveSlicesAsImages(handles, sliceRange);


%% Show a coronal view of the MRI for reference
figure
colormap gray

if isempty(coronalSliceIndex)
    coronalSliceIndex = round(size(mri,1)/2);
end
imagesc(rot90(squeeze(mri(coronalSliceIndex,:,:))));
axis image off
title(sprintf('Coronal slice %d', coronalSliceIndex))


%%  Interactions
set(fig,'WindowScrollWheelFcn',@(src,event) scrollSlice(src,event));
set(fig,'KeyPressFcn',@(src,event) keySlice(src,event));
set(slider,'Callback',@(src,event) updateOverlay(src,event));
set(petMaxSlider,'Callback',@(src,event) updatePetMax(src,event));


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
    pet_norm2 = (handles.t2(:,:,slice)-handles.pet_min)/(handles.pet_max-handles.pet_min);
    pet_norm2 = min(max(pet_norm2,0),1);
    pet_rgb2 = ind2rgb(im2uint8(pet_norm2), handles.petcmap);
    blendT2 = handles.alphaPet*mri_rgb + (1-handles.alphaPet)*pet_rgb2;
    set(handles.hOverlayT2,'CData',blendT2);

    guidata(gcf,handles);

end

function updatePetMax(src,~)
    handles = guidata(gcf);
    handles.pet_max = src.Value;
    set(handles.petMaxLabel, 'String', sprintf('PET Max: %.3g %s', handles.pet_max, handles.pet_units));
    guidata(gcf,handles);

    updatePanels(handles);
end


function updatePanels(handles)
    slice = handles.slice;

    % 1. Update Images
    set(handles.hmri, 'CData', handles.mri(:,:,slice));
    set(handles.hPET, 'CData', handles.pet(:,:,slice));
    set(handles.ht2, 'CData', handles.t2(:,:,slice));

    % Keep the PET color axes in sync with the current pet_max slider value
    set(handles.ax2, 'CLim', [handles.pet_min handles.pet_max]);
    set(handles.ax4, 'CLim', [handles.pet_min handles.pet_max]);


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
    pet_norm2 = (handles.t2(:,:,slice)-handles.pet_min)/(handles.pet_max-handles.pet_min);
    pet_norm2 = min(max(pet_norm2,0),1);
    pet_rgb2 = ind2rgb(im2uint8(pet_norm2), handles.petcmap);
    blendT2 = handles.alphaPet*mri_rgb + (1-handles.alphaPet)*pet_rgb2;
    set(handles.hOverlayT2,'CData',blendT2);


    % 3. ROI DISPLAY
    delete(findobj(handles.fig, 'Tag', 'roiBoundary'));

    %if any(handles.allMasks(:,:,slice), 'all')
        % Draw on the MRI axis
        hold(handles.ax1, 'on');
        hB1 = visboundaries(handles.ax1, handles.mriMasks(:,:,slice), 'Color', 'r', 'LineWidth', 1);
        hB1a = visboundaries(handles.ax1, handles.mribg(:,:,slice), 'Color', 'g', 'LineWidth', 1);
        set(hB1, 'Tag', 'roiBoundary'); % Set the tag here instead
        set(hB1a, 'Tag', 'roiBoundary');

        % Draw on the PET t1 axis
        hold(handles.ax2, 'on');
        hB2 = visboundaries(handles.ax2, handles.allMasks(:,:,slice), 'Color', 'w', 'LineWidth', 1);
        hB2a = visboundaries(handles.ax2, handles.petbg(:,:,slice), 'Color', '#808080', 'LineWidth', 1);
        set(hB2, 'Tag', 'roiBoundary'); % Set the tag here instead
        set(hB2a, 'Tag', 'roiBoundary');

        % Draw on the PET t2 axis
        hold(handles.ax4, 'on');
        hB4 = visboundaries(handles.ax4, handles.t2Masks(:,:,slice), 'Color', 'w', 'LineWidth', 1);
        hB4a = visboundaries(handles.ax4, handles.petbg(:,:,slice), 'Color', '#808080', 'LineWidth', 1);
        set(hB4, 'Tag', 'roiBoundary'); % Set the tag here instead
        set(hB4a, 'Tag', 'roiBoundary');

        % Draw on the fused axis
        hold(handles.ax3, 'on');
        hB3 = visboundaries(handles.ax3, handles.mriMasks(:,:,slice), 'Color', 'r', 'LineWidth', 1);
        set(hB3, 'Tag', 'roiBoundary'); % Set the tag here instead

        hold(handles.ax3, 'on');
        hB3a = visboundaries(handles.ax3, handles.allMasks(:,:,slice), 'Color', 'w', 'LineWidth', 1);
        set(hB3a, 'Tag', 'roiBoundary'); % Set the tag here instead

        % draw fused t2
        hold(handles.ax5, 'on');
        hB5 = visboundaries(handles.ax5, handles.mriMasks(:,:,slice), 'Color', 'r', 'LineWidth', 1);
        set(hB5, 'Tag', 'roiBoundary'); % Set the g here instead

        hold(handles.ax5, 'on');
        hB5a = visboundaries(handles.ax5, handles.t2Masks(:,:,slice), 'Color', 'w', 'LineWidth', 1);
        set(hB5a, 'Tag', 'roiBoundary'); % Set the g here instead
    %end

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
function [allMasks, bgMasks, largeMasks, avgID_3D, stdID_3D,  maxID_3D, bgAvg, bgStd, bgMax, thresholdedVolume] = roiCreate(img, sliceRange, thresholdFactor, xresolution, yresolution, pet_cmap, sliceThickness, img_min,img_max)

    % Preallocate outputs
    nSlices = length(sliceRange);

    avgIntensity = zeros(nSlices,1);
    numThresholdedPixels_1 = zeros(nSlices,1);
    ThresholdedArea_1 = zeros(nSlices,1);

    % Preallocate mask volumes (same XY size as image, full Z stack)
    allMasks = false(size(img));
    bgMasks  = false(size(img));
    largeMasks  = false(size(img));

    % PET loop
    %figure;
    figROI = figure('Name','Draw MRI ROIs','WindowState','maximized');

    for idx = 1:nSlices
        i = sliceRange(idx);

        % Display current slice
        imshow(img(:,:,i), [img_min img_max]);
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
        backgroundStd = std(slice(mask));
        disp(['Background mean intensity: ' num2str(backgroundMean)]);

        % User draws custom ROI
        disp('Now draw a custom region for thresholding and double-click to confirm.');
        hROI_1 = drawfreehand('Color', 'b');
        wait(hROI_1);

        roiMask_1 = createMask(hROI_1);

        % Threshold only inside ROI
        %thresholdMask_1 = (slice > thresholdFactor * backgroundMean) & roiMask_1;
        thresholdMask_1 = (slice > thresholdFactor * backgroundStd + backgroundMean) & roiMask_1;

        % Overlay thresholded region
        hold on;
        visboundaries(thresholdMask_1, 'Color', 'r');
        hold off;

        % Store results (RETURNED VALUES)
        avgIntensity(idx) = backgroundMean;
        numThresholdedPixels_1(idx) = nnz(thresholdMask_1);
        ThresholdedArea_1(idx) = numThresholdedPixels_1(idx) * (xresolution * yresolution);

        % Store masks (RETURNED VOLUMES)
        allMasks(:,:,i) = thresholdMask_1;
        bgMasks(:,:,i) = mask;
        largeMasks(:,:,i) = roiMask_1;


        pause(1);
    end

    roiVoxels = img(allMasks);
    avgID_3D = mean(roiVoxels);
    stdID_3D = std(roiVoxels);
    maxID_3D = max(roiVoxels);

    bgVoxels = img(bgMasks);
    bgAvg = mean(bgVoxels);
    bgStd = std(bgVoxels);
    bgMax = max(bgVoxels);

    voxelVolume_mm3 = xresolution * yresolution * sliceThickness; % mm^3
    thresholdedVolume = nnz(allMasks) * voxelVolume_mm3;

    close gcf;

end

%% ROI selection function - auto
function [allMasks, bgMasks, avgID_3D, stdID_3D,  maxID_3D, bgAvg, bgStd, bgMax, thresholdedVolume] = roiAuto(img, sliceRange, thresholdFactor, xresolution, yresolution, sliceThickness, mriMasks, mribgMasks)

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
        mask = mribgMasks(:,:,i);

        % Compute mean background intensity
        slice = img(:,:,i);
        backgroundMean = mean(slice(mask));
        backgroundStd = std(slice(mask));
        disp(['Background mean intensity: ' num2str(backgroundMean)]);

        roiMask_1 = mriMasks(:,:,i);

        % Threshold only inside ROI
        %thresholdMask_1 = (slice > thresholdFactor * backgroundMean) & roiMask_1;
        thresholdMask_1 = (slice > thresholdFactor * backgroundStd + backgroundMean) & roiMask_1;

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


function [dist1,xm, ym, zm, xp, yp, zp] = distMeasure(mri, mriMasks, pet, petMask, xresolution, yresolution, sliceThickness)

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
    dx = (xm - xp)  * xresolution;
    dy = (ym - yp)  * yresolution;
    dz = (zm - zp) * sliceThickness;
    dist1 = sqrt(dx^2 + dy^2 +dz^2);
    disp("distance:");
    disp(dist1);

end

%% Compute similarity coefficients
function [dice_time1, dice_time2] = dice_calculation(mriMasks, allMasks, t2Masks)
dice_time1 = dice(mriMasks,allMasks)
dice_time2 = dice(mriMasks,t2Masks)
end

function [jaccard_time1, jaccard_time2] = jaccard_calculation(mriMasks, allMasks, t2Masks)
jaccard_time1 = jaccard(mriMasks,allMasks)
jaccard_time2 = jaccard(mriMasks,t2Masks)
end

%% Load a PMOD-exported PET volume (.img) using its paired .hdr header
function [img, rescale_slope, rescale_offset] = loadPmodImage(imgFullPath)
% Reads matrix size, data type, byte order, and rescale slope/offset
% from the Interfile .hdr file that PMOD writes alongside each .img
% file, so nothing about the acquisition (matrix dimensions, data type)
% needs to be hardcoded per dataset.

    [imgDir, imgName, ~] = fileparts(imgFullPath);
    hdrFullPath = fullfile(imgDir, [imgName '.hdr']);
    assert(exist(hdrFullPath, 'file') == 2, ...
        'Could not find matching header file for %s (expected %s).', imgFullPath, hdrFullPath);

    hdrText = fileread(hdrFullPath);

    nx = readHdrNumber(hdrText, 'matrix size \[1\]');
    ny = readHdrNumber(hdrText, 'matrix size \[2\]');
    nz = readHdrNumber(hdrText, 'matrix size \[3\]');

    numberFormat  = readHdrString(hdrText, 'number format');
    bytesPerPixel = readHdrNumber(hdrText, 'number of bytes per pixel');
    byteOrderStr  = readHdrString(hdrText, 'imagedata byte order');

    datatype = pmodNumberFormatToMatlabType(numberFormat, bytesPerPixel);

    if contains(lower(byteOrderStr), 'big')
        byteorder = 'ieee-be';
    else
        byteorder = 'ieee-le';
    end

    rescale_slope  = readHdrNumber(hdrText, 'data rescale slope');
    rescale_offset = readHdrNumber(hdrText, 'data rescale offset');

    fid = fopen(imgFullPath, 'r', byteorder);
    assert(fid ~= -1, 'Could not open PET image: %s', imgFullPath);
    raw = fread(fid, nx*ny*nz, datatype);
    fclose(fid);

    assert(numel(raw) == nx*ny*nz, ...
        ['PET image %s contains %d values but its header implies %d ' ...
         '(%d x %d x %d) -- the .img and .hdr may not match.'], ...
        imgFullPath, numel(raw), nx*ny*nz, nx, ny, nz);

    img = reshape(raw, [nx ny nz]);
    img = permute(img, [2 1 3]); % PMOD -> MATLAB
    img = double(img) * rescale_slope + rescale_offset;
end

function value = readHdrNumber(hdrText, fieldPattern)
    token = regexpi(hdrText, ['!?\s*' fieldPattern '\s*:=\s*([\dEe\+\-\.]+)'], 'tokens', 'once');
    assert(~isempty(token), 'Could not find "%s" in PET header.', fieldPattern);
    value = str2double(token{1});
end

function value = readHdrString(hdrText, fieldPattern)
    token = regexpi(hdrText, ['!?\s*' fieldPattern '\s*:=\s*([^\r\n]+)'], 'tokens', 'once');
    assert(~isempty(token), 'Could not find "%s" in PET header.', fieldPattern);
    value = strtrim(token{1});
end

function datatype = pmodNumberFormatToMatlabType(numberFormat, bytesPerPixel)
    fmt = lower(numberFormat);
    if contains(fmt, 'float')
        switch bytesPerPixel
            case 4
                datatype = 'single';
            case 8
                datatype = 'double';
            otherwise
                error('Unsupported float byte width in PET header: %d', bytesPerPixel);
        end
    elseif contains(fmt, 'unsigned')
        switch bytesPerPixel
            case 1
                datatype = 'uint8';
            case 2
                datatype = 'uint16';
            case 4
                datatype = 'uint32';
            otherwise
                error('Unsupported unsigned-integer byte width in PET header: %d', bytesPerPixel);
        end
    elseif contains(fmt, 'signed') || contains(fmt, 'integer')
        switch bytesPerPixel
            case 1
                datatype = 'int8';
            case 2
                datatype = 'int16';
            case 4
                datatype = 'int32';
            otherwise
                error('Unsupported signed-integer byte width in PET header: %d', bytesPerPixel);
        end
    else
        error('Unrecognized PET header number format: "%s"', numberFormat);
    end
end
