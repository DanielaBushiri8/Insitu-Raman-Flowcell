%==========================================================================
% Electrode Bubble Coverage Analysis 
%==========================================================================
% 
% Overview:
%   Automated image analysis of bubble coverage on circular electrodes.
%   The code identifies the electrode boundary, processes
%   images to detect bubbles, fills internal voids, and calculates coverage
%   metrics normalized against a baseline image.
%
% Main Workflow:
%   1. User selects multiple images via dialog box
%   2. First image is treated as baseline/control (pre-reaction state)
%   3. Each image is converted to binary using automatic thresholding
%   4. Internal voids/holes in bubbles due to are filled to ensure 
%      coverage calculation accuracy 
%   5. Circular electrode region is automatically detected and isolated
%   6. Coverage is calculated for:
%      - Total electrode area
%      - Inner circle (radius = 0.5 × electrode radius)
%   7. All coverages are normalized against the baseline image
%   8. Results displayed as bar chart
%
% Outputs:
%   - percentCoverages: Total electrode coverage (%) for each image
%   - innerCoverages: Inner circle coverage (%) for each image
%   - Bar chart visualization
%   - Side-by-side comparison of original vs. processed images 
%
% Key Assumptions:
%   - First image is the control/baseline (minimal or no bubbles)
%   - Electrode appears darker than background in raw images
%   - Bubbles appear as bright (white) regions on binary images
%   - All images in sequence are from same electrode/experiment
%
% Author: Anvita Bansal
% Date: July 2024 | Updated: February 2026
%
% Dependencies:
%   - MATLAB Image Processing Toolbox
%   - Functions: imread, rgb2gray, graythresh, im2bw, bwareaopen, 
%                bwlabel, regionprops, imcrop, bwarea
%
%=========================================================================

clear all; close all; clc;  % Clear workspace, close figures, clear console

% File selection: Open dialog box to select multiple image files
[filenames, pathname] = uigetfile({'*.jpg;*.jpeg;*.bmp'}, 'Select Files', 'MultiSelect', 'on');

% Checks if there are multiple pictures and ensures filenames is a cell
% array
if ischar(filenames)
    filenames = {filenames};
end 

% These parameters define the physical dimensions of the imaging setup
% Modify these values to match experimental setup
image_length = 6.8;        % Length of image (mm)
image_width = 4.6;         % Width of image (mm)
electrode_diameter = 3.8;  % Diameter of electrode (mm)

% Put all images into a cell array
images = cell(1, numel(filenames)); 

% Initializes lists that will contain the coverage data
percentCoverages=zeros(0,length(filenames));
innerCoverages=zeros(0,length(filenames));
k=0;

for i=1:length(filenames)
    k = k+1;

    % Construct full filepath 
    fullFilePath = fullfile(pathname, filenames{i});
    images{i} = imread(fullFilePath);

    % Get rid of extra dimensions in image file
    init_im=images{i}(:,:,1);  

    [total_covg, inner_covg, final_img] = find_electrode(...
        init_im, image_length, image_width, electrode_diameter);
    
    % Finds the electrode and crops it
    % Converts the image to binary  using a threshold to detect the bubbles
    % Fills in holes - black areas that are surrounded by white pixels up to a
    % certain max area 
    percentCoverages(k)=total_covg*100;
    innerCoverages(k)=inner_covg*100;

    % Prints figure showing original image and final image
    figure()
    subplot(1,2,1),imshow(init_im)
    subplot(1,2,2),imshow(final_img)
end

% Assumes first image is the control with no bubbles
% All subsequent images are normalized by subtracting baseline coverage
controlWhiteSpace = percentCoverages(1);
for i=1:length(percentCoverages)
    percentCoverages(i)=percentCoverages(i) - controlWhiteSpace;
    % Removes negative coverage values
    if percentCoverages(i) < 0
        percentCoverages(i) = 0;
    end 
end

% Display bar chart of coverage percentages
figure();
bar(percentCoverages);
title('Percentage Coverage of Bubbles on Each Electrode');
xlabel('Images');
ylabel('% Coverage');



%==========================================================================

%% Helper Functions 

% find_electrode
% Identifies circular electrode boundary and calculates bubble coverage
% This function performs the core image analysis:
%   1. Converts physical dimensions to pixel dimensions
%   2. Creates binary image with hole-filling (calls convert_to_binary_and_fill)
%   3. Slides circular mask across image to locate electrode
%   4. Extracts and isolates the circular electrode region
%   5. Calculates coverage for total area and inner circle

function [total_coverage, inner_coverage, circular_image] = ...
    find_electrode(image, length, width, electrode_diameter)
    % Finds circular electrode in image and calculates bubble coverage

    % Convert physical dimensions to pixels
    area = length * width;
    electrode_radius = electrode_diameter / 2;
    electrode_area = pi * electrode_radius^2;
    
    image_dimensions = size(image);
    area_pixels = image_dimensions(1) * image_dimensions(2);
    pixels_per_mm2 = area_pixels / area;
    electrode_area_pixels = electrode_area * pixels_per_mm2;
    
    % Create binary image and fill holes in bubbles
    binary_filled = binary_fill(image);
    
    radius_pixels = sqrt(electrode_area_pixels / pi);
    radius_pixels = round(radius_pixels);
    
    % Create circular mask
    [columns, rows] = meshgrid(1:2*radius_pixels+1, 1:2*radius_pixels+1);
    center_x = radius_pixels + 1;
    center_y = radius_pixels + 1;
    circle_pixels = (rows - center_y).^2 + (columns - center_x).^2 <= radius_pixels^2;
    circle_mask = double(circle_pixels);
    
    % Slide the circular mask across the image to find electrode
    max_black_pixels = 0;
    best_row = 0;
    best_col = 0;
    
    [image_height, image_width] = size(binary_filled);
    
    % Step size is adjustable (bigger = faster, smaller = more accurate)
    % Step size = 30 
    for row = 1:30:(image_height - 2*radius_pixels)
        for col = 1:30:(image_width - 2*radius_pixels)
            region = binary_filled(row:row+2*radius_pixels, col:col+2*radius_pixels);
            
            % Count black pixels within the mask
            black_pixel_count = sum(sum(region == 0 & circle_mask));
            
            if black_pixel_count > max_black_pixels
                max_black_pixels = black_pixel_count;
                best_row = row;
                best_col = col;
            end
        end
    end
    
    % Cut the circle out of the image and create a new image
    electrode_center_x = best_col + radius_pixels;
    electrode_center_y = best_row + radius_pixels;
    
    [rows, cols, ~] = size(binary_filled);
    [X, Y] = meshgrid(1:cols, 1:rows);
    electrode_mask = (X - electrode_center_x).^2 + (Y - electrode_center_y).^2 <= radius_pixels^2;
    
    % Copy the circular region to a new image
    circular_image = false(size(binary_filled));
    circular_image(electrode_mask) = binary_filled(electrode_mask);
    
    % Crop the image to the bounding box of the circular region
    props = regionprops(electrode_mask, 'BoundingBox');
    bounding_box = round(props.BoundingBox);
    circular_image = imcrop(circular_image, bounding_box);
    
    % Get the size of the cropped image
    [cropped_height, cropped_width] = size(circular_image);
    
    cropped_center_x = cropped_width / 2;
    cropped_center_y = cropped_height / 2;
    
    % Analyze coverage in the inner circle (radius = 1/2 of electrode)
    inner_radius = cropped_center_x / 2;
    
    % Create mask for inner circle
    [cols, rows] = meshgrid(1:cropped_width, 1:cropped_height);
    centered_cols = cols - cropped_center_x;
    centered_rows = rows - cropped_center_y;
    inner_circle_mask = centered_rows.^2 + centered_cols.^2 <= inner_radius^2;
    
    inner_region = circular_image(inner_circle_mask);
    
    % Calculate the coverage of total electrode as well as inner circle
    total_coverage = bwarea(circular_image) / (pi * (cropped_height/2)^2);
    inner_coverage = nnz(inner_region) / (pi * inner_radius^2);
end


% binary_fill
% Thresholding and hole-filling preprocessing
% This function performs image preprocessing:
%   1. Automatic thresholding using Otsu's method
%   2. Threshold adjustment for better bubble detection
%   3. Removal of small noise particles
%   4. Filling of internal voids/holes within bubbles for accurate coverage
%   calculations
% Inputs:
%   image - Grayscale image matrix
% Outputs:
%   filled - Binary image with filled holes
%   bw     - Initial binary image (before hole filling)

function [filled,bw] = binary_fill(i)
    % Make copy of image
    i2=i;
    % Get dimensions of image (in pixels)
    dimen = size(i); 
    total_area = dimen(1)*dimen(2);
    
    % Automatic thresholding
    [level EM] = graythresh(i2); 
    % Value for user to adjust the threshold value 
    adj_1=-0.14; 

    % im2bw - Built in function converts all pixels in the 
    % matrix i2 to either black or white based on the threshold
    % level of "level+adj_1". 
    bw = im2bw(i2,level+adj_1); 
    % Minimum particle size to count (0.023 is a good multiplier, but adjustable)
    minPsize=ceil(0.023*dimen(1)); 
    % Minimum particle size to count (# of adjacent white pixels)
    minPsize=40; 
    % Remove background noise from thresholding
    bw = bwareaopen(bw, minPsize); 


    % Invert the image to make the circles white
    invertedImage = ~bw;
    % Label connected (white) components
    [labeledImage, numObjects] = bwlabel(invertedImage);
    % Measure area of white regions
    stats = regionprops(labeledImage, 'Area', 'PixelIdxList');
    % Define max area to fill 
    denominator_estimate = 16;
    maxFillingArea = total_area/denominator_estimate; % Adjust as necessary
    % Create a copy of the original binary image to fill circles
    filled = bw; 
    % Loop through each connected component
    for k = 1:numObjects
        % If the area is less than the max, fill the circle
        if stats(k).Area < maxFillingArea
            filled(stats(k).PixelIdxList) = 1; % Fill with white
        end
    end
end