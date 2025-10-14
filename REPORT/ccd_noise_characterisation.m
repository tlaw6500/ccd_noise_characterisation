% Cornell University Department of Astronomy
% CCD Noise Characterization
% Name: _Thomas Law_____
% Date: _February 2025_____
%%
clear;
addpath(genpath('../'));
display(genpath('../'));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

f = dir('*.IMG');
warning('off', 'all')
% astronomers don't need efficient code haha
for i=1:numel(f)
    info = pds_label_parse_v3(f(i).name);
    int(i)=info.instrument_state_parms.exposureduration;
    spheref(i)=info.derived_image_parms.sphereflux;
end;

unique_spheref = unique(spheref);

bayer_red = imread("bayer_mask_red.tif");
bayer_green = imread("bayer_mask_green.tif");
bayer_blue = imread("bayer_mask_blue.tif");

cnt = 0;
for i=1:numel(unique_spheref);
    ind_back = find (spheref == unique_spheref(i) & int == 0);
    bias = zeros(info.image.linesamples,info.image.lines,numel(ind_back));
    for j=1:numel(ind_back);
        temp = read_isis([f(ind_back(j)).folder '/' f(ind_back(j)).name]);
        bias(:,:,j) = temp;
    end;
    bias = mean(bias,3);
     mask = zeros(size(bias));
     mask(round(size(mask, 1)./2)+[-100:100], (size(mask,2)./2+[-100:100]))=1;
     ind_mask = find(mask == 1);
     ind_maskr = find(mask == 1 & bayer_red);
     ind_maskg = find(mask == 1 & bayer_green);
     ind_maskb = find(mask == 1 & bayer_blue);

    unique_t = unique( int( spheref == unique_spheref(i)));
    for j=1:numel(unique_t);
        ind = find( spheref == unique_spheref(i) & int == unique_t(j));
        img_ref = read_isis([f(ind(1)).folder '/' f(ind(1)).name]);
        for k=2:numel(ind);
            img = read_isis([f(ind(k)).folder '/' f(ind(k)).name]);
            img_diff = img - img_ref;
            img = img - bias;
            cnt = cnt+1;
            avg_val(cnt) = mean(img(ind_mask));
            var_val(cnt) = std(img_diff(ind_mask)).^2./2;
            avg_valr(cnt) = mean(img(ind_maskr));
            var_valr(cnt) = std(img_diff(ind_maskr)).^2./2;
             avg_valg(cnt) = mean(img(ind_maskg));
            var_valg(cnt) = std(img_diff(ind_maskg)).^2./2;
            avg_valb(cnt) = mean(img(ind_maskb));
            var_valb(cnt) = std(img_diff(ind_maskb)).^2./2;
        end;

        int_time(i,j)=unique_t(j);
        sphere_flux(i,j)=unique_spheref(i);
        avg_spherer(i,j)=mean(img(ind_maskr));
        avg_sphereg(i,j)=mean(img(ind_maskg));
        avg_sphereb(i,j)=mean(img(ind_maskb));

    end;
    disp(['Finished Flux Level ' num2str(i) ' Of ' num2str(numel(unique_spheref))])
end;
figure
plot(avg_val,var_val,'y.','Markersize',20)
hold on;
plot(avg_valr,var_valr,'r.','Markersize',20)
plot(avg_valg,var_valg,'g.','Markersize',20)
plot(avg_valb,var_valb,'b.','Markersize',20)
hold off;

xlabel('Mean Response');
ylabel('Read Noise');
title('Spatial Gain');
legend('Red Filter', 'Green Filter', 'Blue Filter', 'Yellow Aggregate');
grid on;
% Given x and y data
%x = [1; 2; 3; 4; 5];  % Independent variable
%y = [2.2; 2.8; 3.6; 4.5; 5.1];  % D ependent variable
avg_valr=avg_valr';
avg_valg=avg_valg';
avg_valb=avg_valb';

var_valr=var_valr';
var_valg=var_valg';
var_valb=var_valb';

% Construct the design matrix A (Adding a column of ones for the intercept)
ArP3 = [avg_valr(avg_valr<1357) ones(size(avg_valr(avg_valr<1357)))];
AgP3 = [avg_valg(avg_valg<1567) ones(size(avg_valg(avg_valg<1567)))];
AbP3 = [avg_valb(avg_valb<1348) ones(size(avg_valb(avg_valb<1348)))];
% Solve using lscov
coeffrP3 = lscov(ArP3, var_valr(avg_valr<1357));
coeffgP3 = lscov(AgP3, var_valg(avg_valg<1567));
coeffbP3 = lscov(AbP3, var_valb(avg_valb<1348));

% Extract coefficients
sloper = coeffrP3(1); % Slope
interceptr = coeffrP3(2); % Intercept
slopeg = coeffgP3(1); 
interceptg = coeffgP3(2);
slopeb = coeffbP3(1); 
interceptb = coeffbP3(2);

Gainr = 1/sloper
Gaing = 1/slopeg
Gainb = 1/slopeb

%figure
%plot(int_time(2,:),avg_spherer(2,:),'r.-')
%hold on
%plot(int_time(2,:),avg_sphereg(2,:),'g.-')
%plot(int_time(2,:),avg_sphereb(2,:),'b.-')
%hold off

%Part 1 Solution Generation Summarized
p1_bias_agg = mean(bias(:));
p1_bias_agg_err = std(bias(:));
p1_RN_agg = mean(sqrt(var_val(find(spheref==2.011 & int==0))/2));
p1_RN_agg_err = std(sqrt(var_val(find(spheref==2.011 & int==0))/2));

p1_bias_red = mean(bias(find(bayer_red>0)));
p1_bias_red_err = std(bias(find(bayer_red>0)));
p1_RN_red = mean(sqrt(var_valr(find(spheref==2.011 & int==0))/2));
p1_RN_red_err = std(sqrt(var_valr(find(spheref==2.011 & int==0))/2));

p1_bias_green = mean(bias(find(bayer_green>0)));
p1_bias_green_err = std(bias(find(bayer_green>0)));
p1_RN_green = mean(sqrt(var_valg(find(spheref==2.011 & int==0))/2));
p1_RN_green_err = std(sqrt(var_valg(find(spheref==2.011 & int==0))/2));

p1_bias_blue = mean(bias(find(bayer_blue>0)));
p1_bias_blue_err = std(bias(find(bayer_blue>0)));
p1_RN_blue = mean(sqrt(var_valb(find(spheref==2.011 & int==0))/2)) ;
p1_RN_blue_err = std(sqrt(var_valb(find(spheref==2.011 & int==0))/2));

% Part 3
% Part 3 - Tables
% Initialize arrays to store all slopes for Avg Response
avgResponseSlopesR = zeros(6,1);
avgResponseSlopesG = zeros(6,1);
avgResponseSlopesB = zeros(6,1);

% Loop to create 6 separate figures for each set of data
for n = 1:6
    % Create a new figure for each n
    figure;
    
    % Plot the red, green, and blue bayers and saturation
    plot(int_time(n,:), avg_spherer(n,:), 'r.-');
    hold on;
    plot(int_time(n,:), avg_sphereg(n,:), 'g.-');
    plot(int_time(n,:), avg_sphereb(n,:), 'b.-');
    plot([0,14],[1348,1348],'k--','LineWidth',2)
    hold off;

    % Add title and labels to make each figure more informative
    title(['Linearity Time for n = ', num2str(n)]);
    xlabel('Integration Time');
    ylabel('DN Response');
    legend('Red Filter', 'Green Filter', 'Blue Filter');

    % Calculate slopes for each color 
    % Construct design matrix
    ArP3 = [int_time(n, avg_spherer(n,:)<1348)' ones(size(int_time...
        (n, avg_spherer(n,:)<1348)'))];
    AgP3 = [int_time(n, avg_sphereg(n,:)<1348)' ones(size(int_time...
        (n, avg_sphereg(n,:)<1348)'))];
    AbP3 = [int_time(n, avg_sphereb(n,:)<1348)' ones(size(int_time...
        (n, avg_sphereb(n,:)<1348)'))];
    
    % Solve using lscov
    coeffrP3 = lscov(ArP3, avg_spherer(n, avg_spherer(n,:)<1348)');
    coeffgP3 = lscov(AgP3, avg_sphereg(n, avg_sphereg(n,:)<1348)');
    coeffbP3 = lscov(AbP3, avg_sphereb(n, avg_sphereb(n,:)<1348)');
    
    % Extract the slopes
    P3slopes_r(n) = coeffrP3(1);
    P3slopes_g(n) = coeffgP3(1);
    P3slopes_b(n) = coeffbP3(1);
end

red=csvread('MastcamZ_Throughput_InBand_R0_r_V2.csv');
green=csvread('MastcamZ_Throughput_InBand_R0_g_V3.csv');
blue=csvread('MastcamZ_Throughput_InBand_R0_b_V2.csv');
sphere=csvread('LabSphere_SpectralResponse_Fo6.csv');

c = 2.9979e+14; % units in micrometre per second
h = 6.626e-34; % units in Joules per second

integral_red = trapz(red(:,1),red(:,1)./h./c.*red(:,2).*sphere(:,2));
integral_green = trapz(green(:,1),green(:,1)./h./c.*green(:,2).*sphere(:,2));
integral_blue = trapz(blue(:,1),blue(:,1)./h./c.*blue(:,2).*sphere(:,2));

%Part3 Sub 7 
incidentPhotonsRed = zeros(6,1);
incidentPhotonsGreen = zeros(6,1);
incidentPhotonsBlue = zeros(6,1);
cameraResponseRed = zeros(6,1);
cameraResponseGreen = zeros(6,1);
cameraResponseBlue = zeros(6,1);

%Multiply Factor in Part 3 Sub 7 A*Omega*(F'/F0)
mFRed = (5.015e-13).*(integral_red./6.16); % A*Omega is given ...
% 5.015e-13 (m^2)*sr and F0 is 6.16
mFGreen = (5.015e-13).*(integral_green./6.16);
mFBlue = (5.015e-13).*(integral_blue./6.16);

for n = 1:6
% Units in Photons*(s^-1)
    incidentPhotonsRed(n) = unique_spheref(n).* mFRed;     
    incidentPhotonsGreen(n) = unique_spheref(n).* mFGreen;
    incidentPhotonsBlue(n) = unique_spheref(n).* mFBlue;
% Units in electrons*(s^-1)
    cameraResponseRed (n) = P3slopes_r(n).*Gainr;
    cameraResponseGreen (n) = P3slopes_g(n).*Gaing;
    cameraResponseBlue (n) = P3slopes_b(n).*Gainb;
end

figure;
plot(incidentPhotonsRed, cameraResponseRed, 'ro-', 'LineWidth', 2);
hold on;
plot(incidentPhotonsGreen, cameraResponseGreen, 'go-', 'LineWidth', 2);
plot(incidentPhotonsBlue, cameraResponseBlue, 'bo-', 'LineWidth', 2);
hold off;

% Add labels and title
xlabel('Incident Photons (Photon*(s^-1))');
ylabel('Camera Response (electrons*(s^-1))');
title('Linearity Flux');
legend('Red Filter', 'Green Filter', 'Blue Filter');

% Part 3 Sub 8
% Calculate slopes for each color    
% Construct proper design matrices for least squares fitting
% For incident photons vs camera response
ArP3_8 = [incidentPhotonsRed, ones(size(incidentPhotonsRed))];
AgP3_8 = [incidentPhotonsGreen, ones(size(incidentPhotonsGreen))];
AbP3_8 = [incidentPhotonsBlue, ones(size(incidentPhotonsBlue))];

% Solve using lscov for the camera response vs incident photons relationship
coeffrP3_8 = lscov(ArP3_8, cameraResponseRed);
coeffgP3_8 = lscov(AgP3_8, cameraResponseGreen);
coeffbP3_8 = lscov(AbP3_8, cameraResponseBlue);

% Extract the slopes to find peak responsitivity values for red, green and
% blue respectively
P3slopes_r_8 = coeffrP3_8(1);
P3slopes_g_8 = coeffgP3_8(1); 
P3slopes_b_8 = coeffbP3_8(1);

%Problem 3 Part 9
figure;
plot(sphere(:,1),sphere(:,2)./max(sphere(:,2)),'k');
hold on;
plot(red(:,1),red(:,2)./max(red(:,2)),'r');
plot(green(:,1),green(:,2)./max(green(:,2)),'g');
plot(blue(:,1),blue(:,2)./max(blue(:,2)),'b');
hold off;

% Get wavelength values
wavelengths = red(:,1);

% Calculate spectral response by multiplying normalized profiles by peak responsivity
spectral_response_red = P3slopes_r_8 * red(:,2);
spectral_response_green = P3slopes_g_8 * green(:,2);
spectral_response_blue = P3slopes_b_8 * blue(:,2);

% Create the spectral response plot
figure;
plot(wavelengths, spectral_response_red, 'r-', 'LineWidth', 2);
hold on;
plot(wavelengths, spectral_response_green, 'g-', 'LineWidth', 2);
plot(wavelengths, spectral_response_blue, 'b-', 'LineWidth', 2);
hold off;

% Add labels and title
xlabel('Wavelength (μm)');
ylabel('Spectral Response (e-/photon)');
title('Responsitivity - Mastcam-Z Spectral Response');
legend('Red Filter', 'Green Filter', 'Blue Filter');
grid on;
%% 
%IGNORE
%%%%%%%%%%
for i=1:numel(f)
    info=pds_label_parse_v3(f(i).name);
    tint(i)=info.instrument_state_parms.exposureduration;
    flux(i)=info.derived_image_parms.sphereflux;
    elf(i)=info.instrument_state_parms.focallength;
end  
uflux=unique(flux);
utint=unique(tint);
%uflux=[2.0110,3.0010,4.0190,6.0860,8.0670,10.0230]
%uflux read from recording, thanks prof!
%utint=[0,3,4,6,10,14,22,40,60]
%unique time of integration also read from recording, thanks!

% Create arrays to store results for each combination of flux and time
meanResponseValues = zeros(length(uflux), length(utint));
readNoiseValues = zeros(length(uflux), length(utint));

for p=1:length(uflux)
    for q=1:length(utint)
        ind1=find(flux==uflux(p)&tint==q);
         % Skip if no image files match the combination of p and q
         % Just to prevent a crash lol
        if isempty(ind1)
            meanResponseValues(p,q) = NaN;
            readNoiseValues(p,q) = NaN;
            continue;
        end
        %utint=unique(tint(ind1));
        %img=read_isis(f(ind1(1)).name);
        %figure
        %imagesc(img',[100,140])
        %colormap jet;
        %colorbar;
        temp_arr=zeros(1648,1200,length(ind1));
        responseArray=[];
        for i=1:length(ind1)
            img2=read_isis(f(ind1(i)).name);
            temp_arr(:,:,i)=img2;
            responseArray(end+1) = mean(img2(:));
        end
        temp_avg=mean(temp_arr,3);
        imagesc(temp_avg,[100,140]);
        %temp=temp_avg([-100:100]+824,[-100:100]+600);
        %temp=temp_avg(724:924,500:700);
        stdArray = [];
        for i=2:length(ind1)
            temp_diff=temp_arr(:,:,i)-temp_arr(:,:,1);
            temp_diff_new=temp_diff(724:924,500:700);
            stdArray(end+1) = sqrt(std(temp_diff_new(:)).^2./2)
        end
        Mean_Response_Time = mean(responseArray)
        Read_Noise = mean(stdArray)

        % Save unique Mean_Response_Time and Read_Noise in result arrays
        meanResponseValues(p,q) = Mean_Response_Time;
        readNoiseValues(p,q) = Read_Noise;
    end
end
% Find index of tint=0 in utint array
zeroTintIdx = find(utint == 0);

% Create a new array for bias-calibrated values
calibratedResponseValues = meanResponseValues;

% For each flux level, subtract its bias value from all integration times
for p=1:length(uflux)
        % Extract bias value for this flux level
        biasValue = meanResponseValues(p,zeroTintIdx);
        
        % Subtract bias from all non-zero integration times for this flux
        for q=1:length(utint)
            if utint(q) ~= 0 && ~isnan(meanResponseValues(p,q))
                calibratedResponseValues(p,q) = meanResponseValues(p,q) - biasValue;
            end
        end
end

figure;
hold on;

for p = 1:length(uflux)
    % Get valid data points (including utint=0)
    validIdx = find(~isnan(calibratedResponseValues(p,:)) & ~isnan(readNoiseValues(p,:)));
    
    if ~isempty(validIdx)
        % Plot this flux level
        plot(calibratedResponseValues(p, validIdx), readNoiseValues(p, validIdx), 'o-');
    end
end

hold off;
%imagesc(temp_diff_new)
%colorbar

%sqrt(std(temp_diff2(:)).^2./2)

%temp_diff=temp_arr(:,:,2)-temp_arr(:,:,1);
%temp_diff2=temp_diff(724:924,500:700);
%imagesc(temp_diff2)
%colorbar
%sqrt(std(temp_diff2(:)).^2./2)
%%%