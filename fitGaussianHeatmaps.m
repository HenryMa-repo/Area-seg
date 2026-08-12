function results = fitGaussianHeatmaps(data, xc, yc, stimsize, plotFlag,data_folder)
% FITGAUSSIANHEATMAPS  Fit 2D Gaussians to a stack of heatmaps and visualize
%   results = fitGaussianHeatmaps(data, xc, yc, stimsize)
%   results = fitGaussianHeatmaps(..., plotFlag)
%
% Inputs:
%   data     - N×Y×X array of heatmaps
%   xc       - 1×X vector of x-coordinates for columns
%   yc       - 1×Y vector of y-coordinates for rows
%   stimsize - scalar for square stimulus extent
%   plotFlag - (optional) if 1, plot the fitted surfaces (default: 0)
%
% Output:
%   results  - struct with fields:
%                 center  = N×2 array of [x0, y0]
%                 size    = N×2 array of [r95_x, r95_y]
%                 rsquare = N×1 R^2 values
%                 params  = N×6 fitted parameters [amp, x0, y0, sx, sy, offset]

if nargin < 5 || plotFlag ~= 1
    doPlot = false;
else
    doPlot = true;
end

[N, Y, X] = size(data);
[XG, YG]   = meshgrid(xc, yc);
xy          = [XG(:), YG(:)];

% Preallocate
results.center  = zeros(N,2);
results.size    = zeros(N,2);
results.rsquare = zeros(N,1);
results.params  = zeros(N,6);

gauss2d = @(p,xy) p(1).*exp(-(((xy(:,1)-p(2)).^2)/(2*p(4)^2) + ((xy(:,2)-p(3)).^2)/(2*p(5)^2))) + p(6);
opts = optimoptions('lsqcurvefit','Display','off','TolFun',1e-6);
eps  = 1e-3;

for k = 1:N
    Z  = squeeze(data(k,:,:));
    zv = Z(:);
    total = sum(zv);
    if total == 0
        results.center(k,:) = [NaN,NaN];
        results.size(k,:)   = [NaN,NaN];
        results.rsquare(k)  = NaN;
        results.params(k,:) = NaN(1,6);
        continue;
    end
    % initial guess
    amp0    = max(zv)-min(zv);
    off0    = min(zv);
    x0      = sum(xy(:,1).*zv)/total;
    y0      = sum(xy(:,2).*zv)/total;
    sx0     = max(sqrt(sum((xy(:,1)-x0).^2.*zv)/total),eps);
    sy0     = max(sqrt(sum((xy(:,2)-y0).^2.*zv)/total),eps);
    p0      = [amp0, x0, y0, sx0, sy0, off0];
    lb      = [0,min(xc),min(yc),eps,eps,-Inf];
    ub      = [Inf,max(xc),max(yc),Inf,Inf,Inf];
    try
        [p,~,~,flag] = lsqcurvefit(gauss2d,p0,xy,zv,lb,ub,opts);
    catch
        p = p0; flag=-1;
    end
    if flag<=0, warning('Map %d no converge',k); end
    zfit  = gauss2d(p,xy);
    SSres = sum((zv-zfit).^2);
    SStot = sum((zv-mean(zv)).^2);
    r2    = 1-SSres/SStot;
    % correct variance
    varK  = stimsize^2/12;
    sxr   = sqrt(max(p(4)^2-varK,0));
    syr   = sqrt(max(p(5)^2-varK,0));
    sx    = max(sxr,stimsize/2);
    sy    = max(syr,stimsize/2);
    r95   = 2*1.96*[sx,sy];
    results.center(k,:) = [p(2),p(3)];
    results.size(k,:)   = r95;
    results.rsquare(k)  = r2;
    results.params(k,:) = p;
end

if doPlot
    good = find(results.rsquare>0.75);
    if ~isempty(good)
        figure;
        nc = ceil(sqrt(numel(good)));
        nr = ceil(numel(good)/nc);
        colormap parula;
        for i = 1:numel(good)
            k = good(i);
            Z  = squeeze(data(k,:,:));
            p  = results.params(k,:);
            zf = reshape(gauss2d(p,xy),Y,X);
            subplot(nr,nc,i);
            surf(XG,YG,zeros(size(Z)),Z,'EdgeColor','none'); hold on;
            surf(XG,YG,zf,'EdgeColor','none'); hold off;
            view(3);
        end
        saveas(gcf, [data_folder,'userorder_RF_fitting'], 'png');
    end
end
end
