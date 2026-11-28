%% CircularPlate.m -- Chladni figures on a free-edge circular plate, center drive
%   lap(W) + (k + i*gamma)^2 W = -delta(r),   dW/dr = 0 at r = R
% with Bessel modes J_n(k r) cos(n*theta), free edge J_n'(kR) = 0.
%
% The center screw is modeled as a point force (averaged over the screw head).
% J_n(0) = 0 for every n >= 1, so the center force only drives the n = 0 (ring)
% modes:  W(r) = sum_s a_s J_0(k_s r). Every pattern below is computed at a MEASURED
% lab frequency and labeled with the nearest ring mode.
%
% Light regions in the plot = |W| ~ 0 = where the sand collects.
% Needs circ_roots.m and closest_mode_circle.m in the same folder.
clear; clc; close all

%% 1. Plate properties and frequency -> wave number
% Setting/Calculating our initial variables
E   = 69e9;  nu = 0.33;  rho = 2700;  h = 0.64e-3;   % aluminum
R   = 0.0745;                                        % plate radius [m]
D   = E*h^3/(12*(1 - nu^2));                         % bending stiffness
cf  = sqrt(D/(rho*h));                               % omega = cf*k^2

%% 2. Numerical settings (Sec. 2.7)
% Setting numerical settings so simulation isn't too big
P.N   = 40;                 % ring modes kept (zeros of J_0' = zeros of J_1)
P.Ng  = 500;                % grid points per side
P.gam = 0.01*pi/R;          % damping gamma [1/m]; keeps resonance finite
P.rc  = 0.0026;             % screw head radius [m]

%% 3. Measured frequencies from the lab [Hz]
% Initializing our frequencies that we found when doing the lab
f_lab = [160 780 795 1785 2250 3580];

%% 4. Pattern at each measured frequency
for f = f_lab
    % Finding the response given the respective frequency
    [Wr, r] = circle_response(f, R, cf, P);
    % Finding the closest mode to our response
    M = closest_mode_circle(f, cf, R, 1); 
    
    % Building the cartesian grid
    [X, Y] = meshgrid(linspace(-R, R, P.Ng));

    % Giving each pixe a radius
    Rr   = hypot(X, Y);

    % Mapping the radial profile onto the grid, pixels beyond R are NaNs
    W    = interp1(r, Wr, Rr);  

    % Scaling by our maximum profile
    Wabs = abs(W)/max(abs(Wr));

    % Hiding the screw region
    Wabs(Rr < P.rc) = NaN;    
    
    % Plotting for the respective frequency
    figure;
    imagesc([-R R], [-R R], Wabs, 'AlphaData', ~isnan(Wabs)); axis image xy;
    % Making our zero amplitudes white so the nodal response stands out
    colormap(flipud(gray)); caxis([0 0.15]);         
    title(sprintf('Circle, f = %.0f Hz (nearest driven mode (0,%d), %.0f Hz)', ...
          f, M.s, M.f_pred_Hz));
    xlabel('x [m]'); ylabel('y [m]');
    saveas(gcf, sprintf('circle_pattern_f%dHz.png', round(f)));
end

%% 5. Table for the report 
% Creating the table containing the modes, lab freq, and predicted freq
T = closest_mode_circle(f_lab, cf, R, 1);
disp(T);

%% -------------------------------Functions--------------------------------
function [Wr, r] = circle_response(f, R, cf, P)
    % Calculating the k value
    k  = sqrt(2*pi*f/cf);                            % from omega = cf*k^2
    
    % Calculating the roots of the Bessel Function for each n value
    jp = circ_roots(0, P.N);                         
    
    % Warning that makes sure we dont have too small of a max n
    if jp(1, P.N)/R < 2*k
        warning('N = %d may be too small for k = %.1f 1/m. Increase N.', P.N, k);
    end

    % Calculating the ring wave number, its 0 for 0x0 mode
    kj = [0, jp(1, :)]/R;                            
    
    % Finite screw: average the point force over a disk of radius rc.
    xd = kj*P.rc;
    Fd = ones(size(xd));  nz = xd > 0;
    Fd(nz) = 2*besselj(1, xd(nz))./xd(nz);
    
    % Calculating the coefficients where:
    % <delta, phi_s> = J_0(0)*Fd = Fd;  <phi_s, phi_s> = pi R^2 J_0(j'_s)^2
    nrm = pi*R^2*besselj(0, kj*R).^2;
    a   = Fd ./ (nrm .* (kj.^2 - (k + 1i*P.gam)^2)); % projection coefficients
    
    % Setting the radius values we will evaluate
    r  = linspace(0, R, P.Ng);

    % Finding the solution
    Wr = besselj(0, r(:)*kj) * a(:);                 % W(r)
end

function jp = circ_roots(nmax, smax)
    %CIRC_ROOTS  Positive zeros of J_n'(x) for free-edge circular-plate modes.
    %   jp = circ_roots(nmax, smax) returns jp(n+1, s) = s-th positive zero of
    %   J_n'(x), n = 0..nmax, s = 1..smax. For n = 0 these are the zeros of J_1
    %   (the rigid-body zero at x = 0 is not included).
    
    % Creating a function for the derivative of the Bessel function
    dJ = @(nu, x) 0.5*(besselj(nu-1, x) - besselj(nu+1, x));   % J_n' for any n >= 0
    
    % Pre allocating
    jp = zeros(nmax+1, smax);
    
    % For loop that goes through each mode inputted
    for n = 0:nmax
        % Setting a generous upper bound for the zero search
        xmax = (smax + n/2 + 1)*pi + n;  
    
        % Creating a grid of x values
        xs   = linspace(0.5, xmax, ceil(200*xmax/pi));
    
        % Inputting the grid into the derivative of the Bessel function
        v    = dJ(n, xs);
    
        % Finding the sign changes 
        idx  = find(v(1:end-1).*v(2:end) < 0);
    
        % Error message that lets us know if we didn't find any zeroes
        if numel(idx) < smax
            error('circ_roots:notEnoughRoots', 'Only %d zeros found for n = %d.', numel(idx), n);
        end
    
        % For loop that goes through each zero found and refines them for
        % precision
        for s = 1:smax
            jp(n+1, s) = fzero(@(t) dJ(n, t), [xs(idx(s)), xs(idx(s)+1)]);
        end
    end
end

function T = closest_mode_circle(f_meas, cf, R, nShow)
    %CLOSEST_MODE_CIRCLE  Nearest circular-plate resonances that a center force can drive.
    %   T = closest_mode_circle(f_meas, cf, R)          nearest ring mode for each f
    %   T = closest_mode_circle(f_meas, cf, R, nShow)   nShow candidates per f
    %
    %   f_meas : measured frequency or vector of frequencies [Hz]
    %   cf     : sqrt(D/(rho*h)), so f = cf*k^2/(2*pi)
    %   R      : plate radius [m]
    %
    % Model: f_ns = cf*(j'_ns/R)^2/(2*pi), where j'_ns is the s-th positive zero of J_n'.
    % A center force only drives modes that are nonzero at r = 0. Since J_n(0) = 0 for
    % every n >= 1, only the n = 0 (ring) modes are listed. The rigid mode (k = 0) is
    % excluded. Needs circ_roots.m.
    
    if nargin < 4 || isempty(nShow), nShow = 1; end
    
    % Pre allocating the matrix
    rows = [];
    
    % For loop that goes through each of our lab frequencies
    for f = f_meas(:).'
        % Finding the value of the derivative of the Bessel function at our
        % frequency
        xneed = R*sqrt(2*pi*f/cf);
    
        % Setting the max for the roots were going to search
        smax  = ceil(2*xneed/pi) + 3;            
    
        % Calculating the zeros of our Bessel Function
        jp    = circ_roots(0, smax);     
    
        % Setting the index of each root
        s     = (1:smax).';
    
        % Predicting the frequency of our surviving modes
        fpred = cf*(jp(1, :).'/R).^2/(2*pi);
    
        % Finding the error between the predicted frequency and lab frequency
        err   = 100*(fpred - f)/f;
    
    
        % Sorting by the smallest error
        [~, idx] = sort(abs(err));
        idx = idx(1:min(nShow, numel(idx)));
        
        % Appending the matrix such that we are only left with one candidate
        % per lab frequency
        rows = [rows; repmat(f, numel(idx), 1), zeros(numel(idx), 1), s(idx), fpred(idx), err(idx)]; %#ok<AGROW>
    end
    
    % Outputing the final table
    T = array2table(rows, 'VariableNames', {'f_meas_Hz', 'n', 's', 'f_pred_Hz', 'error_pct'});
end

