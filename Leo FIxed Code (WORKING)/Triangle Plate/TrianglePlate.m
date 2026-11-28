%% TrianglePlate.m -- Chladni figures on a free-edge equilateral triangle plate, center drive
% lap(W) + (k + i*gamma)^2 W = -delta(x-x0) delta(y-y0),   dW/dn = 0 on the edges
% solved with Lame's modes (each mode is a sum of 6 plane waves).
%
% The center screw is modeled as a point force at the centroid (averaged over the screw head).
% A mode is only driven if it is nonzero at the screw
% m - n is a multiple of 3. Every pattern below is computed at a MEASURED lab
% frequency and labeled with the nearest mode the center force can drive.
% Since reflecting the triangle across its edges tiles the whole plane, we also plot
% the full mirrored pattern in this code
%
% Light regions in the plot = |W| ~ 0 = where the sand collects.
clear; clc; close all

%% 1. Plate properties and frequency -> wave number
% Setting/Calculating our initial variables
E   = 69e9;  nu = 0.33;  rho = 2700;  h = 0.52e-3;   % aluminum (thinner than the others)
H   = 0.1268;                                        % triangle height [m]
L   = 2*H/sqrt(3);                                   % side length [m]
D   = E*h^3/(12*(1 - nu^2));                         % bending stiffness
cf  = sqrt(D/(rho*h));                               % omega = cf*k^2

%% 2. Numerical settings
% Setting numerical settings so simulation isn't too big
P.Ng  = 1000;               % grid points per side (bigger window for the mirrored copies)
P.gam = 0.01*pi/L;          % damping gamma [1/m]; keeps resonance finite
P.x0  = L/2;  P.y0 = H/3;   % center drive (centroid)
P.rc  = 0.0026;             % screw head radius [m]

%% 3. Measured frequencies from the lab [Hz]
% Initializing our frequencies that we found when doing the lab
f_lab = [230 600 1950 3390 4835];

%% 4. Pattern at each measured frequency
% For loop that goes through each of our frequencies within the lab
for f = f_lab
    % Finding the response given the respective frequency
    [W, x, y, inside] = triangle_response(f, L, cf, P);
    % Finding the closest mode to our response
    M = closest_mode_triangle(f, L, cf, P.x0, P.y0, 1);

    % Taking the magnitude of our complex field, scaled by the max on the plate
    Wabs = abs(W)/max(abs(W(inside)));
    % Creating the coordinate grid
    [Xg, Yg] = meshgrid(x, y);
    Wabs(hypot(Xg - P.x0, Yg - P.y0) < P.rc) = NaN;      % hide the screw region

    % Corners of the plate for the outline
    xt = [0, L, L/2, 0];  yt = [0, 0, H, 0];

    % Plotting the full mirrored pattern
    figure;
    imagesc(x, y, Wabs, 'AlphaData', ~isnan(Wabs)); axis image xy;
    % Making our zero amplitudes white so the nodal response stands out
    colormap(flipud(gray)); caxis([0 0.15]);
    % Drawing the real plate on top in red
    hold on; plot(xt, yt, 'r-', 'LineWidth', 1.5); hold off;
    title(sprintf('Triangle (mirrored), f = %.0f Hz (nearest driven mode (%d,%d), %.0f Hz)', ...
          f, M.m, M.n, M.f_pred_Hz));
    xlabel('x [m]'); ylabel('y [m]');
    saveas(gcf, sprintf('triangle_full_pattern_f%dHz.png', round(f)));

    % Hiding everything off the plate
    Wtri = Wabs;  Wtri(~inside) = NaN;

    % Plotting just the plate
    figure;
    imagesc(x, y, Wtri, 'AlphaData', ~isnan(Wtri)); axis image xy;
    colormap(flipud(gray)); caxis([0 0.15]);
    % Zooming in on the plate
    xlim([0 L]); ylim([0 H]);
    title(sprintf('Triangle, f = %.0f Hz (nearest driven mode (%d,%d), %.0f Hz)', ...
          f, M.m, M.n, M.f_pred_Hz));
    xlabel('x [m]'); ylabel('y [m]');
    saveas(gcf, sprintf('triangle_pattern_f%dHz.png', round(f)));
end

%% 5. Final Table
% Creating the table containing the modes, lab freq, and predicted freq
T = closest_mode_triangle(f_lab, L, cf, P.x0, P.y0, 1);
disp(T);

%% -------------------------------Functions--------------------------------
function [W, x, y, inside] = triangle_response(f, L, cf, P)

    k  = sqrt(2*pi*f/cf);                            % from omega = cf*k^2

    % Smallest wave number of the lattice
    k1 = 4*pi/(3*L);

    % Setting how many modes we keep (enough to pass 2k)
    N  = ceil(2.5*k/k1) + 5;

    % Initializing the coordinate scheme, wide enough to hold the mirrored copies
    x = linspace(P.x0 - 1.25*L, P.x0 + 1.25*L, P.Ng);
    y = linspace(P.y0 - 1.25*L, P.y0 + 1.25*L, P.Ng);
    [X, Y] = meshgrid(x, y);

    % Finding which points are on the plate (above the bottom, below both slanted edges)
    inside = (Y >= 0) & (Y <= sqrt(3)*X) & (Y <= sqrt(3)*(L - X));

    % Area of one grid cell
    dA = (x(2) - x(1))*(y(2) - y(1));

    % Initializing the response
    W = zeros(size(X));

    % Summing over the modes (m >= n, since (n,m) is just the mirror image)
    for m = 0:N
        for n = 0:m
            % Building the mode on the grid and finding its value at the screw
            [phi, kmn] = tri_mode(m, n, k1, X, Y);
            phi0 = tri_mode(m, n, k1, P.x0, P.y0);  % <delta, phi_mn>

            % Skipping the modes the screw cant drive (m - n not a multiple of 3)
            if abs(phi0) < 1e-6, continue; end

            % Finite screw: average the point force over a disk of radius rc
            Fd = 1;
            if kmn > 0, Fd = 2*besselj(1, kmn*P.rc)/(kmn*P.rc); end

            % Calculating our coefficient
            nrm = sum(phi(inside).^2)*dA;            % <phi_mn, phi_mn> over the plate
            A   = Fd*phi0/(nrm*(kmn^2 - (k + 1i*P.gam)^2));   % projection coefficient

            % Adding this mode to the response
            W   = W + A*phi;
        end
    end
end

function [phi, kmn] = tri_mode(m, n, k1, X, Y)
    %TRI_MODE  Lame free-edge mode (m,n) of the equilateral triangle with vertices
    %   (0,0), (L,0), (L/2, sqrt(3)L/2), evaluated at points (X,Y).
    %   The mode is a sum of 6 plane waves: the lattice vector turned by 0, 120 and
    %   240 degrees, plus the same three mirrored across the x axis.
    %   kmn^2 = k1^2 (m^2 + m*n + n^2).

    % Setting our lattice wave vector and its length
    kv  = k1*[m + n/2, n*sqrt(3)/2];
    kmn = norm(kv);

    % Initializing the mode
    phi = zeros(size(X));

    % For loop that goes through the 3 rotations and 2 mirrors (6 waves total)
    for a = [0, 2*pi/3, 4*pi/3]
        for s = [1, -1]
            % Rotating (and mirroring) the wave vector
            kx  = cos(a)*kv(1) - sin(a)*s*kv(2);
            ky  = sin(a)*kv(1) + cos(a)*s*kv(2);
            % Adding the plane wave
            phi = phi + cos(kx*X + ky*Y);
        end
    end
end

function T = closest_mode_triangle(f_meas, L, cf, x0, y0, nShow)
    %CLOSEST_MODE_TRIANGLE  Nearest triangle-plate resonances that a force at (x0,y0) can drive.
    %   T = closest_mode_triangle(f_meas, L, cf, x0, y0)          nearest mode for each f
    %   T = closest_mode_triangle(f_meas, L, cf, x0, y0, nShow)   nShow candidates per f
    %
    %   f_meas : measured frequency or vector of frequencies [Hz]
    %   L      : side length [m]
    %   cf     : sqrt(D/(rho*h)), so f = cf*k^2/(2*pi)
    %   x0, y0 : drive point [m] (L/2, H/3 for the centroid)
    %
    % Model: f_mn = cf*(4*pi/(3L))^2*(m^2 + m*n + n^2)/(2*pi).
    % A mode is driven only if it is nonzero at the screw, which at the centroid keeps
    % only modes with m - n a multiple of 3. Pairs (m,n) and (n,m) are the same mode
    % and are listed once, with m >= n. The rigid mode (0,0) is excluded.

    if nargin < 6 || isempty(nShow), nShow = 1; end

    % Smallest wave number of the lattice
    k1 = 4*pi/(3*L);

    % Pre allocating the matrix
    rows = [];

    % For loop that goes through each of our lab frequencies
    for f = f_meas(:).'
        % Setting the max m for how far we are going to search
        Nmax = ceil(2*sqrt(2*pi*f/cf)/k1) + 2;

        % Pre allocating the list of candidate modes
        cand = [];

        % For loop that goes through each mode (m >= n)
        for m = 0:Nmax
            for n = 0:m
                % Skipping the (0,0) mode
                if m + n == 0, continue; end
                % Skipping the modes the screw cant drive
                if abs(tri_mode(m, n, k1, x0, y0)) < 1e-6, continue; end
                % Saving the mode and its predicted frequency
                cand = [cand; m, n, cf*k1^2*(m^2 + m*n + n^2)/(2*pi)];   %#ok<AGROW>
            end
        end

        % Finding the error between the predicted frequency and lab frequency
        err = 100*(cand(:, 3) - f)/f;

        % Sorting by the smallest error
        [~, idx] = sort(abs(err));
        idx = idx(1:min(nShow, numel(idx)));

        % Appending the matrix such that we are only left with one candidate
        % per lab frequency
        rows = [rows; repmat(f, numel(idx), 1), cand(idx, :), err(idx)]; %#ok<AGROW>
    end

    % Outputting the final table
    T = array2table(rows, 'VariableNames', {'f_meas_Hz', 'm', 'n', 'f_pred_Hz', 'error_pct'});
end
