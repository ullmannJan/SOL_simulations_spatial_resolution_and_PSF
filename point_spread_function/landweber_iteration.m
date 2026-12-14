
function out = landweber_iteration(X,Y,F_in,R_in,opt)

% LANDWEBER_ITERATION
%
% Solve the inverse problem:
%
%       F = R .* G
%
% Iteratively determine G using:
%
%       f1 = conj(R).*(R.*G-F)
%       G  = G-omega*f1
%
% The reconstruction is performed in Fourier space.
%
% INPUTS:
%   X,Y       Spatial coordinates
%   F_in      Measured/ideal signal in real space
%   R_in      Reference signal in real space
%   opt       Optional parameters:
%
%       opt.G             Initial guess for G (real space)
%       opt.omega         Initial iteration step size
%       opt.N             Maximum number of iterations
%       opt.plot          Figure number (0 = no plot)
%
%       opt.tolResidual   Target relative residual
%       opt.tolChange     Minimum relative improvement
%       opt.patience      Number of consecutive iterations
%                         with insufficient improvement
%
%       opt.omegaIncrease Factor for increasing omega
%       opt.omegaDecrease Factor for decreasing omega
%       opt.maxOmega      Maximum allowed omega
%
% OUTPUTS:
%   out.G               Best G in Fourier space
%   out.G_final         Final G in Fourier space
%   out.Gshape          Best G in real space
%   out.Rconv           Reconstructed signal in Fourier space
%   out.ConvolutedSignal Reconstructed signal in real space
%   out.deviation       Relative L2 residual vs iteration
%   out.relativeChange  Relative improvement vs iteration
%   out.devMin          Minimum relative residual
%   out.devFinal        Final relative residual
%   out.iterations      Number of iterations
%   out.omegaHistory    Evolution of omega
%   out.kx,out.ky       Spatial frequency coordinates
%
% ------------------------------------------------------------

%% Process input parameters

dim = size(F_in);

F = fftshift(fft2(F_in));
R = fftshift(fft2(R_in));

% Correct adjoint for element-wise multiplication
R_star = conj(R);

% Initial guess
try
    G_start = opt.G;
catch
    G_start = zeros(dim);
end

% Initial step size
try
    omega = opt.omega;
catch
    omega = 1e-9;
end

% Maximum number of iterations
try
    N = opt.N;
catch
    N = 100000;
end

% Plot figure
try
    pl = opt.plot;
catch
    pl = 0;
end

% Target relative residual
try
    tolResidual = opt.precMin;
catch
    tolResidual = 1e-3;
end

% Minimum relative improvement
try
    tolChange = opt.tolChange;
catch
    tolChange = 1e-7;
end

% Number of consecutive iterations with insufficient improvement
try
    patience = opt.patience;
catch
    patience = 20;
end

% Adaptive omega parameters
try
    omegaIncrease = opt.omegaIncrease;
catch
    omegaIncrease = 1.1;
end

try
    omegaDecrease = opt.omegaDecrease;
catch
    omegaDecrease = 0.5;
end

% Maximum omega
% Conservative stability bound for the gradient update
omegaStableMax = 1/max(abs(R(:)).^2);

try
    maxOmega = min(opt.maxOmega,omegaStableMax);
catch
    maxOmega = omegaStableMax;
end

omega = min(omega,maxOmega);

%% Define k-space

Ny = dim(1);
Nx = dim(2);

dx = X(2)-X(1);
dy = Y(2,1)-Y(1,1);

if mod(Nx,2) == 0
    space_freq_x = (2*pi/(Nx*dx)) * ...
        (-Nx/2:Nx/2-1);
else
    space_freq_x = (2*pi/(Nx*dx)) * ...
        (-(Nx-1)/2:(Nx-1)/2);
end

if mod(Ny,2) == 0
    space_freq_y = (2*pi/(Ny*dy)) * ...
        (-Ny/2:Ny/2-1);
else
    space_freq_y = (2*pi/(Ny*dy)) * ...
        (-(Ny-1)/2:(Ny-1)/2);
end

[kx,ky] = meshgrid(space_freq_x,space_freq_y);

%% Initialize iteration

G_temp = G_start;

G_out = G_temp;

deviation = zeros(N,1);
relativeChange = zeros(N,1);
omegaHistory = zeros(N,1);

devMin = inf;
stableCount = 0;

kk = 0;

% Norm of measured signal
normF = norm(F(:),2);

if normF == 0
    error('The input signal F_in has zero norm.');
end

% Plot update interval
plotInterval = max(1,floor(N/100));

%% Landweber iteration

while kk < N

    kk = kk+1;

    % --------------------------------------------------------
    % Calculate gradient
    % --------------------------------------------------------

    f1 = R_star.*(R.*G_temp-F);

    % --------------------------------------------------------
    % Update G
    % --------------------------------------------------------

    G_new = G_temp-omega.*f1;

    % --------------------------------------------------------
    % Calculate relative residual AFTER update
    % --------------------------------------------------------

    residual = F-R.*G_new;

    dev_temp = norm(residual(:),2)/normF;

    deviation(kk) = dev_temp;

    omegaHistory(kk) = omega;

    % --------------------------------------------------------
    % Track best reconstruction
    % --------------------------------------------------------

    if dev_temp < devMin

        devMin = dev_temp;
        G_out = G_new;

    end

    % --------------------------------------------------------
    % Calculate relative improvement
    % --------------------------------------------------------

    if kk > 1

        relativeChange(kk) = ...
            abs(deviation(kk-1)-deviation(kk)) / ...
            max(deviation(kk-1),eps);

        if relativeChange(kk) < tolChange
            stableCount = stableCount+1;
        else
            stableCount = 0;
        end

    end

    % --------------------------------------------------------
    % Adaptive omega adjustment
    % --------------------------------------------------------

    if kk > 1

        if dev_temp < deviation(kk-1)

            % Residual decreased
            if relativeChange(kk) < 0.05
                omega = min(omegaIncrease*omega,maxOmega);
            end

        else

            % Residual increased
            omega = omegaDecrease*omega;

            % Restart from best reconstruction
            G_temp = G_out;

        end

    end

    % --------------------------------------------------------
    % Update G for next iteration
    % --------------------------------------------------------

    G_temp = G_new;

    % --------------------------------------------------------
    % Stopping criteria
    % --------------------------------------------------------

    % Criterion 1: Target residual reached
    if dev_temp <= tolResidual

        fprintf(['Target residual reached at iteration %d. ' ...
            'Residual = %.4e\n'],kk,dev_temp);

        break;

    end

    % Criterion 2: Convergence stagnation
    if stableCount >= patience

        fprintf(['Convergence reached at iteration %d. ' ...
            'Residual = %.4e\n'],kk,dev_temp);

        break;

    end

    % Criterion 3: Maximum iterations
    if kk >= N

        fprintf('Maximum number of iterations reached.\n');

        break;

    end

    % --------------------------------------------------------
    % Plot progress
    % --------------------------------------------------------

    if pl > 0 && ...
            (mod(kk,plotInterval)==0 || kk==1)

        figure(pl);

        semilogy(1:kk,deviation(1:kk),'r.','MarkerSize', 4);

        hold on;
        yline(tolResidual,'b--','Target residual');
        hold off;

        xlabel('Iteration');
        ylabel('Relative L2 residual');

        title('Landweber reconstruction');

        grid on;
        xlim([1 max(N,2)]);

        drawnow;

    end

end

%% Trim arrays

deviation = deviation(1:kk);
relativeChange = relativeChange(1:kk);
omegaHistory = omegaHistory(1:kk);

%% Calculate final outputs using BEST reconstruction

Rconv = G_out.*R;

Convoluted_Signal = ...
    real(ifft2(ifftshift(Rconv)));

G_shape = ...
    fftshift(real(ifft2(ifftshift(G_out))));

%% Calculate final iteration reconstruction

G_final = G_temp;

%% Store outputs

out.G_final = G_final;
out.G = G_out;
out.Gshape = G_shape;

out.kx = kx;
out.ky = ky;

out.Rconv = Rconv;
out.ConvolutedSignal = Convoluted_Signal;

out.deviation = deviation;
out.relativeChange = relativeChange;

out.devMin = devMin;
out.devFinal = deviation(end);

out.iterations = kk;
out.omegaHistory = omegaHistory;

end
