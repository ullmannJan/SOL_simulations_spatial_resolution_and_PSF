% You have F and R with F = G*R
% Get G = F*R^-1
%
% Iteratively determine G
% by calculating     f1 =R_star*(R*G-F)
% and adjusting G via G = G-omega*f1; 
% 
% Additional inputs ---- opt.
% opt.G is a first guess for G
% opt.omega is the freq to adjust G in each iterative step
% opt.N is the maximum amount of iterations
% opt.plot is an integer to tell whether the progress should be plotted
% zero means no plots nonzero gives the figure number
% opt.precMin define minimum deviation to abort loop
%
% Outputs
% G and Gshape: Convolution in k- and real space
% Rconv and ConvolutedSignal: R*G in k- and real space
% deviation: Tracked deviation from ideal signal
% devMin is the achieved minimum deviation

% V2 update
% -> New: omega adjusts in case the deviation increases
% -> New: deviation is tracked in order to give the G with the smallest deviation
% -> New: G_final is now an output of the final G 
function out = landweber_iteration_v2(X,Y,F_in, R_in, opt)

%omega = 1e7;
%N_tips = 50;
dim = size(F_in);

% Process input values
F = fftshift(fft2((F_in)));
R = fftshift(fft2((R_in)));
R_star = transpose(conj(R));
try G_start = opt.G; %G_start = G_start./max(G_start(:)); % find or define initial convolution signal
catch, G_start = zeros(dim);  end %dimCenter = round(0.5.*dim); G_start(dimCenter(1), dimCenter(2))=1; end
try omega = opt.omega; % find or define initial iteration frequency
catch, omega = 1e-9; end
try N = opt.N; % define max number of iterations
catch, N = 100; end
try pl = opt.plot; % define plot number
catch, pl = 0; end
try precMin = opt.precMin; % define minimum deviation to abort loop
catch, precMin = inf; end



% define k -space
Ny = dim(1); 
Nx = dim(2);
dx = X(2)-X(1); %Nx*50e-9;%points times m pixel size
dy = Y(:, 2)-Y(:, 1);%Ny*50e-9;%points times m
dy = dy(1);
if mod(Nx, 2) == 0
    % Even N case
    space_freq_x = (2*pi/(Nx*dx)) * (-Nx/2:Nx/2-1); 
else
    space_freq_x = (2*pi/(Nx*dx)) * (-(Nx-1)/2 : (Nx-1)/2);
end

if mod(Ny, 2) == 0
    % Even N case
    space_freq_y = (2*pi/(Ny*dy)) * (-Ny/2:Ny/2-1); 
else
    space_freq_y = (2*pi/(Ny*dy)) * (-(Ny-1)/2 : (Ny-1)/2);
end
[kx,ky] = meshgrid(space_freq_x,space_freq_y);
%k = sqrt(kx.^2 + ky.^2);



%G_history = cell(N,1); % Evolution of the convolution signal
deviation = zeros(N,1); % sum of the difference signal for each iter step

 kkIntArray = floor(linspace(1,N,100));
 kkInt = 1;

G_temp = G_start;%fftshift(fft2((G_start))); %
G_out = G_temp;   % <-- ADD THIS LINE
% prec_min = Inf;
% plotYval = 0;
diff_temp=0;
kk = 0;
cond = true;
while cond == true 
    kk = kk+1; % Run a for loop with a stop condition

    f1 =R_star.*(R.*G_temp-F);
    G_temp = G_temp-omega.*f1; 

    %
    dev_temp = sum(abs(f1(:))); % find deviation of your signal
    %G_history{kk} = G_temp; % track G evoution

    % if deviation(kk) < prec_min % update index with highest precission
    %    prec_min = deviation(kk);
    % end

% Update frequency value in order to force the deviation to decrease
deviation(kk)  = dev_temp;
% diff_temp = (deviation(kk-1)-dev_temp)./deviation(kk-1);
% if kk > 1
% 
%     if diff_temp < deviation(kk-1)
%         G_out = G_temp;
%         %omega = 1.1*omega;
%         if diff_temp  < 0.01 
%             omega = 1.2*omega;
%         end
%     elseif dev_temp == deviation(kk-1)
%         omega = 10*omega;
%     else
%         omega = 0.2*omega;
%     end
% 
% end
if kk > 1

    if dev_temp < deviation(kk-1)
        G_out = G_temp;
        %omega = 1.1*omega;
        diff_temp = (deviation(kk-1)-dev_temp)./deviation(kk-1);
        if diff_temp  < 0.05 
            omega = 1.2*omega;
        end
    % elseif dev_temp == deviation(kk-1)
    %     omega = 10*omega;
    else
        omega = 0.2*omega;
    end

end

% Define stop conditions ---------------------------------
    if dev_temp <= precMin
        cond = false;
    end

    if kk == N % Stop iteration after reaching N
      cond = false; 
    end % kk  

% ----------------- Start Plots -------------------------
    if pl > 0      
        if kk == kkIntArray(kkInt)
           kkInt = kkInt+1;
        % figure(1)
        % plot(1:kk, deviation(1:kk),'.r');title('Find G=F*R^{-1}');
        % hold on
        % yline(0, 'b--')
        % hold off
        figure(pl)
        semilogy(kkIntArray(1:kkInt-1), deviation(kkIntArray(1:kkInt-1)),'.r');title('Find G=F*R^{-1}');
        hold on
        semilogy(1:N, precMin.*ones(1,N), 'b--' );
        hold off
        grid on
        xlim([0 N]);
        end
        %addToolbarExplorationButtons(gcf)
    end % if pl
% ----------------- End Plots -------------------------

end % while

G_final = G_temp;

Rconv = G_out.*R;
Convoluted_Signal = real(ifft2(ifftshift(Rconv)));
G_shape = fftshift(real(ifft2(ifftshift(G_out))));
%G_shape = real(ifft2(ifftshift(G_out)));
out.G_final = G_final;
out.G = G_out;
out.Gshape = G_shape;
out.kx = kx;
out.ky = ky;
out.Rconv = Rconv;
out.ConvolutedSignal = Convoluted_Signal;
out.deviation = deviation;
out.devFinal = deviation(kk);

end % function


function clims = cLimMax(map)

maxMap = max(map(:));
minMap = min(map(:));

absMin = abs(minMap);

if maxMap > absMin
    clims = [-maxMap maxMap];
else
    clims = [minMap, -minMap];
end

end

