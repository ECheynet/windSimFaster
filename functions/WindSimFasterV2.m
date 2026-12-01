function speed=WindSimFasterV2(Y,Z,U,Cy,Cz,f,S,varargin)
%WINDSIMFASTERV2 Generate one spatially correlated turbulence component.
% f=(1:N/2)'*fs/N, including Nyquist.
% S has one row per frequency and either one or numel(Y) columns.
% If Cholesky fails, Higham's (2002) nearest-correlation-matrix method
% replaces the coherence matrix by its nearest positive-semidefinite
% matrix with unit diagonal (unweighted Frobenius norm).

p=inputParser;
p.CaseSensitive=false;
p.addParameter('cohmodel','Vogt');
p.addParameter('Uhub',10); % Only for IEC coherence
p.addParameter('z_hub',170); % Only for IEC coherence
p.parse(varargin{:});

f=f(:);
Nfreq=numel(f);
fs=2*f(end);
dt = 1/fs;
M=numel(Y);
if isvector(S), S=S(:)'; end
if ismatrix(S)
    if size(S,1)>size(S,2)
        S = S';
    end
end

if size(S,2)~=Nfreq, error('Dimension inconsistent');
end


dy=abs(Y(:)-Y(:)');
dz=abs(Z(:)-Z(:)');
zavg=0.5*(Z(:)+Z(:)');
meanU=0.5*(U(:)+U(:)');

switch lower(p.Results.cohmodel)
    case 'vogt'
        ay=Cy(1)*dy.*exp(Cy(2)*dy./zavg);
        az=Cz(1)*dz.*exp(Cz(2)*dz./zavg);
        decay=hypot(ay,az)./meanU;
        offset=hypot(Cy(3)*dy,Cz(3)*dz)./zavg;
        coherence=@(freq) exp(-decay*freq-offset);
    case 'davenport'
        decay=hypot(Cy(1)*dy,Cz(1)*dz)./meanU;
        coherence=@(freq) exp(-decay*freq);
    case 'iec'
        distance=hypot(dy,dz);
        Lc=8.1*0.7*min(60,p.Results.z_hub);
        a=(distance/p.Results.Uhub).^2;
        b=(0.12*distance/Lc).^2;
        coherence=@(freq) exp(-12*sqrt(a*freq^2+b));
    otherwise
        error('Unknown coherence model.')
end

A = zeros(Nfreq,M);
for ii=1:Nfreq
    randPhase = rand(M,1); % set random phase
    cohU=coherence(f(ii));
    Scoh = sqrt(S(:,ii)*S(:,ii)').*cohU;
    [C,pchol] = chol(Scoh,'lower');

    if pchol~=0
        % Higham (2002): find the nearest valid correlation matrix.
        % Unit diagonal retains the prescribed one-point PSD in C*C'.
        cohU = nearestCorrelationHigham(cohU);
        [V,D] = eig((cohU+cohU')/2);
        R = V*diag(sqrt(max(real(diag(D)),0)));
        % Remove residual roundoff from the final factor and keep diag(R*R')=1.
        R = R ./ sqrt(sum(abs(R).^2,2));
        C = sqrt(S(:,ii)).*R;
    end

    % A(ii,:)= C*exp(1i*2*pi*randPhase);
    q = C*exp(1i*2*pi*randPhase);
    A(ii,:) = q;
    % Keep the correlated phases, but impose the target amplitudes.
    % NOTE: This preserves Fourier-bin PSD exactly, but alters coherence.
    % A(ii,:) = (sqrt(S(:,ii)).*exp(1i*angle(q))).';
end

sgn = 2*(real(A(end,:)) >= 0)-1;
A(end,:) = sqrt(2*S(:,end))'.*sgn;
Nu = [zeros(1,M);A(1:Nfreq-1,:) ; real(A(Nfreq,:)); conj(flipud(A(1:Nfreq-1,:)))];
speed=real(ifft(Nu,'symmetric').*sqrt(Nfreq./(dt)));
end

function Y = nearestCorrelationHigham(A)
%NEARESTCORRELATIONHIGHAM Nearest PSD matrix with unit diagonal.
% Higham (2002), IMA J. Numer. Anal., 22, 329-343.
% Alternating projections with Dykstra's correction minimize ||Y-A||_F.
% Project onto the PSD cone, then onto the unit-diagonal matrices.
tol = 1e-8;
maxIter = 200;
Y = (A+A')/2;
X = Y;
deltaS = zeros(size(Y));
n = size(Y,1);
for k = 1:maxIter
    Xold = X;
    Yold = Y;
    R = (Y-deltaS);
    R = (R+R')/2;
    [V,D] = eig(R);
    X = V*diag(max(real(diag(D)),0))*V'; % PSD projection
    X = (X+X')/2;
    deltaS = X-R;                       % Dykstra correction
    Y = X;
    Y(1:n+1:end) = 1;                  % Unit-diagonal projection
    err = max([norm(X-Xold,'fro')/norm(X,'fro'), ...
               norm(Y-Yold,'fro')/norm(Y,'fro'), ...
               norm(Y-X,'fro')/norm(Y,'fro')]);
    if err < tol, return; end
end
error('WindSimFasterV2:HighamNoConvergence', ...
    'Higham correction did not converge in %d iterations.',maxIter);
end
