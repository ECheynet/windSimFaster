clearvars; close all; clc;
addpath ./functions

%% Time and frequency definitions
fs = 2;
[t,f] = getSamplingPara(12,fs);
f = f(:);
N = numel(t);
Nreal = 10;

%% Grid definition
Nyy = 20;
Nzz = 20;

y = linspace(-100,100,Nyy);
z = linspace(10,280,Nzz);

[Y,Z] = meshgrid(y,z);
M = numel(Z);

%% Mean wind speed profile
u_star = 0.8;
kappa = 0.4;
z0 = 0.01;

meanU = u_star/kappa.*log(Z./z0);

%% Target velocity spectra
Su = zeros(numel(f),M);
Sv = Su;
Sw = Su;

for ii = 1:M
    [Su(:,ii),Sv(:,ii),Sw(:,ii)] = ...
        KaimalModel(meanU(ii),Z(ii),f,u_star);
end

S = {Su,Sv,Sw};

%% Coherence parameters
Cy = [10,10,5];
Cz = [12,12,6];

coherenceModel = 'davenport';

%% Parameters for statistical estimates
Nf = round(N/8);
Ncoh = round(N/12);

[~,indZ] = min(abs(z-200));

distTarget = [25,50,75,100];
Ntarget = numel(distTarget);

[~,iy] = min(abs(abs(y(:)-y(1))-distTarget),[],1);
[~,iz] = min(abs(abs(z(:)-z(1))-distTarget),[],1);

%% Initialization
meanSim = zeros(Nzz,1);
varSim = zeros(Nzz,3);
psdSim = zeros(floor(Nf/2)+1,3);

cohY = zeros(floor(Ncoh/2)+1,Ntarget);
cohZ = zeros(size(cohY));

%% Ensemble averaging
rng(1)
tic

for ir = 1:Nreal

    fprintf('Realization %d/%d\n',ir,Nreal);

    for ic = 1:3

        X = WindSimFasterV2(Y,Z,meanU(:),Cy(ic),Cz(ic),...
            f,S{ic},'cohmodel',coherenceModel);

        X = reshape(X,[N,Nzz,Nyy]);

        % Mean wind velocity and co-coherence
        if ic == 1

            X = X + reshape(meanU,[1,Nzz,Nyy]);

            meanSim = meanSim + squeeze(mean(X(:,:,1),1))'/Nreal;

            for ii = 1:Ntarget

                [cy,~,freq] = coherence(X(:,1,1),X(:,1,iy(ii)),...
                    Ncoh,round(Ncoh/2),Ncoh,fs);

                [cz,~,~] = coherence(X(:,1,1),X(:,iz(ii),1),...
                    Ncoh,round(Ncoh/2),Ncoh,fs);

                cohY(:,ii) = cohY(:,ii) + cy/Nreal;
                cohZ(:,ii) = cohZ(:,ii) + cz/Nreal;

            end
        end

        varSim(:,ic) = varSim(:,ic) + reshape(mean(var(X,1,1),3),[],1)/Nreal;

        % Power spectral density
        [P,fPSD] = pwelch(detrend(X(:,indZ,1)),...
            Nf,round(Nf/2),Nf,fs);

        psdSim(:,ic) = psdSim(:,ic) + P/Nreal;

    end
end

toc

%% Mean wind speed profile
figure
plot(meanSim,z,'ko','markerfacecolor','r'); hold on
plot(meanU(:,1),z,'b','linewidth',1.5)

xlabel('Mean wind speed (m s^{-1})')
ylabel('Height above ground (m)')
legend('Simulated','Target','location','best')
grid on; box on; axis tight

%% Variance profiles
df = f(1);

varTarget = df.*[sum(Su(:,1:Nzz),1)',...
                 sum(Sv(:,1:Nzz),1)',...
                 sum(Sw(:,1:Nzz),1)'];

comp = {'u','v','w'};

figure
tiledlayout(1,3,'TileSpacing','tight')

for ic = 1:3

    nexttile

    plot(varSim(:,ic),z,'ko','markerfacecolor','r'); hold on
    plot(varTarget(:,ic),z,'b','linewidth',1.5)

    xlabel(['\sigma_',comp{ic},'^2 (m^2 s^{-2})'])
    title(comp{ic})

    if ic == 1
        ylabel('Height above ground (m)')
    else
        set(gca,'yticklabels',[])
    end

    if ic == 2
        legend('Simulated','Target','location','northoutside',...
            'Orientation','horizontal')
    end

    grid on; box on
    ylim([0,max(z)])
    xlim([0 3])

end

%% Power spectral densities
fr = f.*z(indZ)./meanU(indZ,1);
frPSD = fPSD.*z(indZ)./meanU(indZ,1);

colors = {'b','r','c'};
p = gobjects(3,1);

figure
hold on; box on

for ic = 1:3

    p(ic) = loglog(frPSD,fPSD.*psdSim(:,ic)./u_star^2,...
        colors{ic},'linewidth',1.2);

    loglog(fr,f.*S{ic}(:,indZ)./u_star^2,...
        'k','linewidth',1.5);

end

set(gca,'XScale','log','YScale','log')

xlabel('fz/U')
ylabel('fS_i/u_*^2')
legend(p,comp,'location','best')
xlim([frPSD(2),frPSD(end)])
grid on

%% Coherence along the y direction
figure
tiledlayout(2,2,'TileSpacing','tight')

for ii = 1:Ntarget

    dy = abs(y(iy(ii))-y(1));
    Ucoh = meanU(1,1);

    k = 2*pi*freq./Ucoh;
    cohTarget = exp(-Cy(1).*dy.*freq./Ucoh);

    nexttile

    semilogx(k,cohY(:,ii),'ko','markerfacecolor','y'); hold on
    plot(k,cohTarget,'k','linewidth',1.5)

    legend(sprintf('dy = %.1f m',dy),'Target',...
        'location','southwest')

    ylabel('Co-coherence')

    if ii>2, xlabel('k (m^{-1})'); end

    xlim([k(2),0.12])
    ylim([-0.3,1])
    grid on; box on

end

%% Coherence along the z direction
figure
tiledlayout(2,2,'TileSpacing','tight')

for ii = 1:Ntarget

    dz = abs(z(iz(ii))-z(1));
    Ucoh = 0.5*(meanU(1,1)+meanU(iz(ii),1));

    k = 2*pi*freq./Ucoh;
    cohTarget = exp(-Cz(1).*dz.*freq./Ucoh);

    nexttile

    semilogx(k,cohZ(:,ii),'ko','markerfacecolor','y'); hold on
    plot(k,cohTarget,'k','linewidth',1.5)

    legend(sprintf('dz = %.1f m',dz),'Target',...
        'location','southwest')

    ylabel('Co-coherence')

    if ii>2, xlabel('k (m^{-1})'); end

    xlim([k(2),0.12])
    ylim([-0.3,1])
    grid on; box on

end

%% Figure formatting
set(findall(groot,'Type','figure'),'Color','w')
set(findall(groot,'Type','axes'),'FontSize',14,'FontName','Times')