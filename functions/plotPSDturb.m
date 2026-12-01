function plotPSDturb(Z,u_corr,v_corr,w_corr,u_star,Su,Sv,Sw,f,t)

N = numel(t);
fs = 1/median(diff(t));
[~,indZ]=min(abs(Z(:,1)-200));
meanU = squeeze(mean(u_corr));
Nf = round(N/8); % numbe of points for each segments (50% overlapping)
[Su0,f0]=pwelch(detrend(squeeze(u_corr(:,indZ,1))),Nf,round(Nf/2),Nf,fs);
[Sv0,f0]=pwelch(detrend(squeeze(v_corr(:,indZ,1))),Nf,round(Nf/2),Nf,fs);
[Sw0,f0]=pwelch(detrend(squeeze(w_corr(:,indZ,1))),Nf,round(Nf/2),Nf,fs);
Su0 = f0.*Su0./u_star.^2;
Sv0 = f0.*Sv0./u_star.^2;
Sw0 = f0.*Sw0./u_star.^2;

clear p
fr0 = Z(indZ,1)./meanU(indZ,1).*f0;
fr = Z(indZ,1)./meanU(indZ,1).*f;
coeff = f(:)./u_star.^2;
figure
p(1)=loglog(fr0,Su0,'b');
hold on; box on;
p(2)=loglog(fr0,Sv0,'r');
p(3)=loglog(fr0,Sw0,'c');

loglog(fr,coeff.*Su(:,indZ),'k')
loglog(fr,coeff.*Sv(:,indZ),'k')
loglog(fr,coeff.*Sw(:,indZ),'k')
xlabel('f z / U')
ylabel('fS_i/u^2_* ')
legend(p,'i=u','i=v','i=w')
axis tight
set(gcf,'color','w')
xlim([fr0(2),fr0(end)])

set(gcf,'color','w')

set(findall(gcf,'-property','FontSize'),'FontSize',14,'FontName','Times')

end