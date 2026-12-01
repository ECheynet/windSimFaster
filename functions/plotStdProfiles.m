function plotStdProfiles(z,v_corr,u_corr,w_corr,f,Su,Sv,Sw)
df = f(1);


sigSim(1,:) = mean(squeeze(std(u_corr,1,1)),2);
sigSim(2,:) = mean(squeeze(std(v_corr,1,1)),2);
sigSim(3,:) = mean(squeeze(std(w_corr,1,1)),2);

Nzz = sqrt(size(Su,2));
sigTarget = sqrt(df.*[sum(Su(:,1:Nzz),1);sum(Sv(:,1:Nzz),1);sum(Sw(:,1:Nzz),1)]);

figure
tiledlayout(1,3,'TileSpacing','tight')
comp = {'u','v','w'};
for ii=1:3
    nexttile
    plot(sigSim(ii,:),z(:),'ko','markerfacecolor','r','linestyle','none','DisplayName','Simulated');hold on
    plot(sigTarget(ii,:),z(:),'b','linewidth',1.5,'DisplayName','Target')
    xlabel(['\sigma_',comp{ii},' (m s^{-1})'])
    if ii==1, ylabel('Height above ground (m)');
    else
        set(gca,'yticklabels',[])
    end
    if ii==2, legend('location','northoutside','Orientation','horizontal'); end
    title(comp{ii});grid on;box on;axis tight;
    xlim([min(sigSim(:))-0.1 max(sigSim(:))+0.1])
    ylim([0 max(z)])
end
set(gcf,'color','w')

set(findall(gcf,'-property','FontSize'),'FontSize',14,'FontName','Times')
end