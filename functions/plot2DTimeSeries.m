function plot2DTimeSeries(t,z,y,u_corr,v_corr,w_corr)

[~, indEnd] = min(abs(t-450));
n = 257;
cmap_br = interp1([0 0.5 1], [0 0 1; 1 1 1; 1 0 0], linspace(0,1,n));

figure
pos = get(gcf, 'Position');
set(gcf, 'Position', [pos(1), pos(2), pos(3), pos(4) + 200]);
tiledlayout(6,1,"TileSpacing","loose")
nexttile
imagesc(t(1:indEnd),z,squeeze(u_corr(1:indEnd,:,1))');axis xy
ylabel('z (m)')
% xlabel('time (s)')
c = colorbar;colormap(gca,'parula')
ylabel(c,'u (m s^{-1})')
set(gca,'xticklabel',[])
nexttile
imagesc(t(1:indEnd),y,squeeze(u_corr(1:indEnd,1,:))');axis xy
ylabel('y (m)')
c = colorbar;colormap(gca,'parula')
ylabel(c,'u (m s^{-1})')
set(gca,'xticklabel',[])

nexttile
imagesc(t(1:indEnd),z,squeeze(v_corr(1:indEnd,:,1))');axis xy
ylabel('z (m)')
% xlabel('time (s)')
c = colorbar;colormap(gca,cmap_br)
ylabel(c,'v (m s^{-1})')
set(gca,'xticklabel',[])
nexttile
imagesc(t(1:indEnd),y,squeeze(v_corr(1:indEnd,1,:))');axis xy
ylabel('y (m)')
c = colorbar;colormap(gca,cmap_br)
ylabel(c,'v (m s^{-1})')
set(gca,'xticklabel',[])
nexttile
imagesc(t(1:indEnd),z,squeeze(w_corr(1:indEnd,:,1))');axis xy
ylabel('z (m)')
% xlabel('time (s)')
c = colorbar;colormap(gca,cmap_br)
ylabel(c,'w (m s^{-1})')
set(gca,'xticklabel',[])
set(gca,'xticklabel',[])

nexttile
imagesc(t(1:indEnd),y,squeeze(w_corr(1:indEnd,1,:))');axis xy
ylabel('y (m)')
xlabel('time (s)')
c = colorbar;colormap(gca,cmap_br)
ylabel(c,'w (m s^{-1})')



set(gcf,'color','w')
set(findall(gcf, '-property',...
    'FontSize'), 'FontSize', 10, 'FontName', 'Times'); % Set font properties
axis tight; % Tighten axis limits


end