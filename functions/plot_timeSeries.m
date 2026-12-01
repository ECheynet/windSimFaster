function plot_timeSeries(t,u_corr,v_corr,w_corr)

meanU = squeeze(mean(u_corr));
stdRef4 = 4.*std(u_corr(:));

[~, indEnd] = min(abs(t-300));
clf;close all;
figure
tiledlayout(3,1,'TileSpacing','tight')

nexttile
plot(t(1:indEnd),squeeze(u_corr(1:indEnd,1,1:2:6)))
ylabel('u (m s^{-1})')
grid on; 
xlim([0 300])
ylim([-stdRef4 stdRef4]+min(meanU(:)))

nexttile
plot(t(1:indEnd),squeeze(v_corr(1:indEnd,1,1:2:6)))
ylabel('v (m s^{-1})')
grid on; 
xlim([0 300])
ylim([-stdRef4 stdRef4])

nexttile
plot(t(1:indEnd),squeeze(w_corr(1:indEnd,1,1:2:6)))
ylabel('w (m s^{-1})')
xlabel('time (s)')
grid on; 
xlim([0 300])
ylim([-stdRef4 stdRef4])

set(gcf, 'color', 'w'); % Set figure background color
set(findall(gcf, '-property',...
    'FontSize'), 'FontSize', 14, 'FontName', 'Times'); % Set font properties
end