function plotMeanU(u_corr,z,u_star,z0)

kappa = 0.4;
logProfile = @(u_star,z,z0,kappa)  u_star/kappa.*log(z./z0);

figure
plot(squeeze(mean(u_corr(:,:,1))),z,'ko','markerfacecolor','r')
hold on
z1 = logspace(log10(z(1)),log10(z(end)),60);

plot(logProfile(u_star,z1,z0,kappa),z1,'b')

legend('Computed','target','location','best')
xlabel('meanU (m/s)')
ylabel('Height above ground (m)')
set(gcf, 'color', 'w'); % Set figure background color
set(findall(gcf, '-property',...
    'FontSize'), 'FontSize', 14, 'FontName', 'Times'); % Set font properties
grid on; % Enable grid for readability
axis tight; % Tighten axis limits

end