function ax = plotHopFamilies(z, s, omega, colorBy)
% Plot inertial surface-to-surface arcs for one normalized rotation rate.
% z(j,:) = [eccentricity, unsigned transfer angle in radians].
% s(j) = +1 prograde, -1 retrograde. NaN rows are skipped.
% Coordinates are expressed in asteroid radii.
if nargin < 4
    colorBy = 'eccentricity';
end
colorBy = validatestring(colorBy, {'eccentricity','direction'});
s = s(:);
assert(size(z,2) == 2 && numel(s) == size(z,1), ...
    'Supply one direction per [e, phi] row.');
valid = all(isfinite(z),2) & isfinite(s);
z = z(valid,:);
s = s(valid);
assert(~isempty(s), 'No solved transfers at this rotation rate.');
assert(all(ismember(s,[-1 1])) && all(z(:,1)>=0 & z(:,1)<1) && ...
    all(z(:,2)>0 & z(:,2)<=2*pi), 'Check e, phi (radians), and direction.');

figure('Color','w');
ax = axes;
hold(ax,'on')
angle = linspace(0,2*pi,721);
fill(ax,cos(angle),sin(angle),[0.84 0.85 0.87], ...
    'EdgeColor',[0.55 0.56 0.58],'HandleVisibility','off');

colors = parula(256);
byE = strcmp(colorBy,'eccentricity');
directionColors = [0.10 0.40 0.72; 0.84 0.33 0.09];
labels = {'Prograde','Retrograde'};
seen = [false false];
for j = 1:size(z,1)
    e = z(j,1);
    phi = z(j,2);
    u = linspace(0,phi,401);   % Unsigned angle traveled since launch
    % Apoapsis lies halfway along the arc, at u = phi/2.
    pOverR = (1-e) + 2*e*sin(phi/4)^2;
    rOverR = pOverR ./ ((1-e) + 2*e*sin((u-phi/2)/2).^2);
    d = 1 + (s(j)<0);
    if byE
        color = colors(min(256,1+floor(256*e)),:);
    else
        color = directionColors(d,:);
    end
    h = plot(ax,rOverR.*cos(u),s(j)*rOverR.*sin(u), ...
        'Color',color,'LineWidth',0.75,'HandleVisibility','off');
    if ~byE && ~seen(d)
        set(h,'DisplayName',labels{d},'HandleVisibility','on');
        seen(d) = true;
    end
end
plot(ax,1,0,'ko','MarkerFaceColor','w','MarkerSize',5, ...
    'DisplayName','Launch');
if byE
    colormap(ax,colors)
    clim(ax,[0 1])
    cb = colorbar(ax);
    cb.Label.String = 'Eccentricity';
end
axis(ax,'equal')
grid(ax,'on')
xlabel(ax,'Inertial x / R')
ylabel(ax,'Inertial y / R')
title(ax,sprintf('Optimal equatorial hops, normalized rotation rate = %.3g',omega))
legend(ax,'show','Location','best')
end
