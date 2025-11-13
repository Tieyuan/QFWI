%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_wiggle.m: Wiggle plot
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 12/05/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Smen_wiggle2(u, v, dt, r)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       u:  Data 1 for wiggle plot
%       v:  Data 2 for wiggle plot
%       dt: Time interval
%       r:  Scale ratio
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[nt, nr] = size(u);
ta = (0 : 1 : (nt - 1))' * dt;

for ir = 1 : nr
    dd = u(:, ir);
    c = max(abs(dd(:)));
    dd = dd / c * r;
    plot(dd + ir, ta, 'k', 'linewidth', 2); hold on;
    
    dd = v(:, ir);
%     c = max(abs(dd(:)));
    dd = dd / c * r;
    plot(dd + ir, ta, 'r-', 'linewidth', 2); hold on;
end
set(gca, 'YDir', 'reverse');
xlabel('# Receiver');
ylabel('Time (s)');

end