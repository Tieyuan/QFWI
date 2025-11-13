clear;clc

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Geometry
nx = 101;
nz = 151;
dx = .8;
dz = .8;

x = (0 : (nx-1)) * dx;
z = (0 : (nz-1)) * dz;
[xg, zg] = meshgrid(x, z);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Generate scalar
s = 0;
filename = 'scalar_1';
nu = ones(nz, nx) * s;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Names of the I/O files
dir = './';

fbin_nu = [dir filename '.bin'];
frsf_nu = [dir filename '.rsf'];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Parameter string
o1 = 0;
o2 = 0;
n1 = nz;
n2 = nx;
d1 = dz;
d2 = dx;

data_format = 'native_float';
label1 = 'z';
label2 = 'x';
unit1 = 'm';
unit2 = 'm';

par_str = strcat( 'n1=', num2str(n1), '\nn2=', num2str(n2), ...
                 '\no1=', num2str(o1), '\no2=', num2str(o2), ...
                 '\nd1=', num2str(d1), '\nd2=', num2str(d2), ...
                 '\ndata_format="', data_format, '"', ...
                 '\nlabel1="', label1, '"', '\nlabel2="', label2, '"', ...
                 '\nunit1="', unit1, '"', '\nunit2="', unit2, '"');
             
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Write output
fid = fopen(fbin_nu, 'wb');
fwrite(fid, nu, 'float');
fclose(fid);
fid = fopen(frsf_nu, 'w');
fprintf(fid, [par_str '\nin=' pwd '/' fbin_nu]);
fclose(fid);