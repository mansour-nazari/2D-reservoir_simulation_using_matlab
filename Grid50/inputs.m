dimx=50;
dimy=50;

dx=50/dimx*ones(dimx,dimy);%% Block dimension in x direction
dy=50/dimy*ones(dimx,dimy); %% Block dimension in y direction
dz=45*ones(dimx,dimy); %% Block dimension in z direction



BCW=100*ones(dimx,dimy); %% West Boundary Condition
BCW(:,1)=0;

BCE=100*ones(dimx,dimy); %% East Boundary Condition
BCE(:,end)=0;

BCS=100*ones(dimx,dimy); %% South Boundary Condition
BCS(end,:)=0;

BCN=100*ones(dimx,dimy); %% East Boundary Condition
BCN(1,:)=0;


Internal_Boundary=2; %% Type of internal boundary

BHPo(:,:,1)=zeros(dimx,dimy); %% oil Well Bottom Hole Pressure
BHPo(end,end,1)=3000;

qosc(:,:,1)=zeros(dimx,dimy); %% oil Well Flow Rate At Standard Condition
BHPw(:,:,1)=zeros(dimx,dimy); %% water Well Bottom Hole Pressure

qwsc(:,:,1)=zeros(dimx,dimy); %% water Well Flow Rate At Standard Condition
qwsc(1,1,1)=250;

rwo=zeros(dimx,dimy); %% oil Wellbore Radius
rwo(end,end)=0.3;

rww=zeros(dimx,dimy); %% water Wellbore Radius
rww(1,1)=0.3;

So=zeros(dimx,dimy); %% oil well Skin Factor
Sw=zeros(dimx,dimy); %% water well Skin Factor

dt=.001; %% Time step
ndt=22000; %% Final time of simulation
Poi=3000; %% Initial pressure
co=10^-6; %% Oil cmpressibility
cw=10^-6; %% water cmpressibility
cf=1*10^-5; %% rock cmpressibility
Bo0=1; %% Reference oil FVF
Bw0=1; %% Reference oil FVF
Roo=53; %% oil density
Row=62.237; %% water density

Kx=0.02*ones(dimx,dimy);
Kx(25,21:25)=0.001*10^-3;
Kx(21:24,25)=0.001*10^-3;
Ky=Kx;

phi0=0.2*ones(dimx,dimy);
P0=14.7;
o=2; %% OIL WELL internal boundary condition
w=1; %% WATER WELL internal boundary condition

%specific gravity of oil and water
gamao=0.00021584*Roo*32.17;
gamaw=0.00021584*Row*32.17;

a=size(dx);
ndx=a(1); %% Number of gridblocks in x direction
ndy=a(2); %% Number of gridblocks in y direction


H=H(BCN,BCE,BCS,BCW,dx,dy,dz,Kx,Ky,ndx,ndy);
% H(trans coeff) is 3d matrix
HN=H(:,:,1);
HE=H(:,:,2);
HS=H(:,:,3);
HW=H(:,:,4);


req=0.14*(dx.^2+dy.^2).^(0.5); %% Equivalent drainage radius for each grid block 