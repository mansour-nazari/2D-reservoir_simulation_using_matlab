function mio=viscosity(p1,p2,ndx,ndy)

% viscosity taken as constants 
% we can also define function related to pressure
viscosity_oil=@(t)[0.9]; %% cp
viscosity_wat=@(t)[1]; %% cp
mio=zeros(ndx,ndy,2);
for i=1:ndx
    for j=1:ndy
        mio(i,j,1)=viscosity_oil(p1(i,j));
        mio(i,j,2)=viscosity_wat(p2(i,j));
    end
end