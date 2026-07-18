function h=H(BCN,BCE,BCS,BCW,dx,dy,dz,kx,ky,ndx,ndy)

%% memory allocation
Ax=zeros(ndx,ndy);
Ay=zeros(ndx,ndy);
h=zeros(ndx,ndy,4);

%% Area for every grid block in x and y direction

for j=1:ndy
    for i=1:ndx
        Ax(i,j)=dy(i,j)*dz(i,j);
        Ay(i,j)=dx(i,j)*dz(i,j);
    end
end

%% Transmisibility coefficient 
% at boundary T == 0

for j=1:ndy
    for i=1:ndx
        
        %north direction
        if BCN(i,j)==100
            h(i,j,1)=2*Ax(i,j)*Ax(i-1,j)*kx(i,j)*kx(i-1,j)/(Ax(i,j)*kx(i,j)*dx(i-1,j)+Ax(i-1,j)*kx(i-1,j)*dx(i,j));
        else
            h(i,j,1)=Ax(i,j)*kx(i,j)/dx(i,j);
        end
        
        %east direction
        if BCE(i,j)==100
            h(i,j,2)=2*Ay(i,j)*Ay(i,j+1)*ky(i,j)*ky(i,j+1)/(Ay(i,j)*ky(i,j)*dy(i,j+1)+Ay(i,j+1)*ky(i,j+1)*dy(i,j));
        else
            h(i,j,2)=Ay(i,j)*ky(i,j)/dy(i,j);
        end
        
        %south direction
        if BCS(i,j)==100
            h(i,j,3)=2*Ax(i,j)*Ax(i+1,j)*kx(i,j)*kx(i+1,j)/(Ax(i,j)*kx(i,j)*dx(i+1,j)+Ax(i+1,j)*kx(i+1,j)*dx(i,j));
        else
            h(i,j,3)=Ax(i,j)*kx(i,j)/dx(i,j);
        end
        
        %west direction
        if BCW(i,j)==100
            h(i,j,4)=2*Ay(i,j)*Ay(i,j-1)*ky(i,j)*ky(i,j-1)/(Ay(i,j)*ky(i,j)*dy(i,j-1)+Ay(i,j-1)*ky(i,j-1)*dy(i,j));
        else
            h(i,j,4)=Ay(i,j)*ky(i,j)/dy(i,j);
        end
    end
end
end