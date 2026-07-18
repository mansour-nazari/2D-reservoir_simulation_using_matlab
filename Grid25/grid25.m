clc
clear
close all
%% inputs
inputs1;

%% memmory allocation
Po=zeros(ndx,ndy,ndt+1);
Pw=zeros(ndx,ndy,ndt+1);
Po(1:ndx,1:ndy,1)=Poi;
Qosc=zeros(ndx,ndy,ndt+1);
Qwsc=zeros(ndx,ndy,ndt+1);
Qosc(:,:,1)=qosc;
Qwsc(:,:,1)=qwsc;
sWr=0.2; 
sOr=0.15;
swi=0.2; %% should be higher than Swr
t(1)=0;
sw=zeros(ndx,ndy,ndt+1);
so=zeros(ndx,ndy,ndt+1);
sw(1:ndx,1:ndy,1)=swi;
so(1:ndx,1:ndy,1)=1-swi;
PHi=zeros(ndx,ndy);
Pc=zeros(ndx,ndy);
dpc=zeros(ndx,ndy);
dBo=zeros(ndx,ndy);
dBw=zeros(ndx,ndy);
ToE=zeros(ndx,ndy);
ToW=zeros(ndx,ndy);
TwE=zeros(ndx,ndy);
TwW=zeros(ndx,ndy);
ToS=zeros(ndx,ndy);
ToN=zeros(ndx,ndy);
TwS=zeros(ndx,ndy);
TwN=zeros(ndx,ndy);
Cpoo=zeros(ndx,ndy);
Cswo=zeros(ndx,ndy);
Cpow=zeros(ndx,ndy);
Csww=zeros(ndx,ndy);
alfa=zeros(ndx,ndy);
mioo=zeros(ndx,ndy);
miow=zeros(ndx,ndy);
Bo=zeros(ndx,ndy); %% oil formation volume factor
Bw=zeros(ndx,ndy); %% water formation volume factor

%% initial values definition
pc=capillary_pressure(sWr,sOr,ndx,ndy,sw(:,:,1));
Pc(:,:)=pc(:,:,1);
Pw(:,:,1)=Po(:,:,1)-Pc(:,:);
mio=viscosity(Po(:,:,1),Pw(:,:,1),ndx,ndy);
mioo(:,:)=mio(:,:,1);
miow(:,:)=mio(:,:,2);
B=FVF(Po(:,:,1),Pw(:,:,1),ndx,ndy,Bo0,Bw0,co,cw,P0); %% formation volume factor function
Bo(:,:)=B(:,:,1); %% oil formation volume factor
Bw(:,:)=B(:,:,2); %% water formation volume factor
Kr=rel_perm(sWr,sOr,ndx,ndy,sw(:,:,1)); %% relative permeability function
Kro(:,:)=Kr(:,:,1); %% oil relative permeability
Krw(:,:)=Kr(:,:,2); %% water relative permeability
landa=mobility(BCW,BCE,BCN,BCS,Kro(:,:,1),Krw(:,:,1),miow(:,:,1),mioo(:,:,1),Bo(:,:),Bw(:,:),ndx,ndy,Po(:,:,1),Pw(:,:,1)); %% mobility function
landa_o(:,:)=landa(:,:,9);
landa_w(:,:)=landa(:,:,10);
Jo(:,:)=2*pi*1.127*Kx.*dz.*landa_o(:,:)./(log(req./rwo)+So); %% oil wells Productivity index
Jw(:,:)=2*pi*1.127.*Kx.*dz.*(Bo(:,:)./Bw(:,:).*landa_o(:,:)+landa_w(:,:))./(log(req./rww)+Sw); %% water wells Productivity index
Jwo(:,:)=2*pi*1.127.*Kx.*dz.*landa_w(:,:)./(log(req./rwo)+So); %% water productivity index at oil well site
if o==1 && w==1
    BHPw(:,:,1)=Pw(:,:,1)+Qwsc(:,:,1)./Jw(:,:);
    BHPo(:,:,1)=Po(:,:,1)+Qosc(:,:,1)./Jo(:,:);
    qwo(:,:,1)=Qosc(:,:,1).*landa_w(:,:)./landa_o(:,:);
for i=1:ndx
    for j=1:ndy
        if Qosc(i,j,1)==0 
            BHPo(i,j,1)=0;
        end
        if Qwsc(i,j,1)==0
            BHPw(i,j,1)=0;
        end
    end
end
elseif o==1 && w==2
    BHPo(:,:,1)=Po(:,:,1)+Qosc(:,:,1)./Jo(:,:);
    Qwsc(:,:,1)=Jw(:,:).*(-Pw(:,:,1)+BHPw(:,:,1));
    qwo(:,:,1)=Qosc(:,:,1).*landa_w(:,:)./landa_o(:,:);
for i=1:ndx
    for j=1:ndy
        if Qosc(i,j,1)==0 
            BHPo(i,j,1)=0;
        end
        if BHPw(i,j,1)==0
            Qwsc(i,j,1)=0;
        end
    end
end
elseif o==2 && w==1
    BHPw(:,:,1)=Pw(:,:,1)+Qwsc(:,:,1)./Jw(:,:);
    Qosc(:,:,1)=-Jo(:,:).*(Po(:,:,1)-BHPo(:,:,1));
    qwo(:,:,1)=-Jwo(:,:).*(Pw(:,:,1)-BHPo(:,:,1));
for i=1:ndx
    for j=1:ndy
        if Qwsc(i,j,1)==0 
            BHPw(i,j,1)=0;
        end
        if BHPo(i,j,1)==0
            Qosc(i,j,1)=0;
        end
    end
end
elseif o==2 && w==2
    Qosc(:,:,1)=-Jo(:,:).*(Po(:,:,1)-BHPo(:,:,1));
    Qwsc(:,:,1)=Jw(:,:).*(-Pw(:,:,1)+BHPw(:,:,1));
    qwo(:,:,1)=-Jwo(:,:).*(Pw(:,:,1)-BHPo(:,:,1));
for i=1:ndx
    for j=1:ndy
        if BHPw(i,j,1)==0 
            Qwsc(i,j,1)=0;
        end
        if BHPo(i,j,1)==0
            Qosc(i,j,1)=0;
        end
    end
end
end
%% main algorithm
tic
for n=1:ndt
    A=zeros(ndx*ndy,ndx*ndy);
    b=zeros(ndx*ndy,1);
    n
    t(n+1)=t(n)+dt;
    PHi(:,:)=Prosity(Po(:,:,n),cf,phi0,P0,ndx,ndy);
    pc=capillary_pressure(sWr,sOr,ndx,ndy,sw(:,:,n));
    mio=viscosity(Po(:,:,n),Pw(:,:,n),ndx,ndy);
    mioo(:,:)=mio(:,:,1);
    miow(:,:)=mio(:,:,2);
    B=FVF(Po(:,:,n),Pw(:,:,n),ndx,ndy,Bo0,Bw0,co,cw,P0); %% formation volume factor function
    Bo(:,:)=B(:,:,1); %% oil formation volume factor
    Bw(:,:)=B(:,:,2); %% water formation volume factor
    Kr=rel_perm(sWr,sOr,ndx,ndy,sw(:,:,n)); %% relative permeability function
    Kro(:,:)=Kr(:,:,1); %% oil relative permeability
    Krw(:,:)=Kr(:,:,2); %% water relative permeability
    landa=mobility(BCW,BCE,BCN,BCS,Kro(:,:),Krw(:,:),miow(:,:),mioo(:,:),Bo(:,:),Bw(:,:),ndx,ndy,Po(:,:,n),Pw(:,:,n)); %% mobility function
    dpc(:,:)=pc(:,:,2);
    dBo(:,:)=B(:,:,3); %% inverse oil formation volume factor derivative with respect to oil pressure
    dBw(:,:)=B(:,:,4); %% inverse water formation volume factor derivative with respect to water pressure
    landa_o_W=landa(:,:,1); %% oil mobility at west boundary for each grid
    landa_o_E=landa(:,:,2); %% oil mobility at east boundary for each grid
    landa_w_W=landa(:,:,5); %% water mobility at west boundary for each grid
    landa_w_E=landa(:,:,6); %% water mobility at east boundary for each grid
    landa_o_S=landa(:,:,4); %% oil mobility at west boundary for each grid
    landa_o_N=landa(:,:,3); %% oil mobility at east boundary for each grid
    landa_w_S=landa(:,:,8); %% water mobility at west boundary for each grid
    landa_w_N=landa(:,:,7); %% water mobility at east boundary for each grid
    ToE(:,:)=1.127*HE.*landa_o_E; %% oil Transmissibility at East boundary
    ToW(:,:)=1.127*HW.*landa_o_W; %% oil Transmissibility at West boundary
    TwE(:,:)=1.127*HE.*landa_w_E; %% water Transmissibility at East boundary
    TwW(:,:)=1.127*HW.*landa_w_W; %% water Transmissibility at West boundary
    ToS(:,:)=1.127*HS.*landa_o_S; %% oil Transmissibility at South boundary
    ToN(:,:)=1.127*HN.*landa_o_N; %% oil Transmissibility at North boundary
    TwS(:,:)=1.127*HS.*landa_w_S; %% water Transmissibility at South boundary
    TwN(:,:)=1.127*HN.*landa_w_N; %% water Transmissibility at North boundary
    Cpoo(:,:)=dx.*dy.*dz.*(1-sw(:,:,n))/(5.615*dt).*(cf*phi0.*Bo(:,:).^(-1)+dBo(:,:).*PHi(:,:)); 
    Cswo(:,:)=-dx.*dy.*dz.*PHi(:,:)./(5.615*Bo(:,:)*dt);
    Cpow(:,:)=dx.*dy.*dz.*sw(:,:,n)/(5.615*dt).*(cf*phi0.*Bo(:,:).^(-1)+dBw(:,:).*PHi(:,:));
    Csww(:,:)=dx.*dy.*dz.*PHi(:,:)./(5.615*Bw(:,:)*dt)-dpc(:,:).*Cpow(:,:);
    alfa(:,:)=Cswo(:,:)./Csww(:,:);
    for i=1:ndx
        for j=1:ndy
            if BCW(i,j)==100 && BCE(i,j)==100 && BCS(i,j)==100 && BCN(i,j)==100
                if o==1 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j)));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==1 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j)+Jw(i,j)*(BHPw(i,j,n)+Pc(i,j)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToS(i,j)+ToN(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j)+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Jw(i,j)*(BHPw(i,j,n)+Pc(i,j))+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j)-alfa(i,j)*TwN(i,j)*Pc(i+1,j);
                end
                A(ndy*(i-1)+j,ndy*(i-1)+j-1)=ToW(i,j)-alfa(i,j)*TwW(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j+1)=ToE(i,j)-alfa(i,j)*TwE(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j+ndy)=ToS(i,j)-alfa(i,j)*TwS(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j-ndy)=ToN(i,j)-alfa(i,j)*TwN(i,j);
            elseif BCW(i,j)<100 && BCE(i,j)==100 && BCS(i,j)==100 && BCN(i,j)==100
                TwW(i,j)=0;
                ToW(i,j)=0;
                if o==1 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j)));
                    b(ndy*(i-1)+j)=-Qosc(i,j)+alfa(i,j)*(Qwsc(i,j,n)+Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==1 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j)+Jw(i,j)*(BHPw(i,j,n)+Pc(i,j)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwN(i,j)*Pc(i-1,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwN(i,j)*Pc(i-1,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToS(i,j)+ToN(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j)+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Jw(i,j)*(BHPw(i,j,n)+Pc(i,j))+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j)-alfa(i,j)*TwN(i,j)*Pc(i+1,j);
                end
                A(ndy*(i-1)+j,ndy*(i-1)+j+1)=ToE(i,j)-alfa(i,j)*TwE(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j+ndy)=ToS(i,j)-alfa(i,j)*TwS(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j-ndy)=ToN(i,j)-alfa(i,j)*TwN(i,j);
            elseif BCW(i,j)==100 && BCE(i,j)<100 && BCS(i,j)==100 && BCN(i,j)==100
                TwE(i,j)=0;
                ToE(i,j)=0;
                if o==1 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j)));
                    b(ndy*(i-1)+j)=-Qosc(i,j)+alfa(i,j)*(Qwsc(i,j,n)+Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==1 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j)+Jw(i,j)*(BHPw(i,j,n)+Pc(i,j)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToS(i,j)+ToN(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j)+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Jw(i,j)*(BHPw(i,j,n)+Pc(i,j))+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j)-alfa(i,j)*TwN(i,j)*Pc(i+1,j);
                end
                A(ndy*(i-1)+j,ndy*(i-1)+j-1)=ToW(i,j)-alfa(i,j)*TwW(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j+ndy)=ToS(i,j)-alfa(i,j)*TwS(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j-ndy)=ToN(i,j)-alfa(i,j)*TwN(i,j);
            elseif BCW(i,j)==100 && BCE(i,j)==100 && BCS(i,j)<100 && BCN(i,j)==100
                TwS(i,j)=0;
                ToS(i,j)=0;
                if o==1 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j)));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==1 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j)+Jw(i,j)*(BHPw(i,j,n)+Pc(i,j)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==2 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==2 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToS(i,j)+ToN(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j)+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Jw(i,j)*(BHPw(i,j,n)+Pc(i,j))+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i+1,j);
                end
                A(ndy*(i-1)+j,ndy*(i-1)+j-1)=ToW(i,j)-alfa(i,j)*TwW(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j+1)=ToE(i,j)-alfa(i,j)*TwE(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j-ndy)=ToN(i,j)-alfa(i,j)*TwN(i,j);
            elseif BCW(i,j)==100 && BCE(i,j)==100 && BCS(i,j)==100 && BCN(i,j)<100
                TwN(i,j)=0;
                ToN(i,j)=0;
                if o==1 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j)));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==1 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j)+Jw(i,j)*(BHPw(i,j,n)+Pc(i,j)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToS(i,j)+ToN(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j)+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Jw(i,j)*(BHPw(i,j,n)+Pc(i,j))+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                end
                A(ndy*(i-1)+j,ndy*(i-1)+j-1)=ToW(i,j)-alfa(i,j)*TwW(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j+1)=ToE(i,j)-alfa(i,j)*TwE(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j+ndy)=ToS(i,j)-alfa(i,j)*TwS(i,j);
            elseif BCW(i,j)<100 && BCE(i,j)==100 && BCS(i,j)<100 && BCN(i,j)==100
                TwW(i,j)=0;
                TwS(i,j)=0;
                ToW(i,j)=0;
                ToS(i,j)=0;
                if o==1 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j)));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==1 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j)+Jw(i,j)*(BHPw(i,j,n)+Pc(i,j)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==2 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==2 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToS(i,j)+ToN(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j)+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Jw(i,j)*(BHPw(i,j,n)+Pc(i,j))+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwN(i,j)*Pc(i+1,j);
                end
                A(ndy*(i-1)+j,ndy*(i-1)+j+1)=ToE(i,j)-alfa(i,j)*TwE(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j-ndy)=ToN(i,j)-alfa(i,j)*TwN(i,j);
            elseif BCW(i,j)<100 && BCE(i,j)==100 && BCS(i,j)==100 && BCN(i,j)<100
                TwW(i,j)=0;
                TwN(i,j)=0;
                ToW(i,j)=0;
                ToN(i,j)=0;
                if o==1 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j)));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==1 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j)+Jw(i,j)*(BHPw(i,j,n)+Pc(i,j)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToS(i,j)+ToN(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j)+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Jw(i,j)*(BHPw(i,j,n)+Pc(i,j))+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)-alfa(i,j)*TwE(i,j)*Pc(i,j+1)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                end
                A(ndy*(i-1)+j,ndy*(i-1)+j+1)=ToE(i,j)-alfa(i,j)*TwE(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j+ndy)=ToS(i,j)-alfa(i,j)*TwS(i,j);
            elseif BCW(i,j)==100 && BCE(i,j)<100 && BCS(i,j)<100 && BCN(i,j)==100
                TwE(i,j)=0;
                TwS(i,j)=0;
                ToE(i,j)=0;
                ToS(i,j)=0;
                if o==1 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j)));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==1 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j)+Jw(i,j)*(BHPw(i,j,n)+Pc(i,j)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==2 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i-1,j);
                elseif o==2 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToS(i,j)+ToN(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j)+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Jw(i,j)*(BHPw(i,j,n)+Pc(i,j))+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwN(i,j)*Pc(i+1,j);
                end
                A(ndy*(i-1)+j,ndy*(i-1)+j-1)=ToW(i,j)-alfa(i,j)*TwW(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j-ndy)=ToN(i,j)-alfa(i,j)*TwN(i,j);
            elseif BCW(i,j)==100 && BCE(i,j)<100 && BCS(i,j)==100 && BCN(i,j)<100
                TwE(i,j)=0;
                TwN(i,j)=0;
                ToE(i,j)=0;
                ToN(i,j)=0;
                if o==1 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j)));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==1 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j));
                    b(ndy*(i-1)+j)=-Qosc(i,j,n)+alfa(i,j)*(Qosc(i,j,n)*landa_w(i,j)/landa_o(i,j)+Jw(i,j)*(BHPw(i,j,n)+Pc(i,j)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==1
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToN(i,j)+ToS(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Qwsc(i,j,n)+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                elseif o==2 && w==2
                    A(ndy*(i-1)+j,ndy*(i-1)+j)=-(ToW(i,j)+ToE(i,j)+ToS(i,j)+ToN(i,j)+Cpoo(i,j)-alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j)+Cpow(i,j))-alfa(i,j)*Jw(i,j)+Jo(i,j)-alfa(i,j)*Jwo(i,j));
                    b(ndy*(i-1)+j)=-Jo(i,j)*BHPo(i,j,n)+alfa(i,j)*(Jw(i,j)*(BHPw(i,j,n)+Pc(i,j))+Jwo(i,j)*(Pc(i,j)+BHPo(i,j,n)))+(alfa(i,j)*Cpow(i,j)-Cpoo(i,j))*Po(i,j,n)+alfa(i,j)*(TwE(i,j)+TwW(i,j)+TwN(i,j)+TwS(i,j))*Pc(i,j)-alfa(i,j)*TwW(i,j)*Pc(i,j-1)-alfa(i,j)*TwS(i,j)*Pc(i+1,j);
                end
                A(ndy*(i-1)+j,ndy*(i-1)+j-1)=ToW(i,j)-alfa(i,j)*TwW(i,j);
                A(ndy*(i-1)+j,ndy*(i-1)+j+ndy)=ToS(i,j)-alfa(i,j)*TwS(i,j);
            end
        end
    end
    y=A(:,:)\b(:);
    Po(:,:,n+1)=reshape(y,ndx,ndy);
    Pw(:,:,n+1)=Po(:,:,n+1)-Pc(:,:);
    for i=1:ndx
        for j=1:ndy
            if BCW(i,j)==100 && BCE(i,j)==100 && BCS(i,j)==100 && BCN(i,j)==100 
                sw(i,j,n+1)=sw(i,j,n)+1/Csww(i,j)*(TwW(i,j)*Pw(i,j-1,n+1)+TwE(i,j)*Pw(i,j+1,n+1)+TwS(i,j)*Pw(i+1,j,n)+TwN(i,j)*Pw(i-1,j,n+1)-(TwW(i,j)+TwE(i,j)+TwS(i,j)+TwN(i,j))*Pw(i,j,n+1)+Qwsc(i,j,n)+qwo(i,j,n)-Cpow(i,j)*(Po(i,j,n+1)-Po(i,j,n)));
            elseif BCW(i,j)<100 && BCE(i,j)==100 && BCS(i,j)==100 && BCN(i,j)==100 
                sw(i,j,n+1)=sw(i,j,n)+1/Csww(i,j)*(TwE(i,j)*Pw(i,j+1,n+1)+TwS(i,j)*Pw(i+1,j,n)+TwN(i,j)*Pw(i-1,j,n+1)-(TwE(i,j)+TwS(i,j)+TwN(i,j))*Pw(i,j,n+1)+Qwsc(i,j,n)+qwo(i,j,n)-Cpow(i,j)*(Po(i,j,n+1)-Po(i,j,n)));
            elseif BCW(i,j)==100 && BCE(i,j)<100 && BCS(i,j)==100 && BCN(i,j)==100 
                sw(i,j,n+1)=sw(i,j,n)+1/Csww(i,j)*(TwW(i,j)*Pw(i,j-1,n+1)+TwS(i,j)*Pw(i+1,j,n)+TwN(i,j)*Pw(i-1,j,n+1)-(TwW(i,j)+TwS(i,j)+TwN(i,j))*Pw(i,j,n+1)+Qwsc(i,j,n)+qwo(i,j,n)-Cpow(i,j)*(Po(i,j,n+1)-Po(i,j,n)));
            elseif BCW(i,j)==100 && BCE(i,j)==100 && BCS(i,j)<100 && BCN(i,j)==100
                sw(i,j,n+1)=sw(i,j,n)+1/Csww(i,j)*(TwW(i,j)*Pw(i,j-1,n+1)+TwE(i,j)*Pw(i,j+1,n+1)+TwN(i,j)*Pw(i-1,j,n+1)-(TwW(i,j)+TwE(i,j)+TwN(i,j))*Pw(i,j,n+1)+Qwsc(i,j,n)+qwo(i,j,n)-Cpow(i,j)*(Po(i,j,n+1)-Po(i,j,n)));
            elseif BCW(i,j)==100 && BCE(i,j)==100 && BCS(i,j)==100 && BCN(i,j)<100
                sw(i,j,n+1)=sw(i,j,n)+1/Csww(i,j)*(TwW(i,j)*Pw(i,j-1,n+1)+TwE(i,j)*Pw(i,j+1,n+1)+TwS(i,j)*Pw(i+1,j,n)-(TwW(i,j)+TwE(i,j)+TwS(i,j))*Pw(i,j,n+1)+Qwsc(i,j,n)+qwo(i,j,n)-Cpow(i,j)*(Po(i,j,n+1)-Po(i,j,n)));
            elseif BCW(i,j)<100 && BCE(i,j)==100 && BCS(i,j)==100 && BCN(i,j)<100
                sw(i,j,n+1)=sw(i,j,n)+1/Csww(i,j)*(TwE(i,j)*Pw(i,j+1,n+1)+TwS(i,j)*Pw(i+1,j,n)-(TwE(i,j)+TwS(i,j))*Pw(i,j,n+1)+Qwsc(i,j,n)+qwo(i,j,n)-Cpow(i,j)*(Po(i,j,n+1)-Po(i,j,n)));
            elseif BCW(i,j)<100 && BCE(i,j)==100 && BCS(i,j)<100 && BCN(i,j)==100
                sw(i,j,n+1)=sw(i,j,n)+1/Csww(i,j)*(TwE(i,j)*Pw(i,j+1,n+1)+TwN(i,j)*Pw(i-1,j,n+1)-(TwE(i,j)+TwN(i,j))*Pw(i,j,n+1)+Qwsc(i,j,n)+qwo(i,j,n)-Cpow(i,j)*(Po(i,j,n+1)-Po(i,j,n)));
            elseif BCW(i,j)==100 && BCE(i,j)<100 && BCS(i,j)==100 && BCN(i,j)<100
                sw(i,j,n+1)=sw(i,j,n)+1/Csww(i,j)*(TwW(i,j)*Pw(i,j-1,n+1)+TwS(i,j)*Pw(i+1,j,n)-(TwW(i,j)+TwS(i,j))*Pw(i,j,n+1)+Qwsc(i,j,n)+qwo(i,j,n)-Cpow(i,j)*(Po(i,j,n+1)-Po(i,j,n)));
            elseif BCW(i,j)==100 && BCE(i,j)<100 && BCS(i,j)<100 && BCN(i,j)==100
                sw(i,j,n+1)=sw(i,j,n)+1/Csww(i,j)*(TwW(i,j)*Pw(i,j-1,n+1)+TwN(i,j)*Pw(i-1,j,n+1)-(TwW(i,j)+TwN(i,j))*Pw(i,j,n+1)+Qwsc(i,j,n)+qwo(i,j,n)-Cpow(i,j)*(Po(i,j,n+1)-Po(i,j,n)));
            end
        end
    end
    so(:,:,n+1)=1-sw(:,:,n+1);
    PHi(:,:)=Prosity(Po(:,:,n+1),cf,phi0,P0,ndx,ndy);
    pc=capillary_pressure(sWr,sOr,ndx,ndy,sw(:,:,n+1));
    Pc(:,:)=pc(:,:,1);
    Pw(:,:,n+1)=Po(:,:,n+1)-Pc(:,:);
    mio=viscosity(Po(:,:,n+1),Pw(:,:,n+1),ndx,ndy);
    mioo(:,:)=mio(:,:,1);
    miow(:,:)=mio(:,:,2);
    B=FVF(Po(:,:,n+1),Pw(:,:,n+1),ndx,ndy,Bo0,Bw0,co,cw,P0); %% formation volume factor function
    Bo(:,:)=B(:,:,1); %% oil formation volume factor
    Bw(:,:)=B(:,:,2); %% water formation volume factor
    Kr=rel_perm(sWr,sOr,ndx,ndy,sw(:,:,n+1)); %% relative permeability function
    Kro(:,:)=Kr(:,:,1); %% oil relative permeability
    Krw(:,:)=Kr(:,:,2); %% water relative permeability
    landa=mobility(BCW,BCE,BCN,BCS,Kro(:,:),Krw(:,:),miow(:,:),mioo(:,:),Bo(:,:),Bw(:,:),ndx,ndy,Po(:,:,n+1),Pw(:,:,n+1)); %% mobility function
    landa_o(:,:)=landa(:,:,9);
    landa_w(:,:)=landa(:,:,10);
    Jo(:,:)=2*pi*1.127.*Kx.*dz.*landa_o(:,:)./(log(req./rwo)+So); %% oil wells Productivity index
    Jw(:,:)=2*pi*1.127.*Kx.*dz.*(Bo(:,:)./Bw(:,:).*landa_o(:,:)+landa_w(:,:))./(log(req./rww)+Sw); %% water wells Productivity index
    Jwo(:,:)=2*pi*1.127.*Kx.*dz.*landa_w(:,:)./(log(req./rwo)+So); %% water productivity index at oil well site
    if o==1 && w==1
        Qosc(:,:,n+1)=Qosc(:,:,n);
        Qwsc(:,:,n+1)=Qwsc(:,:,n);
        BHPw(:,:,n+1)=Pw(:,:,n+1)+Qwsc(:,:,n+1)./Jw(:,:);
        BHPo(:,:,n+1)=Po(:,:,n+1)+Qosc(:,:,n+1)./Jo(:,:);
        qwo(:,:,n+1)=Qosc(:,:,n+1).*landa_w(:,:)./landa_o(:,:);
        for i=1:ndx
            for j=1:ndy
                if Qosc(i,j,n+1)==0 
                    BHPo(i,j,n+1)=0;
                end
                if Qwsc(i,j,n+1)==0
                    BHPw(i,j,n+1)=0;
                end
            end
        end
    elseif o==1 && w==2
        Qosc(:,:,n+1)=Qosc(:,:,n);
        BHPw(:,:,n+1)=BHPw(:,:,n);
        BHPo(:,:,n+1)=Po(:,:,n+1)+Qosc(:,:,n+1)./Jo(:,:);
        Qwsc(:,:,n+1)=Jw(:,:).*(-Pw(:,:,n+1)+BHPw(:,:,n+1));
        qwo(:,:,n+1)=Qosc(:,:,n+1)*landa_w(:,:)./landa_o(:,:);
        for i=1:ndx
            for j=1:ndy
                if Qosc(i,j,n+1)==0 
                    BHPo(i,j,n+1)=0;
                end
                if BHPw(i,j,n+1)==0
                    Qwsc(i,j,n+1)=0;
                end
            end
        end
    elseif o==2 && w==1
        Qwsc(:,:,n+1)=Qwsc(:,:,n);
        BHPo(:,:,n+1)=BHPo(:,:,n);
        BHPw(:,:,n+1)=Pw(:,:,n+1)+Qwsc(:,:,n+1)./Jw(:,:);
        Qosc(:,:,n+1)=-Jo(:,:).*(Po(:,:,n+1)-BHPo(:,:,n+1));
        qwo(:,:,n+1)=-Jwo(:,:).*(Po(:,:,n+1)-BHPo(:,:,n+1));
         for i=1:ndx
             for j=1:ndy
                 if Qwsc(i,j,n+1)==0 
                     BHPw(i,j,n+1)=0;
                 end
                 if BHPo(i,j,n+1)==0
                     Qosc(i,j,n+1)=0;
                 end
             end
         end
    elseif o==2 && w==2
        BHPo(:,:,n+1)=BHPo(:,:,n);
        BHPw(:,:,n+1)=BHPw(:,:,n);
        Qosc(:,:,n+1)=-Jo(:,:).*(Po(:,:,n+1)-BHPo(:,:,n+1));
        Qwsc(:,:,n+1)=Jw(:,:).*(-Pw(:,:,n+1)+BHPw(:,:,n+1));
        qwo(:,:,n+1)=-Jwo(:,:).*(Po(:,:,n+1)-BHPo(:,:,n+1));
        for i=1:ndx
            for j=1:ndy
                if BHPw(i,j,n+1)==0 
                    Qwsc(i,j,n+1)=0;
                end
                if BHPo(i,j,n+1)==0
                    Qosc(i,j,n+1)=0;
                end
            end
        end
    end
    for i=1:ndx
        for j=1:ndy
            if abs(sw(i,j,n+1)-sWr)<10^(-4)
                qwo(i,j,n+1)=0;
            end
        end
    end



end

toc

%% outputs plot
for i=1:100:n
    surf(1-sw(:,:,i))
    view(2)
    colorbar
    colormap jet
    drawnow
end
title('oil saturation')

figure
surf(Po(:,:,n));
colorbar
title('final oil pressure')

figure
ratee=reshape(abs(Qosc(end,end,:)),[1,n+1]);
plot(t,ratee)
grid on
ylabel('Q(stb/day)')
xlabel('time(day)')
title('daily rate')

figure
wrate=reshape(abs(qwo(end,end,:)),[1,n+1]);
wcut=wrate./(ratee+wrate);
plot(t,wcut)
title('water cut')
ylabel('wcut')
xlabel('time(day)')
grid on

figure
Cum(1)=0;
for i=2:length(ratee)
    Cum(i)=ratee(i)*(t(i)-t(i-1))+Cum(i-1);
end
plot(t,Cum)
title('cummalative production')
ylabel('cum_production(stb)')
xlabel('time(day)')
grid on

figure
RF=Cum*5.16/(50*50*0.2*(1-0.2)*45);
plot(t,RF)
title('RF')
ylabel('recovery factor')
xlabel('time(day)')
grid on

figure
BHP=reshape(abs(Po(1,1,:)),[1,n+1]);
plot(t,	BHP)
title('BHP')
ylabel('BHP(psi)')
xlabel('time(day)')
grid on