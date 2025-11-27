%Radiotion in triangle enclosure
clc
clear all
%------------------------------------------------------------------------
n1=2;
n2=2;
n3=2;
A1=1;
A2=1;
A3=sqrt(2);
N=n1+n2+n2;
dy=A1/n1;
dx=A2/n2;
dz=A3/n3;
e=0.5;
F=zeros(N,N);
for j=1:n1
    for i=1:n2
        dmx=((i-1)*dx)^2;
        dmy=((j-1)*dy)^2;
        dmmx=(i*dx)^2;
        dmmy=(j*dy)^2;
        F(i+n1,j)=(sqrt(dmx+dmmy)+sqrt(dmmx+dmy)-sqrt(dmx+dmy)-sqrt(dmmx+dmmy))/(2*dx);
        F(j,i+n1)=F(i+n1,j);
    end 
end
for j=1:n3
    for i=1:n2
        l1=(((i-1)*dx)^2+((j-1)*dz)^2)-(2*(i-1)*(j-1)*dx*dz*cos(pi/4));
        l2=(((i)*dx)^2+((j)*dz)^2)-(2*(i)*(j)*dx*dz*cos(pi/4));
        l3=(((i-1)*dx)^2+((j)*dz)^2)-(2*(i-1)*(j)*dx*dz*cos(pi/4));
        l4=(((i)*dx)^2+((j-1)*dz)^2)-(2*(i)*(j-1)*dx*dz*cos(pi/4));
        F((n1+n2)-(i-1),n1+n2+j)=(sqrt(l4)+sqrt(l3)-sqrt(l2)-sqrt(l1))/(2*dx);
        F(n1+n2+j,(n1+n2)-(i-1))=(dx/dz)*F((n1+n2)-(i-1),n1+n2+j);
        F(n1-(i-1),(n1+n2+n3)-(j-1))=F((n1+n2)-(i-1),n1+n2+j);
        F((n1+n2+n3)-(j-1),n1-(i-1))=(dx/dz)*F(n1-(i-1),(n1+n2+n3)-(j-1));
    end
end
%BC----------------------------------------------
q=zeros(N,1);
for i=1:n2
    q(i+n1,1)=1000;
end
for i=1:n2
    q(i+(n1+n2),1)=0;
end
T=zeros(N,1);
for i=1:n1
    T(i,1)=300;
end
%------------------------------------------------
A=zeros(N,N);
sig=5.6705*(10^-8);
for i=1:N
    for j=1:N
        A(i,j)=sig*F(i,j);
    end
end
for i=1:n1
    for j=1:n1
        if i==j 
            A(i,j)=1/e;
        end
    end
end
for i=1:(n2+n3)
    for j=1:n1
        A(i+n1,j)=-((1-e)/e)*F(i+n1,j);
    end
end
for i=1:(n2+n3)
    for j=1:N
        if i+n1==j
            A(i+n1,j)=-sig;
        end
    end
end
C=zeros(N,1);
D=zeros(n1,(n2+n3));
for i=1:n1
    for j=1:(n2+n3)
        D(i,j)=((1-e)/e)*(q(n1+j,1)*F(i,n1+j));
    end
end
for i=1:n1
    for j=1:(n2+n3)
        C(i,1)=C(i,1)+D(i,j);
    end
    C(i,1)=C(i,1)+(sig*(T(i)^4));
end
M=zeros(n2+n3,n2+n3);
for i=1:(n2+n3)
    for j=1:(n2+n3)
        M(i,j)=((1-e)/e)*(q(n1+j,1)*F(i+n1,n1+j));
    end
end
for i=1:(n2+n3)
    for j=1:(n2+n3)
        C(i+n1,1)=C(i+n1,1)+M(i,j);
    end
end
P=zeros(n2+n3,1);
for i=1:(n2+n3)
    for j=1:n1
        P(i,1)=-sig*(F(i+n1,j)*(T(j)^4))+P(i,1);
    end
    P(i,1)=P(i,1)-(q(i+n1)/e);
end
for i=1:n2+n3
    C(i+n1,1)=C(i+n1,1)+P(i,1);
end

B=zeros(N,1);
B=A\C;

x=zeros(n2,1);
for i=1:n2
    x(i)=i*dx;
end
    
    
        
        

     
        
        
    

        