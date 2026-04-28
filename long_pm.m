clc
clear




s=1;
sigma=0.4;
d1=0:1:40;
n=50;
c=0.1;
m=20;
L=length(d1);
loop=1;
p1=0;
p2=0;
l=20;
h=3;
gamma=1;
f=1;



for i=1:L
       d=10^(0.1*d1(i)-2);
    for k=1:41
        p3=0.1+0.8*0.025*(k-1);
        parfor j=1:loop
            A=heterogeneous_meta(m,n,c,sigma,s,d,p1,p2,p3,l,h,gamma,f);
            st(i,k,j)=max(real(eig(A)));
            re(i,k,j)=0.5*max(real(eig(A+A')));
        end
        stable(i,k)=mean(st(i,k,:));
        reactive(i,k)=mean(re(i,k,:));
    end
    i
end
    
for k=1:41
    p3=0.1+0.8*0.025*(k-1);
    parfor j=1:loop
        A=metametacommunity(1,n,c,sigma,s,0,p1,p2,p3);
        st0(k,j)=max(real(eig(A)));
        re0(k,j)=0.5*max(real(eig(A+A')));
    end
    stable0(k)=mean(st0(k,:));
    reactive0(k)=mean(re0(k,:));
end
             
for i=1:L     
    for k=1:41
        if stable(i,k)>0
            stable1(i,k)=0;
        else
            stable1(i,k)=1;
        end
    end
end
        
for i=1:L     
    for k=1:41
        if reactive(i,k)>0
            reactive1(i,k)=0;
        else
            reactive1(i,k)=1;
        end
    end
end

for k=1:41
    if stable0(k)>0
        stable0(k)=0;
    else
        stable0(k)=1;
    end
end

for k=1:41
    if reactive0(k)>0
        reactive0(k)=0;
    else
        reactive0(k)=1;
    end
end


c2=1*ones(1,41);
c3=1*ones(1,41);
for i=1:L
    for k=1:40
        if (stable1(i,k)>0)&&(stable1(i,k+1)<1)
            c3(i)=0.1+0.8*0.025*(k-1);
        else
            0;
        end
    end
end

for i=1:L
    for k=1:40
        if (reactive1(i,k)>0)&&(reactive1(i,k+1)<1)
            c2(i)=0.1+0.8*0.025*(k-1);
        else
            0;
        end
    end
end

for k=1:40
    if (reactive0(k)>0)&&(reactive0(k+1)<1)
        c1=0.1+0.8*0.025*(k-1);
    else
        0;
    end
end

c1=c1*ones(1,41);        
      
for i=1:L
    c(1,i)=c1(i);
    c(2,i)=c2(i)-c1(i);
    c(3,i)=c3(i)-c2(i);
    c(4,i)=0.9-c3(i);
end

for i=1:L
       d(i)=10^(0.1*d1(i)-2);
end

figure(1)
a=area(d,c');
a(1).FaceColor = [171,215,229]/255;
a(1).EdgeColor = [0,0,0]/255;
a(2).FaceColor = [103, 186, 214  ]/255;
a(2).EdgeColor = [0,0,0]/255;
a(3).FaceColor = [209,243,218]/255;
a(3).EdgeColor = [0,0,0]/255;
a(4).FaceColor = [244,167,157 ]/255; 
a(4).EdgeColor = [0,0,0]/255;

view(90,90)
xlim([0.01 100])
ylim([0.1 0.9])
set(gca,'xscale','log')
set(gca, 'FontSize',20,'Fontname','Arial')
set(gca, 'XDir', 'reverse');


