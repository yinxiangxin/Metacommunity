clc
clear

n=100;
s=1;
sigma=0.2;
d1=0:1:40;
c=0.4;
L=length(d1);
loop=500;
p1=1;
p2=0;
p3=0;

for i=1:L
       d=10^(0.1*d1(i)-2);
    for k=1:20
        m=k;
        parfor j=1:loop
             A=metametacommunity(m,n,c,sigma,s,d,p1,p2,p3);
             st(i,k,j)=max(real(eig(A)));
             re(i,k,j)=0.5*max(real(eig(A+A')));
        end
        stable(i,k)=mean(st(i,k,:));
        reactive(i,k)=mean(re(i,k,:));
    end
    i
end
               
for i=1:L     
    for k=1:20
        if stable(i,k)>0
            stable1(i,k)=0;
        else
            stable1(i,k)=1;
        end
    end
end
        
for i=1:L     
    for k=1:20
        if reactive(i,k)>0
            reactive1(i,k)=0;
        else
            reactive1(i,k)=1;
        end
    end
end

c2=1*ones(1,20);
c3=1*ones(1,20);
for i=1:L
    for k=1:19
        if (stable1(i,k)>0)&&(stable1(i,k+1)<1)
            c3(i)=k;
        else
            0;
        end
    end
end

for i=1:L
    for k=1:19
        if (reactive1(i,k)>0)&&(reactive1(i,k+1)<1)
            c2(i)=k;
        else
            0;
        end
    end
end
    
      
for i=1:L
    c(1,i)=c2(i);
    c(2,i)=c3(i)-c2(i);
    c(3,i)=20-c3(i);
end

for i=1:L
       d(i)=10^(0.1*d1(i)-2);
end

figure(1)
a=area(d,c');
a(1).FaceColor = [244,167,157 ]/255;
a(1).EdgeColor = [0,0,0]/255;
a(2).FaceColor =  [209,243,218]/255;
a(2).EdgeColor = [0,0,0]/255;
a(3).FaceColor = [103, 186, 214  ]/255;
a(3).EdgeColor = [0,0,0]/255;

view(90,90)
xlim([0.01 100])
ylim([0 20])
set(gca,'xscale','log')
set(gca, 'FontSize',20,'Fontname','Arial')
set(gca, 'XDir', 'reverse');


