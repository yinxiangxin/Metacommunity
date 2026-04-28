function [A]=ecosystem(n,c,sigma,p1,p2,p3)
% Generating species interaction matrices.
% n: number of species
% c: connectance probability
% sigma: standard deviation 
% p1: proportion of random interactions
% p2: proportion of predator–prey interactions
% p3: proportion of competitive interactions
% 1−p1−p2−p3: proportion of mutualistic interactions


A=zeros(n);
B=rand(n,n)<c;
C=rand(n,n);
D=rand(n,n);

for i=1:n
  for j=i+1:n
      if (p1<C(i,j))&&(C(i,j)<p2+p1)&&(D(i,j)<0.5)
         A(i,j)=abs(sigma*randn(1,1))*B(i,j); 
         A(j,i)=-abs(sigma*randn(1,1))*B(i,j);
         elseif (p1<C(i,j))&&(C(i,j)<p2+p1)&&(D(i,j)>0.5)
             A(j,i)=abs(sigma*randn(1,1))*B(i,j);
             A(i,j)=-abs(sigma*randn(1,1))*B(i,j);
             elseif (p2+p1<C(i,j))&&(C(i,j)<p3+p2+p1)
                 A(i,j)=-abs(sigma*randn(1,1))*B(i,j);
                 A(j,i)=-abs(sigma*randn(1,1))*B(i,j);
                 elseif  C(i,j)>p3+p2+p1
                     A(i,j)=abs(sigma*randn(1,1))*B(i,j);
                     A(j,i)=abs(sigma*randn(1,1))*B(i,j);
      else
          A(i,j)=sigma*randn(1,1)*B(i,j);
          A(j,i)=sigma*randn(1,1)*B(j,i);
      end
  end
end

end