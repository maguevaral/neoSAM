% get rid of old information
clf
hold on
clear all

% read grid 1 vertices
fid=fopen('fort.333','r');
c=0;
while ( 0 == 0 )
    [n,count]=fscanf(fid,'%g',1);
    if count~=1
        break
    end
    [a,count]=fscanf(fid,'%g %g',[2 n]);
    if n~=5
        continue
    end
    c=c+1;
    x=a(1,:);
    y=a(2,:);
    x(n+1)=x(1);
    y(n+1)=y(1);
    plot(x,y);
        
end
fclose(fid);
