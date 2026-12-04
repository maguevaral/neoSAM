% get rid of old information
hold off
clear all

% read grid 1 vertices
fid=fopen('fort.111','r');
a=fscanf(fid,'%g %g %g %g',[4 inf]);
fclose(fid);
nx1=max(a(1,:));
ny1=max(a(2,:));
x1=zeros(nx1,ny1);
y1=zeros(nx1,ny1);
for i=1:nx1*ny1
    x1(a(1,i),a(2,i))=a(4,i);
    y1(a(1,i),a(2,i))=a(3,i);
end

% read grid 1 vertices
fid=fopen('fort.222','r');
a=fscanf(fid,'%g %g %g %g',[4 inf]);
fclose(fid);
nx2=max(a(1,:));
ny2=max(a(2,:));
x2=zeros(nx2,ny2);
y2=zeros(nx2,ny2);
for i=1:nx2*ny2
    x2(a(1,i),a(2,i))=a(4,i);
    y2(a(1,i),a(2,i))=a(3,i);
end

% compute areas
a=zeros(nx1-1,ny1-1);
for i=1:nx1-1
    for j=1:ny1-1
        x(1)=x1(i  ,j  );
        y(1)=y1(i  ,j  );
        x(2)=x1(i+1,j  );
        y(2)=y1(i+1,j  );
        x(3)=x1(i+1,j+1);
        y(3)=y1(i+1,j+1);
        x(4)=x1(i  ,j+1);
        y(4)=y1(i  ,j+1);
        tmp=polyarea(x,y);
        a(i,j)=tmp(1);
    end
end
a
sum(sum(a))

% plot grids
plot(x1,y1,'r');
hold on;
plot(x1',y1','r');
plot(x2,y2,'b');
plot(x2',y2','b');

% create sections
x3=x1;
y3=y1;
% corners
x3(  1,  1)=x2(  1,  1);
y3(  1,  1)=y2(  1,  1);
x3(nx1,  1)=x2(nx2,  1);
y3(nx1,  1)=y2(nx2,  1);
x3(nx1,ny1)=x2(nx2,ny2);
y3(nx1,ny1)=y2(nx2,ny2);
x3(  1,ny1)=x2(  1,ny2);
y3(  1,ny1)=y2(  1,ny2);
% left/right side
for j=2:ny1-1
    s=(0-x3(1,j))/(x3(2,j)-x3(1,j));
    x3(1,j)=x3(1,j)+s*(x3(2,j)-x3(1,j));
    y3(1,j)=y3(1,j)+s*(y3(2,j)-y3(1,j));
    s=(1-x3(nx1,j))/(x3(nx1-1,j)-x3(nx1,j));
    x3(nx1,j)=x3(nx1,j)+s*(x3(nx1-1,j)-x3(nx1,j));
    y3(nx1,j)=y3(nx1,j)+s*(y3(nx1-1,j)-y3(nx1,j));
end
% top/bottom side
for i=2:nx1-1
    s=(0-y3(i,1))/(y3(i,2)-y3(i,1));
    x3(i,1)=x3(i,1)+s*(x3(i,2)-x3(i,1));
    y3(i,1)=y3(i,1)+s*(y3(i,2)-y3(i,1));
    s=(1-y3(i,ny1))/(y3(i,ny1-1)-y3(i,ny1));
    x3(i,ny1)=x3(i,ny1)+s*(x3(i,ny1-1)-x3(i,ny1));
    y3(i,ny1)=y3(i,ny1)+s*(y3(i,ny1-1)-y3(i,ny1));
end
    
% plot sections
plot(x3,y3,'g');
plot(x3',y3','g');

% compute areas
a=zeros(nx1-1,ny1-1);
for i=1:nx1-1
    for j=1:ny1-1
        x(1)=x3(i  ,j  );
        y(1)=y3(i  ,j  );
        x(2)=x3(i+1,j  );
        y(2)=y3(i+1,j  );
        x(3)=x3(i+1,j+1);
        y(3)=y3(i+1,j+1);
        x(4)=x3(i  ,j+1);
        y(4)=y3(i  ,j+1);
        tmp=polyarea(x,y);
        a(i,j)=tmp(1);
    end
end
a
sum(sum(a))
