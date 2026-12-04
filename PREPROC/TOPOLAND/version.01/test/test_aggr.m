% get rid of old information
clf
hold on
clear all

% read grid 1
fid=fopen('fort.444','r');
[ny1,count]=fscanf(fid,'%g',1);
[nx1,count]=fscanf(fid,'%g',1);
[y1,count]=fscanf(fid,'%g',[ny1 nx1]);
[x1,count]=fscanf(fid,'%g',[ny1 nx1]);

% read grid 2
fid=fopen('fort.555','r');
[ny2,count]=fscanf(fid,'%g',1);
[nx2,count]=fscanf(fid,'%g',1);
[y2,count]=fscanf(fid,'%g',[ny2 nx2]);
[x2,count]=fscanf(fid,'%g',[ny2 nx2]);

% plot grid 1
for j=1:10:ny1-1
    for i=1:10:nx1-1
        x(1)=x1(j,i);
        y(1)=y1(j,i);
        x(2)=x1(j,i+1);
        y(2)=y1(j,i+1);
        plot(x,y);
        x(1)=x1(j,i);
        y(1)=y1(j,i);
        x(2)=x1(j+1,i);
        y(2)=y1(j+1,i);
        plot(x,y);
    end
end

% plot grid 2
for j=1:1:ny2-1
    for i=1:1:nx2-1
        x(1)=x2(j,i);
        y(1)=y2(j,i);
        x(2)=x2(j,i+1);
        y(2)=y2(j,i+1);
        plot(x,y);
        x(1)=x2(j,i);
        y(1)=y2(j,i);
        x(2)=x2(j+1,i);
        y(2)=y2(j+1,i);
        plot(x,y);
    end
end
