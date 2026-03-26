function tryq1_3()
%该版本为源代码的绘制、分析与检验的新版本
%情形3：真圆柱（侧面+顶环采样）；仿真止于消散；近区三维图确保圆柱清晰可见
clear;clc;close all;
%常量
g=9.805;v_uav=120;v_msl=300;v_sink=3;R_smoke=10;T_eff=20;
t_drop=1.5;t_delay=3.6;t_boom=t_drop+t_delay;
uav0=[17800,0,1800];msl0=[20000,0,2000];fake=[0,0,0];
%圆柱参数：底心(0,200,0),R=7,H=10
cx=0;cy=200;R=7;H=10;
dir_uav=fake-uav0;dir_uav(3)=0;dir_uav=dir_uav/norm(dir_uav);
dir_msl=fake-msl0;dir_msl=dir_msl/norm(dir_msl);
p_drop=uav0+v_uav*t_drop*dir_uav;
p_boom=[p_drop(1:2)+v_uav*t_delay*dir_uav(1:2),p_drop(3)-0.5*g*t_delay^2];
t_ground=t_boom+p_boom(3)/v_sink;
t_fade=t_boom+T_eff;t_end=t_fade;
dt=0.01;t=(0:dt:t_end)';n=numel(t);
msl=msl0+v_msl*t.*dir_msl;
uav=uav0+v_uav*t.*dir_uav;uav(:,3)=uav0(3);
%遮蔽弹/烟幕中心
dev=nan(n,3);state=strings(n,1);
for i=1:n
    ti=t(i);
    if ti<t_drop
        dev(i,:)=uav(i,:);state(i)="未发射";
    elseif ti<=t_boom
        tau=ti-t_drop;
        dev(i,:)=[p_drop(1:2)+v_uav*tau*dir_uav(1:2),p_drop(3)-0.5*g*tau^2];
        state(i)="飞行(弹)";
    else
        dev(i,:)=[p_boom(1:2),p_boom(3)-v_sink*(ti-t_boom)];
        state(i)="生效(烟)";
    end
end
%圆柱侧面+顶环采样（矢量化）
Ntheta=120;Nz=11;th=linspace(0,2*pi,Ntheta);zz=linspace(0,H,Nz);
[TH,ZZ]=meshgrid(th,zz);X=cx+R*cos(TH);Y=cy+R*sin(TH);Z=ZZ;
cyl_pts=[X(:),Y(:),Z(:)];%侧面
cyl_pts=[cyl_pts;cx+R*cos(th)',cy+R*sin(th)',H*ones(numel(th),1)];%顶环
%判距：d=min_p||(A+t*(P-A))-D||，其中P∈采样点集合
dmin=nan(n,1);shade=false(n,1);
for i=1:n
    if t(i)>=t_boom
        dmin(i)=min_distance_to_segments(dev(i,:),msl(i,:),cyl_pts);
        shade(i)=(dmin(i)<=R_smoke);
    end
end
f_dmin=@(tt)min_distance_to_segments(dev_at(tt),msl_at(tt),cyl_pts);
[intervals,total]=refine_intervals(t,shade,f_dmin,R_smoke);
print_key_times("圆柱侧面",t_drop,t_boom,t_ground,t_fade,@msl_at,@dev_at);
print_shade(intervals,total);
xlsx='q1_outputs.xlsx';sheet='Case3_圆柱';
write_log_xlsx(xlsx,sheet,t,state,msl,uav,dev,dmin,shade,t_drop,t_boom,t_ground,t_fade,total,intervals);
%近区三维：真目标圆柱
plot3_zoom_cylinder('Case3_近区_真目标',[cx,cy],R,H,@msl_full,@uav_full);
plot3_zoom_fake('Case3_近区_假目标',@msl_full,@uav_full);
plot_timeline('Case3_圆柱',t,shade,intervals,t_drop,t_boom, ...
    (t_ground<=t_fade)*t_ground + (t_ground>t_fade)*nan,t_fade);
%内部函数
    function p=msl_at(tt),p=msl0+v_msl*tt*dir_msl;end
    function p=uav_at(tt),p=uav0+v_uav*tt*dir_uav;p(3)=uav0(3);end
    function p=dev_at(tt)
        if tt<t_drop,p=uav_at(tt);
        elseif tt<=t_boom
            tau=tt-t_drop;p=[p_drop(1:2)+v_uav*tau*dir_uav(1:2),p_drop(3)-0.5*g*tau^2];
        else,p=[p_boom(1:2),p_boom(3)-v_sink*(tt-t_boom)];
        end
    end
    function P=msl_full(T),P=msl0+v_msl*T.*dir_msl;end
    function P=uav_full(T),P=uav0+v_uav*T.*dir_uav;P(:,3)=uav0(3);end
end
%通用工具（与前同） 
function dmin=min_distance_to_segments(P,A,ends)
V=ends-A;denom=sum(V.^2,2);
T=((P(1)-A(1))*V(:,1)+(P(2)-A(2))*V(:,2)+(P(3)-A(3))*V(:,3))./denom;
T=max(0,min(1,T));CP=A+V.*T;D=CP-P;dists=sqrt(sum(D.^2,2));dmin=min(dists);
end
function [intervals,total]=refine_intervals(t,flag,f_dmin,rad)
intervals=[];total=0;in=false;n=numel(t);
for i=2:n
    if ~in && flag(i) && ~flag(i-1),st=refine_cross(t(i-1),t(i),f_dmin,rad);in=true;
    elseif in && ~flag(i) && flag(i-1),ed=refine_cross(t(i-1),t(i),f_dmin,rad);intervals=[intervals;st,ed];total=total+(ed-st);in=false;
    end
end
if in,intervals=[intervals;st,t(end)];total=total+(t(end)-st);end
end
function tc=refine_cross(tL,tR,f,rad)
dL=f(tL)-rad;dR=f(tR)-rad;
if dL==0,tc=tL;return;end
if dR==0,tc=tR;return;end
if dL*dR>0,DL=f(tL);DR=f(tR);if DR~=DL,tc=tL+(rad-DL)*(tR-tL)/(DR-DL);else,tc=(tL+tR)/2;end;return;end
for k=1:60
    tm=0.5*(tL+tR);dm=f(tm)-rad;
    if dm==0,tc=tm;return;end
    if dm*dL<0,tR=tm;dR=dm;else,tL=tm;dL=dm;end
    if (tR-tL)<1e-4,break;end
end
tc=0.5*(tL+tR);
end
function print_key_times(tag,t_drop,t_boom,t_ground,t_fade,fh_msl,fh_dev)
fprintf('—— [%s] 关键时刻坐标 ——\n',tag);
T=[t_drop,t_boom,t_fade];L=["投放","起爆","消散"];
for k=1:numel(T)
    tk=T(k);pm=fh_msl(tk);pd=fh_dev(tk);
    fprintf('%s t=%.3f s | 导弹:(%.3f, %.3f, %.3f) | 遮蔽弹:(%.3f, %.3f, %.3f)\n',L(k),tk,pm(1),pm(2),pm(3),pd(1),pd(2),pd(3));
end
if t_ground<=t_fade,pg=fh_msl(t_ground);dg=fh_dev(min(t_ground,t_fade));
    fprintf('落地 t=%.3f s | 导弹:(%.3f, %.3f, %.3f) | 遮蔽弹:(%.3f, %.3f, %.3f)\n',t_ground,pg(1),pg(2),pg(3),dg(1),dg(2),dg(3));
else,fprintf('落地：不发生（烟幕已于 t=%.3f s 消散）\n',t_fade);end
end
function print_shade(intervals,total)
if isempty(intervals),fprintf('遮蔽区间：无\n总遮蔽时间：0.000 s\n');
else,fprintf('遮蔽区间：\n');disp(array2table(intervals,'VariableNames',{'开始t','结束t'}));fprintf('总遮蔽时间：%.3f s\n',total);end
end
function write_log_xlsx(xlsx,sheet,t,state,msl,uav,dev,dmin,shade,t_drop,t_boom,t_ground,t_fade,total,intervals)
n=numel(t);
T=table(t,state,msl(:,1),msl(:,2),msl(:,3),uav(:,1),uav(:,2),uav(:,3),dev(:,1),dev(:,2),dev(:,3),dmin,shade,...
'VariableNames',{'t_s','状态','M_x','M_y','M_z','U_x','U_y','U_z','D_x','D_y','D_z','dmin','遮蔽'});writetable(T,xlsx,'Sheet',sheet);
S=table(t_drop,t_boom,(t_ground<=t_fade)*t_ground + (t_ground>t_fade)*NaN,t_fade,total,...
'VariableNames',{'投放t','起爆t','落地t(若发生)','消散t','总遮蔽(s)'});writetable(S,xlsx,'Sheet',[sheet '_概览']);
if ~isempty(intervals),TI=array2table(intervals,'VariableNames',{'开始t','结束t'});writetable(TI,xlsx,'Sheet',[sheet '_区间']);end
end
function plot3_zoom_cylinder(tag,center,R,H,msl_full,uav_full)
msl0=[20000,0,2000];t_fake_all=norm(msl0-[0,0,0])/300;T=linspace(t_fake_all-8,t_fake_all+8,200)';
M=msl_full(T);U=uav_full(max(T,0));
f=figure('Color','w');hold on;grid on;axis equal;
[XC,YC,ZC]=cylinder(R,120);ZC=ZC*H;surf(XC+center(1),YC+center(2),ZC,'FaceAlpha',0.2,'EdgeColor','none');
th=linspace(0,2*pi,200);
plot3(center(1)+R*cos(th),center(2)+R*sin(th),zeros(size(th)),'k:');
plot3(center(1)+R*cos(th),center(2)+R*sin(th),H*ones(size(th)),'k:');
plot3(M(:,1),M(:,2),M(:,3),'LineWidth',1.4);
plot3(U(:,1),U(:,2),U(:,3),'LineWidth',1.2);
xlabel('x/m');ylabel('y/m');zlabel('z/m');title([tag '（目标=圆柱）']);
set_box([center(1),center(2),H/2],300);view(45,22);saveas(f,[tag '.png']);
end
function plot3_zoom_fake(tag,msl_full,uav_full)
msl0=[20000,0,2000];t_fake_all=norm(msl0-[0,0,0])/300;T=linspace(t_fake_all-8,t_fake_all+8,200)';
M=msl_full(T);U=uav_full(max(T,0));
f=figure('Color','w');hold on;grid on;axis equal;
plot3(0,0,0,'kp','MarkerSize',12,'LineWidth',1.2);
plot3(M(:,1),M(:,2),M(:,3),'LineWidth',1.4);
plot3(U(:,1),U(:,2),U(:,3),'LineWidth',1.2);
xlabel('x/m');ylabel('y/m');zlabel('z/m');title([tag '（围绕假目标）']);
set_box([0,0,0],300);view(45,22);saveas(f,[tag '.png']);
end
function set_box(center,half)
xlim([center(1)-half,center(1)+half]);ylim([center(2)-half,center(2)+half]);zlim([max(center(3)-half,0),center(3)+half]);
end
function plot_timeline(tag,t,shade,intervals,t_drop,t_boom,t_ground_opt,t_fade)
f=figure('Color','w');hold on;grid on;ylim([-0.1 1.1]);
plot(t,double(shade),'LineWidth',1.6);
for i=1:size(intervals,1),area([intervals(i,1),intervals(i,2)],[1,1],'FaceAlpha',0.25,'EdgeColor','none');end
xline(t_drop,'--');xline(t_boom,'--');if ~isnan(t_ground_opt),xline(t_ground_opt,':');end;xline(t_fade,'--');
text(t_drop,1.02,'投放');text(t_boom,1.02,'起爆');if ~isnan(t_ground_opt),text(t_ground_opt,1.02,'落地');end;text(t_fade,1.02,'消散');
yticks([0 1]);yticklabels({'未遮蔽','遮蔽'});xlabel('t/s');ylabel('遮蔽状态');title([tag '：遮蔽时间轴']);
saveas(f,[tag '_时间轴.png']);
end