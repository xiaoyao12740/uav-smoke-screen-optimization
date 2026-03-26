function q1_3()
clear;clc;close all;   
%常量 
g=9.805;v_uav=120;v_missile=300;
smoke_sink_vel=3;%烟幕中心下沉速度
smoke_radius=10;%有效遮蔽半径
effective_time=20;%起爆后有效时间
%时间参数（从警戒雷达发现目标开始计时）
t_drop=1.5;%投放时刻
t_delay=3.6;%引信延时
t_boom=t_drop+t_delay;%起爆时刻
%位置参数 
uav_start=[17800,0,1800];
missile_start=[20000,0,2000];
fake_target=[0,0,0];
%真目标为圆柱：底面圆心(0,200,0)，半径7m，高10m（z∈[0,10]）
cyl_cx=0;cyl_cy=200;cyl_R=7;cyl_H=10;
%无人机与导弹方向 
drone_dir=fake_target-uav_start;drone_dir(3)=0;drone_dir=drone_dir/norm(drone_dir);
missile_dir=fake_target-missile_start;missile_dir=missile_dir/norm(missile_dir);
%投弹点与起爆点（平抛 + 竖直自由落体）
p_drop=uav_start+v_uav*t_drop*drone_dir;
horiz_disp=v_uav*t_delay*drone_dir(1:2);
vert_disp=-0.5*g*t_delay^2;
p_boom=[p_drop(1:2)+horiz_disp,p_drop(3)+vert_disp];
%仿真设置 
dt=0.01;%基本步长（够细 + 便于提速）
t_sim=t_boom:dt:(t_boom+effective_time);
n_steps=length(t_sim);
%预生成圆柱表面与顶面的采样点（矢量化计算）
%角向与高度向采样密度可按需要调节：Ntheta∈[36,144]，Nz∈[6,21]
Ntheta=90;Nz=11;
thetas=linspace(0,2*pi,Ntheta);
zs=linspace(0,cyl_H,Nz);
[TH,ZZ]=meshgrid(thetas,zs);
CX=cyl_cx+cyl_R*cos(TH);CY=cyl_cy+cyl_R*sin(TH);
cyl_pts=[CX(:),CY(:),ZZ(:)];%Nx3，覆盖圆柱侧面 + 顶面环
%注：底面仅一圈边界，不额外采样内点，因遮蔽按"任一点"已足够
%主循环：判定遮蔽 
shading_flag=false(1,n_steps);
fprintf('投弹点坐标: (%.1f, %.1f, %.1f)\n',p_drop(1),p_drop(2),p_drop(3));
fprintf('起爆点坐标: (%.1f, %.1f, %.1f)\n',p_boom(1),p_boom(2),p_boom(3));
fprintf('起爆时刻: %.1f 秒\n\n',t_boom);
for i=1:n_steps
    t_now=t_sim(i);
    time_since_boom=t_now-t_boom;
    %烟幕中心位置（起爆后匀速下沉）
    smoke_pos=p_boom-[0,0,smoke_sink_vel*time_since_boom];
    %导弹位置（始终沿指向假目标的直线匀速）
    missile_pos=missile_start+v_missile*t_now*missile_dir;
    %计算到"导弹—圆柱上各采样点"的线段最小距离的最小值
    dmin=min_distance_to_segments(smoke_pos,missile_pos,cyl_pts);
    %遮蔽判定
    shading_flag(i)=(dmin<=smoke_radius);
end
%边界细化：把0/1跳变处用二分法将端点精修到 ~1e-4 s 
f_dmin=@(t)dmin_to_cylinder_at_time(t,p_boom,t_boom,smoke_sink_vel,...
                                    missile_start,v_missile,missile_dir,cyl_pts);
[intervals,total_shading]=find_intervals_refined(t_sim,shading_flag,f_dmin,smoke_radius);
%输出 
fprintf('遮蔽时间区间（单位：s）:\n');disp(intervals);
fprintf('总遮蔽时间：%.6f 秒\n',total_shading);
%可视化 
plot_results(t_sim,shading_flag,intervals);
fprintf('\n可视化图表已生成，显示遮蔽时间段。\n');
end
%矢量化：点到多条线段（同一段起点，不同终点）的最小距离的最小值
function dmin=min_distance_to_segments(point,seg_start,seg_ends)
%seg_ends: Nx3，每个终点和seg_start构成一条线段
V=seg_ends-seg_start;%Nx3线段向量
denom=sum(V.^2,2);%Nx1
P=point-seg_start;%1x3
t=(V(:,1)*P(1)+V(:,2)*P(2)+V(:,3)*P(3))./denom;%Nx1投影参数
t=max(0,min(1,t));%限制到[0,1]
CP=seg_start+V.*t;%Nx3最近点
D=CP-point;%Nx3
dists=sqrt(sum(D.^2,2));%Nx1
dmin=min(dists);
end
%给定时刻t的"烟幕中心到导弹-圆柱点线段"的最小距离（用于端点细化） 
function dmin=dmin_to_cylinder_at_time(t,p_boom,t_boom,sink_vel,...
                                       missile_start,v_missile,missile_dir,cyl_pts)
smoke_pos=p_boom-[0,0,sink_vel*(t-t_boom)];
missile_pos=missile_start+v_missile*t*missile_dir;
dmin=min_distance_to_segments(smoke_pos,missile_pos,cyl_pts);
end
%用二分法细化遮蔽区间端点（把dt级的跳变精到 ~1e-4 s）
function [intervals,total]=find_intervals_refined(t,flags,f_dmin,rad)
intervals=[];total=0;in=false;n=length(t);
for i=2:n
    if ~in && flags(i) && ~flags(i-1)
        tL=t(i-1);tR=t(i);t_cross=refine_cross(tL,tR,f_dmin,rad);
        start_time=t_cross;in=true;
    elseif in && ~flags(i) && flags(i-1)
        tL=t(i-1);tR=t(i);t_cross=refine_cross(tL,tR,f_dmin,rad);
        end_time=t_cross;intervals=[intervals;start_time,end_time];
        total=total+(end_time-start_time);in=false;
    end
end
if in
    %若最后仍在遮蔽中，则以t(end)作为右端（可选再外推，不必）
    intervals=[intervals;start_time,t(end)];
    total=total+(t(end)-start_time);
end
end
function tc=refine_cross(tL,tR,f_dmin,rad)
%在[tL,tR]内寻找dmin(t)=rad的交点；若无严格换号，则用一次线性插值兜底
dL=f_dmin(tL)-rad;dR=f_dmin(tR)-rad;
if dL==0,tc=tL;return;end
if dR==0,tc=tR;return;end
if dL*dR>0
    %兜底：线性插值（近似）
    DL=f_dmin(tL);DR=f_dmin(tR);
    if DR~=DL,tc=tL+(rad-DL)*(tR-tL)/(DR-DL);
    else,tc=(tL+tR)/2;
    end
    return
end
%二分
for k=1:30
    tm=0.5*(tL+tR);
    dm=f_dmin(tm)-rad;
    if dm==0,tc=tm;return;end
    if dm*dL<0,tR=tm;dR=dm;else,tL=tm;dL=dm;end
    if (tR-tL)<1e-4,break;end
end
tc=0.5*(tL+tR);
end
%可视化 
function plot_results(t,flags,intervals)
figure;plot(t,double(flags),'b-','LineWidth',2);hold on;
for i=1:size(intervals,1)
    area([intervals(i,1),intervals(i,2)],[1,1],'FaceColor',[0.2 0.8 0.2],...
         'FaceAlpha',0.3,'EdgeColor','none');
end
xlabel('时间 (s)');ylabel('遮蔽状态');title('烟幕遮蔽时间区间');
grid on;ylim([-0.1,1.1]);set(gca,'YTick',[0,1],'YTickLabel',{'未遮蔽','遮蔽'});
end