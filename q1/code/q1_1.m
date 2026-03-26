function q1_1()
clear;clc;close all;   
%常量
g=9.805;
v_uav=120;
v_missile=300;
smoke_sink_vel=3;
smoke_radius=10;
effective_time=20;
%时间参数
t_drop=1.5;
t_delay=3.6;
t_boom=t_drop+t_delay;
%位置参数
uav_start=[17800,0,1800];
missile_start=[20000,0,2000];
fake_target=[0,0,0];
%圆柱目标的外接球参数
sphere_center=[0,200,5];%圆柱中心点
sphere_radius=sqrt(7^2+5^2);%外接球半径≈8.60m
fprintf('圆柱目标外接球参数:\n');
fprintf('球心位置: (%.1f, %.1f, %.1f)\n',sphere_center(1),sphere_center(2),sphere_center(3));
fprintf('球半径: %.3f m\n',sphere_radius);
fprintf('有效遮蔽距离: %.3f m (烟幕半径 + 外接球半径)\n\n',smoke_radius+sphere_radius);
%无人机飞行方向
drone_dir=fake_target-uav_start;
drone_dir(3)=0;
drone_dir=drone_dir/norm(drone_dir);
%导弹飞行方向
missile_dir=fake_target-missile_start;
missile_dir=missile_dir/norm(missile_dir);
%计算投弹点和起爆点
p_drop=uav_start+v_uav*t_drop*drone_dir;
horiz_displacement=v_uav*t_delay*drone_dir(1:2);
vert_displacement=-0.5*g*t_delay^2;
p_boom=[p_drop(1:2)+horiz_displacement,p_drop(3)+vert_displacement];
%仿真时间设置
dt=0.01;
t_sim=t_boom:dt:t_boom+effective_time;
%初始化
shading_flag=false(1,length(t_sim));
fprintf('投弹点坐标: (%.1f, %.1f, %.1f)\n',p_drop(1),p_drop(2),p_drop(3));
fprintf('起爆点坐标: (%.1f, %.1f, %.1f)\n',p_boom(1),p_boom(2),p_boom(3));
fprintf('起爆时刻: %.1f 秒\n\n',t_boom);
%主循环
for i=1:length(t_sim)
    t_global=t_sim(i);
    time_since_boom=t_global-t_boom;
    %烟幕中心位置
    smoke_pos=p_boom-[0,0,smoke_sink_vel*time_since_boom];
    %导弹位置
    missile_pos=missile_start+v_missile*t_global*missile_dir;
    %使用外接球近似计算最小距离
    d_min=sphere_approximation_distance(smoke_pos,missile_pos,sphere_center,sphere_radius);
    %判断遮蔽(距离≤烟幕半径+外接球半径)
    shading_flag(i)=(d_min<=smoke_radius);
end
%计算遮蔽区间
[intervals,total_shading]=find_shading_intervals(t_sim,shading_flag);
%输出结果
fprintf('遮蔽时间区间（单位：s）:\n');
disp(intervals);
fprintf('总遮蔽时间：%.6f 秒\n',total_shading);
%可视化
plot_shading_intervals(t_sim,shading_flag,intervals);
end
function d_min=sphere_approximation_distance(smoke_pos,missile_pos,sphere_center,sphere_radius)
%使用外接球近似计算最小距离
%计算烟幕中心到导弹-球心视线的最短距离
d=point_to_segment_distance(smoke_pos,missile_pos,sphere_center);
%调整距离：减去外接球半径
d_min=d-sphere_radius;
end
function d=point_to_segment_distance(point,seg_start,seg_end)
%计算点到线段的最短距离
seg_vec=seg_end-seg_start;
point_vec=point-seg_start;
t=dot(point_vec,seg_vec)/dot(seg_vec,seg_vec);
t=max(0,min(1,t));
closest_point=seg_start+t*seg_vec;
d=norm(point-closest_point);
end
function [intervals,total]=find_shading_intervals(t,flags)
%找出连续的遮蔽区间
intervals=[];
total=0;
in_interval=false;
start_time=0;
for i=1:length(t)
    if flags(i)&&~in_interval
        %进入遮蔽区间
        in_interval=true;
        start_time=t(i);
    elseif ~flags(i)&&in_interval
        %离开遮蔽区间
        in_interval=false;
        end_time=t(i-1);
        intervals=[intervals;start_time,end_time];
        total=total+(end_time-start_time);
    end
end
%处理最后一个区间
if in_interval
    intervals=[intervals;start_time,t(end)];
    total=total+(t(end)-start_time);
end
end
function plot_shading_intervals(t,flags,intervals)
%可视化遮蔽时间段
figure;
plot(t,double(flags),'b-','LineWidth',2);
hold on;
%标记遮蔽区间
for i=1:size(intervals,1)
    area([intervals(i,1),intervals(i,2)],[1,1],'FaceColor','g','FaceAlpha',0.3,'EdgeColor','none');
end
xlabel('时间 (s)');
ylabel('遮蔽状态');
title('烟幕遮蔽时间区间 (外接球近似)');
grid on;
ylim([-0.1,1.1]);
set(gca,'YTick',[0,1],'YTickLabel',{'未遮蔽','遮蔽'});
%标记起爆时刻
line([t(1),t(1)],[0,1],'Color','r','LineStyle','--','LineWidth',1.5);
text(t(1)+0.1,0.5,'起爆时刻','Color','r','VerticalAlignment','bottom');
fprintf('\n可视化图表已生成，显示遮蔽时间段。\n');
end