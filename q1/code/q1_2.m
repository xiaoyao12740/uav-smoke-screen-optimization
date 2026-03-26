function q1_2()
clear;clc;close all;   
%常量
g=9.805;
v_uav=120;
v_missile=300;
smoke_sink_vel=3;
smoke_radius=10;
effective_time=20;%烟幕有效遮蔽时间
%时间参数（从警戒雷达发现目标开始计时）
t_drop=1.5;%投放时间
t_delay=3.6;%引信延时
t_boom=t_drop+t_delay;%起爆时间
%位置参数
uav_start=[17800,0,1800];
missile_start=[20000,0,2000];
fake_target=[0,0,0];
true_target=[0,200,5];%圆柱质心
%无人机飞行方向（指向假目标，水平面内）
drone_dir=fake_target-uav_start;
drone_dir(3)=0;
drone_dir=drone_dir/norm(drone_dir);
%导弹飞行方向（指向假目标）
missile_dir=fake_target-missile_start;
missile_dir=missile_dir/norm(missile_dir);
%计算投弹点
p_drop=uav_start+v_uav*t_drop*drone_dir;
%计算起爆点（平抛运动）
%水平位移（与无人机同速）
horiz_displacement=v_uav*t_delay*drone_dir(1:2);
%竖直位移（自由落体）
vert_displacement=-0.5*g*t_delay^2;
p_boom=[p_drop(1:2)+horiz_displacement,p_drop(3)+vert_displacement];
%仿真时间设置（从起爆开始到起爆后20秒）
dt=0.001;
t_start_sim=t_boom;%仿真开始时间（起爆时刻）
t_end_sim=t_boom+effective_time;%仿真结束时间
t_sim=t_start_sim:dt:t_end_sim;
n_steps=length(t_sim);
%初始化
shading_flag=false(1,n_steps);
fprintf('投弹点坐标: (%.1f, %.1f, %.1f)\n',p_drop(1),p_drop(2),p_drop(3));
fprintf('起爆点坐标: (%.1f, %.1f, %.1f)\n',p_boom(1),p_boom(2),p_boom(3));
fprintf('起爆时刻: %.1f 秒\n',t_boom);
fprintf('\n');
for i=1:n_steps
    t_global=t_sim(i);%全局时间（从警戒开始）
    %烟幕中心位置（从起爆开始匀速下沉）
    time_since_boom=t_global-t_boom;
    smoke_pos=p_boom-[0,0,smoke_sink_vel*time_since_boom];
    %导弹位置（从初始位置飞向假目标）
    missile_pos=missile_start+v_missile*t_global*missile_dir;
    %计算烟幕中心到导弹-真目标视线的最短距离
    d=point_to_segment_distance(smoke_pos,missile_pos,true_target);
    %判断是否遮蔽（距离≤10米）
    shading_flag(i)=(d<=smoke_radius);
end
%计算遮蔽时间段和总时长
[intervals,total_shading]=find_intervals(t_sim,shading_flag);
%输出结果（与代码3格式一致）
fprintf('遮蔽时间区间（单位：s）:\n');
disp(intervals);
fprintf('总遮蔽时间：%.6f 秒\n',total_shading);
%可视化验证
plot_results(t_sim,shading_flag,intervals);
end
function d=point_to_segment_distance(point,segment_start,segment_end)
%计算点到线段的最短距离
segment_vec=segment_end-segment_start;
point_vec=point-segment_start;
%计算投影参数
t=dot(point_vec,segment_vec)/dot(segment_vec,segment_vec);
t=max(0,min(1,t));%限制在线段范围内
%计算最近点
closest_point=segment_start+t*segment_vec;
%计算距离
d=norm(point-closest_point);
end
function [intervals,total]=find_intervals(t,flags)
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
function plot_results(t,flags,intervals)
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
title('烟幕遮蔽时间区间');
grid on;
ylim([-0.1,1.1]);
set(gca,'YTick',[0,1],'YTickLabel',{'未遮蔽','遮蔽'});
fprintf('\n可视化图表已生成，显示遮蔽时间段。\n');
end