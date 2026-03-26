clear; clc;
%常量与初始状态 
g=9.805;                    %重力加速度（m/s^2）
v_missile=300;            %导弹速度（m/s）
uav_start=[17800,0,1800];  %无人机初始位置
mis_start=[20000,0,2000];  %导弹初始位置
T=[0,200,5];            %真目标位置
u_mis=-mis_start / norm(mis_start);  %导弹方向，指向假目标原点
%导弹在全局时间 t 时的位置（函数句柄）
missile_pos=@(t) mis_start + v_missile * t * u_mis;
%在合适的种子附近进行精细搜索 
dt=0.01;  %小时间步，细化搜索
%一个接近4.7秒的种子
seed=struct('phi',5.0,'v',140.0,'t_drop',0.25,'t_fuse',0.55);
best=struct('T',-Inf,'phi',NaN,'v',NaN,'t_drop',NaN,'t_fuse',NaN);
%在种子附近进行非常细的搜索，估计结果在4.6~4.8秒之间
phi_grid=seed.phi   + (-0.5:0.25:0.5);    %4.5:0.25:5.5 度
drop_grid=seed.t_drop + (-0.06:0.02:0.06); %0.19..0.31 秒
fuse_grid=seed.t_fuse + (-0.08:0.02:0.08); %0.47..0.63 秒
v_grid=140;                              %速度固定为 140 m/s
for phi=phi_grid
    for td=drop_grid
        for tf=fuse_grid
            [Tshade,intervals]=shading_time(phi,v_grid,td,tf,dt,...
                                       uav_start,missile_pos,T,g);
            if Tshade > best.T
                best=struct('T',Tshade,'phi',phi,'v',v_grid,...
                              't_drop',td,'t_fuse',tf,'intervals',intervals);
            end
        end
    end
end
%输出最佳结果
fprintf('最佳遮蔽时间（优化后）：%.3f 秒\n',best.T);
fprintf('无人机航向角 phi=%.2f 度\n',best.phi);
fprintf('无人机飞行速度 v=%.1f m/s\n',best.v);
fprintf('烟幕干扰弹投放时刻 t_drop=%.3f 秒\n',best.t_drop);
fprintf('烟幕干扰弹起爆延时 t_fuse=%.3f 秒\n',best.t_fuse);
%计算并输出关键时刻的位置信息
Pdrop=uav_start + best.v * best.t_drop * [cos(best.phi * pi / 180),sin(best.phi * pi / 180),0]; %投放点
fprintf('投放时无人机坐标： (%.2f,%.2f,%.2f)\n',Pdrop(1),Pdrop(2),Pdrop(3));
t_boom=best.t_drop + best.t_fuse;
Cx=Pdrop(1) + best.v * best.t_fuse * cos(best.phi * pi / 180);
Cy=Pdrop(2) + best.v * best.t_fuse * sin(best.phi * pi / 180);
Cz=Pdrop(3) - 0.5 * g * best.t_fuse^2; %爆炸时刻烟幕干扰弹坐标
fprintf('起爆时烟幕干扰弹坐标： (%.2f,%.2f,%.2f)\n',Cx,Cy,Cz);
%使用实际计算的遮蔽区间输出开始和结束时刻的坐标
if ~isempty(best.intervals)
    %计算所有遮蔽区间的时间信息
    fprintf('遮蔽区间详情：\n');
    for i=1:size(best.intervals,1)
        t_start=best.intervals(i,1);
        t_end=best.intervals(i,2);
        duration=t_end - t_start;
        %计算区间开始时刻的导弹与烟幕干扰弹坐标
        A_start=missile_pos(t_start);
        C_start=[Cx,Cy,Cz - 3 * (t_start - t_boom)];
        fprintf('区间 %d [%.3f-%.3f] s (持续时间: %.3f s):\n',i,t_start,t_end,duration);
        fprintf('开始时刻导弹坐标： (%.2f,%.2f,%.2f)\n',A_start(1),A_start(2),A_start(3));
        fprintf('开始时刻烟幕干扰弹坐标： (%.2f,%.2f,%.2f)\n',C_start(1),C_start(2),C_start(3));
        %计算区间结束时刻的导弹与烟幕干扰弹坐标
        A_end=missile_pos(t_end);
        C_end=[Cx,Cy,Cz - 3 * (t_end - t_boom)];
        fprintf('结束时刻导弹坐标： (%.2f,%.2f,%.2f)\n',A_end(1),A_end(2),A_end(3));
        fprintf('结束时刻烟幕干扰弹坐标： (%.2f,%.2f,%.2f)\n',C_end(1),C_end(2),C_end(3));
        %计算区间中点时刻的导弹与烟幕干扰弹坐标
        t_mid=(t_start + t_end) / 2;
        A_mid=missile_pos(t_mid);
        C_mid=[Cx,Cy,Cz - 3 * (t_mid - t_boom)];
        fprintf('中点时刻导弹坐标： (%.2f,%.2f,%.2f)\n',A_mid(1),A_mid(2),A_mid(3));
        fprintf('中点时刻烟幕干扰弹坐标： (%.2f,%.2f,%.2f)\n',C_mid(1),C_mid(2),C_mid(3));
        fprintf('\n');
    end
    %计算烟幕消散时刻（起爆后20秒）的坐标
    t_dissipate=t_boom + 20;
    A_dissipate=missile_pos(t_dissipate);
    C_dissipate=[Cx,Cy,Cz - 3 * 20];
    fprintf('烟幕消散时刻（%.3f 秒）导弹坐标： (%.2f,%.2f,%.2f)\n',t_dissipate,A_dissipate(1),A_dissipate(2),A_dissipate(3));
    fprintf('烟幕消散时刻（%.3f 秒）烟幕干扰弹坐标： (%.2f,%.2f,%.2f)\n',t_dissipate,C_dissipate(1),C_dissipate(2),C_dissipate(3));
else
    fprintf('没有有效遮蔽区间\n');
end
%辅助函数 
%计算点到线段的最短距离
function d=dist_point_to_seg(A,B,C)
    AB=B - A; AC=C - A;
    s=dot(AC,AB) / max(dot(AB,AB),eps);
    s=max(0,min(1,s));
    H=A + s * AB;
    d=norm(C - H);
end
%计算遮蔽时间
function [Tshade,intervals]=shading_time(phi_deg,v,t_drop,t_fuse,dt,...
                                            uav_start,missile_pos,T,g)
    phi=phi_deg * pi / 180;
    %投放点计算
    Pdrop=uav_start + v * t_drop * [cos(phi),sin(phi),0];
    %爆炸时刻：t_boom=t_drop + t_fuse
    t_boom=t_drop + t_fuse;
    %爆炸点（烟雾中心）
    Cx=Pdrop(1) + v * t_fuse * cos(phi);
    Cy=Pdrop(2) + v * t_fuse * sin(phi);
    Cz=Pdrop(3) - 0.5 * g * t_fuse^2;
    %如果烟雾干扰弹在地下，则无效
    if Cz < 0
        Tshade=0; intervals=[]; return;
    end
    %爆炸后烟雾干扰弹的下沉：匀速下沉3 m/s，水平方向不动
    C_of_t=@(t) [Cx,Cy,Cz - 3 * (t - t_boom)];
    %仅在起爆后20秒内有效
    t1=t_boom; t2=t_boom + 20;
    %扫描时间区间，并计算每一时刻的 f(t)=d(t) - 10
    times=t1:dt:t2;
    f=zeros(size(times));
    for i=1:numel(times)
        t=times(i);
        A=missile_pos(t);
        C=C_of_t(t);
        f(i)=dist_point_to_seg(A,T,C) - 10.0;
    end
    %辅助函数：二分法求解
    function root=bisect(tL,tR,maxit)
        for k=1:maxit
            tm=0.5*(tL + tR);
            AL=missile_pos(tL); CL=C_of_t(tL);
            fL=dist_point_to_seg(AL,T,CL) - 10.0;
            AM=missile_pos(tm); CM=C_of_t(tm);
            fM=dist_point_to_seg(AM,T,CM) - 10.0;
            if fL * fM <=0
                tR=tm;
            else
                tL=tm;
            end
            if abs(tR - tL) < 1e-4,break; end
        end
        root=0.5*(tL + tR);
    end
    %检测 f <=0 的区间，并细化边界
    intervals=[];
    inside=f(1) <=0;
    start_t=times(1);
    for i=2:numel(times)
        if inside
            if f(i) > 0  %离开区间
                tout=bisect(times(i-1),times(i),30);
                intervals=[intervals; start_t,tout]; %#ok<AGROW>
                inside=false;
            end
        else
            if f(i) <=0 %进入区间
                tin=bisect(times(i-1),times(i),30);
                start_t=tin;
                inside=true;
            end
        end
    end
    if inside
        intervals=[intervals; start_t,times(end)];
    end
    Tshade=sum(intervals(:,2) - intervals(:,1));
end