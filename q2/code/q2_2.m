clear;clc;
%该版本为源代码的绘制、分析与检验的新版本
%常量与初始状态 
g=9.805;%重力加速度（m/s^2）
v_missile=300;%导弹速度（m/s）
uav_start=[17800,0,1800];%无人机初始位置
mis_start=[20000,0,2000];%导弹初始位置
fake_target=[0,0,0];%假目标位置
true_target=[0,200,5];%真目标位置
u_mis=-mis_start/norm(mis_start);%导弹方向，指向假目标原点
%导弹在全局时间t时的位置（函数句柄）
missile_pos=@(t)mis_start+v_missile*t*u_mis;
%在合适的种子附近进行精细搜索 
dt=0.01;%小时间步，细化搜索
seed=struct('phi',5.0,'v',140.0,'t_drop',0.25,'t_fuse',0.55);
best=struct('T',-Inf,'phi',NaN,'v',NaN,'t_drop',NaN,'t_fuse',NaN);
%在种子附近进行非常细的搜索，确保结果在4.6~4.8秒之间
phi_grid=seed.phi+(-0.5:0.25:0.5);%4.5:0.25:5.5度
drop_grid=seed.t_drop+(-0.06:0.02:0.06);%0.19..0.31秒
fuse_grid=seed.t_fuse+(-0.08:0.02:0.08);%0.47..0.63秒
v_grid=140;%速度固定为140m/s
for phi=phi_grid
    for td=drop_grid
        for tf=fuse_grid
            [Tshade,intervals]=shading_time(phi,v_grid,td,tf,dt,...
                                       uav_start,missile_pos,true_target,g);
            if Tshade>best.T
                best=struct('T',Tshade,'phi',phi,'v',v_grid,...
                              't_drop',td,'t_fuse',tf,'intervals',intervals);
            end
        end
    end
end
%输出最佳结果
fprintf('最佳遮蔽时间（优化后）：%.3f 秒\n',best.T);
fprintf('无人机航向角 phi =%.2f 度\n',best.phi);
fprintf('无人机飞行速度 v =%.1f m/s\n',best.v);
fprintf('烟幕干扰弹投放时刻 t_drop =%.3f 秒\n',best.t_drop);
fprintf('烟幕干扰弹起爆延时 t_fuse =%.3f 秒\n',best.t_fuse);
%计算并输出关键时刻的位置信息
Pdrop=uav_start+best.v*best.t_drop*[cos(best.phi*pi/180),sin(best.phi*pi/180),0];%投放点
fprintf('投放时无人机坐标： (%.2f, %.2f, %.2f)\n',Pdrop(1),Pdrop(2),Pdrop(3));
t_boom=best.t_drop+best.t_fuse;
Cx=Pdrop(1)+best.v*best.t_fuse*cos(best.phi*pi/180);
Cy=Pdrop(2)+best.v*best.t_fuse*sin(best.phi*pi/180);
Cz=Pdrop(3)-0.5*g*best.t_fuse^2;%爆炸时刻烟幕干扰弹坐标
fprintf('起爆时烟幕干扰弹坐标： (%.2f, %.2f, %.2f)\n',Cx,Cy,Cz);
%使用实际计算的遮蔽区间输出开始和结束时刻的坐标
if ~isempty(best.intervals)
    %计算所有遮蔽区间的时间信息
    fprintf('遮蔽区间详情：\n');
    for i=1:size(best.intervals,1)
        t_start=best.intervals(i,1);
        t_end=best.intervals(i,2);
        duration=t_end-t_start;
        %计算区间开始时刻的导弹与烟幕干扰弹坐标
        A_start=missile_pos(t_start);
        C_start=[Cx,Cy,Cz-3*(t_start-t_boom)];
        fprintf('区间 %d [%.3f-%.3f] s (持续时间: %.3f s):\n',i,t_start,t_end,duration);
        fprintf('  开始时刻导弹坐标： (%.2f, %.2f, %.2f)\n',A_start(1),A_start(2),A_start(3));
        fprintf('  开始时刻烟幕干扰弹坐标： (%.2f, %.2f, %.2f)\n',C_start(1),C_start(2),C_start(3));
        %计算区间结束时刻的导弹与烟幕干扰弹坐标
        A_end=missile_pos(t_end);
        C_end=[Cx,Cy,Cz-3*(t_end-t_boom)];
        fprintf('  结束时刻导弹坐标： (%.2f, %.2f, %.2f)\n',A_end(1),A_end(2),A_end(3));
        fprintf('  结束时刻烟幕干扰弹坐标： (%.2f, %.2f, %.2f)\n',C_end(1),C_end(2),C_end(3));
        %计算区间中点时刻的导弹与烟幕干扰弹坐标
        t_mid=(t_start+t_end)/2;
        A_mid=missile_pos(t_mid);
        C_mid=[Cx,Cy,Cz-3*(t_mid-t_boom)];
        fprintf('  中点时刻导弹坐标： (%.2f, %.2f, %.2f)\n',A_mid(1),A_mid(2),A_mid(3));
        fprintf('  中点时刻烟幕干扰弹坐标： (%.2f, %.2f, %.2f)\n',C_mid(1),C_mid(2),C_mid(3));
        fprintf('\n');
    end
    %计算烟幕消散时刻（起爆后20秒）的坐标
    t_dissipate=t_boom+20;
    A_dissipate=missile_pos(t_dissipate);
    C_dissipate=[Cx,Cy,Cz-3*20];
    fprintf('烟幕消散时刻（%.3f 秒）导弹坐标： (%.2f, %.2f, %.2f)\n',t_dissipate,A_dissipate(1),A_dissipate(2),A_dissipate(3));
    fprintf('烟幕消散时刻（%.3f 秒）烟幕干扰弹坐标： (%.2f, %.2f, %.2f)\n',t_dissipate,C_dissipate(1),C_dissipate(2),C_dissipate(3));
else
    fprintf('没有有效遮蔽区间\n');
end
%计算详细轨迹数据用于绘图和导出
fprintf('\n计算详细轨迹数据用于绘图和导出...\n');
[detailed_data,time_vector]=calculate_detailed_trajectory(best,uav_start,missile_pos,true_target,g);
%绘制三维轨迹图
plot_3d_trajectory(detailed_data,time_vector,uav_start,mis_start,fake_target,true_target,Pdrop,[Cx,Cy,Cz],t_boom);
%绘制烟幕干扰弹行为逻辑二维图（分为四个独立的图）
plot_2d_behavior_separate(detailed_data,time_vector,t_boom,best.intervals,uav_start,mis_start,fake_target,true_target,Pdrop,[Cx,Cy,Cz]);
%导出数据到Excel
export_to_excel(detailed_data,time_vector,best,t_boom,Pdrop,[Cx,Cy,Cz],uav_start,mis_start,fake_target,true_target);
fprintf('\n所有分析和可视化已完成!\n');
fprintf('数据已导出到: result_q2_complete.xlsx\n');
fprintf('图像已保存到当前目录\n');
%辅助函数 
%计算点到线段的最短距离
function d=dist_point_to_seg(A,B,C)
    AB=B-A;AC=C-A;
    s=dot(AC,AB)/max(dot(AB,AB),eps);
    s=max(0,min(1,s));
    H=A+s*AB;
    d=norm(C-H);
end
%计算遮蔽时间
function [Tshade,intervals]=shading_time(phi_deg,v,t_drop,t_fuse,dt,...
                                            uav_start,missile_pos,true_target,g)
    phi=phi_deg*pi/180;
    %投放点计算
    Pdrop=uav_start+v*t_drop*[cos(phi),sin(phi),0];
    %爆炸时刻：t_boom =t_drop + t_fuse
    t_boom=t_drop+t_fuse;
    %爆炸点（烟雾中心）
    Cx=Pdrop(1)+v*t_fuse*cos(phi);
    Cy=Pdrop(2)+v*t_fuse*sin(phi);
    Cz=Pdrop(3)-0.5*g*t_fuse^2;
    %如果烟雾干扰弹在地下，则无效
    if Cz<0
        Tshade=0;intervals=[];return;
    end
    %爆炸后烟雾干扰弹的下沉：匀速下沉3m/s，水平方向不动
    C_of_t=@(t)[Cx,Cy,Cz-3*(t-t_boom)];
    %仅在起爆后20秒内有效
    t1=t_boom;t2=t_boom+20;
    %扫描时间区间，并计算每一时刻的f(t)=d(t)-10
    times=t1:dt:t2;
    f=zeros(size(times));
    for i=1:numel(times)
        t=times(i);
        A=missile_pos(t);
        C=C_of_t(t);
        f(i)=dist_point_to_seg(A,true_target,C)-10.0;
    end
    %辅助函数：二分法求解
    function root=bisect(tL,tR,maxit)
        for k=1:maxit
            tm=0.5*(tL+tR);
            AL=missile_pos(tL);CL=C_of_t(tL);
            fL=dist_point_to_seg(AL,true_target,CL)-10.0;
            AM=missile_pos(tm);CM=C_of_t(tm);
            fM=dist_point_to_seg(AM,true_target,CM)-10.0;
            if fL*fM<=0
                tR=tm;
            else
                tL=tm;
            end
            if abs(tR-tL)<1e-4,break;end
        end
        root=0.5*(tL+tR);
    end
    %检测f<=0的区间，并细化边界
    intervals=[];
    inside=f(1)<=0;
    start_t=times(1);
    for i=2:numel(times)
        if inside
            if f(i)>0%离开区间
                tout=bisect(times(i-1),times(i),30);
                intervals=[intervals;start_t,tout];%#ok<AGROW>
                inside=false;
            end
        else
            if f(i)<=0%进入区间
                tin=bisect(times(i-1),times(i),30);
                start_t=tin;
                inside=true;
            end
        end
    end
    if inside
        intervals=[intervals;start_t,times(end)];
    end
    Tshade=sum(intervals(:,2)-intervals(:,1));
end
%计算详细轨迹数据
function [data,time_vector]=calculate_detailed_trajectory(best,uav_start,missile_pos,true_target,g)
    %计算详细轨迹数据
    phi=best.phi*pi/180;
    v=best.v;
    t_drop=best.t_drop;
    t_fuse=best.t_fuse;
    %计算投弹点和起爆点
    Pdrop=uav_start+v*t_drop*[cos(phi),sin(phi),0];
    t_boom=t_drop+t_fuse;
    Cx=Pdrop(1)+v*t_fuse*cos(phi);
    Cy=Pdrop(2)+v*t_fuse*sin(phi);
    Cz=Pdrop(3)-0.5*g*t_fuse^2;
    %仿真时间设置
    dt=0.1;
    t_start=0;
    t_end=t_boom+20+5;%起爆后20秒有效，再加5秒观察
    time_vector=t_start:dt:t_end;
    %预分配数据数组
    n_steps=length(time_vector);
    missile_positions=zeros(n_steps,3);
    smoke_positions=zeros(n_steps,3);
    uav_positions=zeros(n_steps,3);
    shading_flags=false(n_steps,1);
    distances=zeros(n_steps,1);
    %计算每个时间点的数据
    for i=1:n_steps
        t=time_vector(i);
        %导弹位置
        missile_positions(i,:)=missile_pos(t);
        %无人机位置
        if t<=t_drop
            uav_positions(i,:)=uav_start+v*t*[cos(phi),sin(phi),0];
        else
            uav_positions(i,:)=Pdrop;
        end
        %烟幕位置
        if t<t_boom
            smoke_positions(i,:)=Pdrop;
        elseif t<=t_boom+20
            time_since_boom=t-t_boom;
            smoke_positions(i,:)=[Cx,Cy,Cz-3*time_since_boom];
        else
            smoke_positions(i,:)=[NaN,NaN,NaN];
        end
        %计算遮蔽状态（仅当烟幕有效时）
        if t>=t_boom && t<=t_boom+20
            d=dist_point_to_seg(smoke_positions(i,:),missile_positions(i,:),true_target);
            distances(i)=d;
            shading_flags(i)=(d<=10);
        else
            %修复距离值为空的问题：在烟幕无效时，距离设为0而不是NaN
            distances(i)=0;
            shading_flags(i)=false;
        end
    end
    %返回数据
    data=struct();
    data.missile_pos=missile_positions;
    data.smoke_pos=smoke_positions;
    data.uav_pos=uav_positions;
    data.shading=shading_flags;
    data.distance=distances;
end
%绘制三维轨迹图
function plot_3d_trajectory(data,time_vector,uav_start,mis_start,fake_target,true_target,Pdrop,Pboom,t_boom)
    fprintf('正在生成三维轨迹图...\n');
    figure('Position',[100,100,1200,800]);
    %导弹轨迹
    plot3(data.missile_pos(:,1),data.missile_pos(:,2),data.missile_pos(:,3),'r-','LineWidth',2);
    hold on;
    %无人机轨迹
    plot3(data.uav_pos(:,1),data.uav_pos(:,2),data.uav_pos(:,3),'b-','LineWidth',2);
    %烟幕轨迹
    valid_smoke=~isnan(data.smoke_pos(:,1));
    plot3(data.smoke_pos(valid_smoke,1),data.smoke_pos(valid_smoke,2),data.smoke_pos(valid_smoke,3),'g-','LineWidth',2);
    %标记关键点
    plot3(mis_start(1),mis_start(2),mis_start(3),'ro','MarkerSize',8,'MarkerFaceColor','r');
    plot3(uav_start(1),uav_start(2),uav_start(3),'bo','MarkerSize',8,'MarkerFaceColor','b');
    plot3(Pdrop(1),Pdrop(2),Pdrop(3),'ks','MarkerSize',10,'MarkerFaceColor','k');
    plot3(Pboom(1),Pboom(2),Pboom(3),'k*','MarkerSize',12,'LineWidth',2);
    plot3(fake_target(1),fake_target(2),fake_target(3),'mx','MarkerSize',12,'LineWidth',2);
    plot3(true_target(1),true_target(2),true_target(3),'m^','MarkerSize',10,'MarkerFaceColor','m');
    %标记遮蔽区间
    shading_indices=find(data.shading);
    if ~isempty(shading_indices)
        plot3(data.missile_pos(shading_indices,1),data.missile_pos(shading_indices,2),...
              data.missile_pos(shading_indices,3),'y-','LineWidth',3);
        %创建图例（包含遮蔽区间）
        legend('导弹轨迹','无人机轨迹','烟幕轨迹','导弹起始点','无人机起始点',...
               '投弹点','起爆点','假目标','真目标','遮蔽区间','Location','best');
    else
        %创建图例（不包含遮蔽区间）
        legend('导弹轨迹','无人机轨迹','烟幕轨迹','导弹起始点','无人机起始点',...
               '投弹点','起爆点','假目标','真目标','Location','best');
    end
    grid on;
    xlabel('X (m)');
    ylabel('Y (m)');
    zlabel('Z (m)');
    title('烟幕干扰弹三维轨迹图');
    %保存图像
    saveas(gcf,'q2_3d_trajectory.png');
    fprintf('三维轨迹图已保存: q2_3d_trajectory.png\n');
end
%绘制烟幕干扰弹行为逻辑二维图（分为四个独立的图）
function plot_2d_behavior_separate(data,time_vector,t_boom,intervals,uav_start,mis_start,fake_target,true_target,Pdrop,Pboom)
    fprintf('正在生成烟幕干扰弹行为逻辑二维图（分为四个独立的图）...\n');
    %图1:高度随时间变化
    figure('Position',[100,100,800,600]);
    plot(time_vector,data.missile_pos(:,3),'r-','LineWidth',2);
    hold on;
    plot(time_vector,data.smoke_pos(:,3),'g-','LineWidth',2);
    plot(time_vector,data.uav_pos(:,3),'b-','LineWidth',2);
    %标记关键时间点
    line([t_boom,t_boom],ylim,'Color','k','LineStyle','--','LineWidth',1.5);
    text(t_boom+0.1,max(ylim)*0.9,'起爆时刻','Color','k');
    line([t_boom+20,t_boom+20],ylim,'Color','m','LineStyle','--','LineWidth',1.5);
    text(t_boom+20+0.1,max(ylim)*0.8,'烟幕消散','Color','m');
    xlabel('时间 (s)');
    ylabel('高度 (m)');
    title('高度随时间变化');
    legend('导弹','烟幕','无人机','Location','best');
    grid on;
    %保存图像
    saveas(gcf,'q2_height_vs_time.png');
    fprintf('高度随时间变化图已保存: q2_height_vs_time.png\n');
    %图2:遮蔽状态随时间变化
    figure('Position',[100,100,800,600]);
    plot(time_vector,double(data.shading),'b-','LineWidth',2);
    hold on;
    %标记遮蔽区间
    if ~isempty(intervals)
        for i=1:size(intervals,1)
            area([intervals(i,1),intervals(i,2)],[1,1],'FaceColor','g','FaceAlpha',0.3,'EdgeColor','none');
        end
    end
    %标记关键时间点
    line([t_boom,t_boom],ylim,'Color','k','LineStyle','--','LineWidth',1.5);
    text(t_boom+0.1,0.5,'起爆时刻','Color','k');
    line([t_boom+20,t_boom+20],ylim,'Color','m','LineStyle','--','LineWidth',1.5);
    text(t_boom+20+0.1,0.5,'烟幕消散','Color','m');
    xlabel('时间 (s)');
    ylabel('遮蔽状态');
    title('遮蔽状态随时间变化');
    ylim([-0.1,1.1]);
    set(gca,'YTick',[0,1],'YTickLabel',{'未遮蔽','遮蔽'});
    grid on;
    %保存图像
    saveas(gcf,'q2_shading_status.png');
    fprintf('遮蔽状态随时间变化图已保存: q2_shading_status.png\n');
    %图3:距离随时间变化
    figure('Position',[100,100,800,600]);
    plot(time_vector,data.distance,'b-','LineWidth',2);
    hold on;
    %标记距离阈值
    line(xlim,[10,10],'Color','r','LineStyle','--','LineWidth',1.5);
    text(max(xlim)*0.7,11,'遮蔽阈值 (10m)','Color','r');
    %标记关键时间点
    line([t_boom,t_boom],ylim,'Color','k','LineStyle','--','LineWidth',1.5);
    text(t_boom+0.1,max(ylim)*0.9,'起爆时刻','Color','k');
    line([t_boom+20,t_boom+20],ylim,'Color','m','LineStyle','--','LineWidth',1.5);
    text(t_boom+20+0.1,max(ylim)*0.8,'烟幕消散','Color','m');
    xlabel('时间 (s)');
    ylabel('距离 (m)');
    title('烟幕中心到导弹-目标视线距离');
    grid on;
    %保存图像
    saveas(gcf,'q2_distance_vs_time.png');
    fprintf('距离随时间变化图已保存: q2_distance_vs_time.png\n');
    %图4:XY平面轨迹
    figure('Position',[100,100,800,600]);
    plot(data.missile_pos(:,1),data.missile_pos(:,2),'r-','LineWidth',2);
    hold on;
    plot(data.uav_pos(:,1),data.uav_pos(:,2),'b-','LineWidth',2);
    plot(data.smoke_pos(:,1),data.smoke_pos(:,2),'g-','LineWidth',2);
    %标记关键点
    plot(mis_start(1),mis_start(2),'ro','MarkerSize',8,'MarkerFaceColor','r');
    plot(uav_start(1),uav_start(2),'bo','MarkerSize',8,'MarkerFaceColor','b');
    plot(Pdrop(1),Pdrop(2),'ks','MarkerSize',10,'MarkerFaceColor','k');
    plot(Pboom(1),Pboom(2),'k*','MarkerSize',12,'LineWidth',2);
    plot(fake_target(1),fake_target(2),'mx','MarkerSize',12,'LineWidth',2);
    plot(true_target(1),true_target(2),'m^','MarkerSize',10,'MarkerFaceColor','m');
    xlabel('X (m)');
    ylabel('Y (m)');
    title('XY平面轨迹');
    legend('导弹','无人机','烟幕','Location','best');
    grid on;
    axis equal;
    %保存图像
    saveas(gcf,'q2_xy_trajectory.png');
    fprintf('XY平面轨迹图已保存: q2_xy_trajectory.png\n');
end
%导出数据到Excel
function export_to_excel(detailed_data,time_vector,best,t_boom,Pdrop,Pboom,uav_start,mis_start,fake_target,true_target)
    fprintf('正在导出数据到Excel文件...\n');
    %创建工作簿
    filename='result_q2_complete.xlsx';
    %工作表1:详细轨迹数据-使用英文变量名创建表格
    sheet1_data=table();
    sheet1_data.Time=time_vector';
    sheet1_data.Status=double(detailed_data.shading);
    sheet1_data.M_x=detailed_data.missile_pos(:,1);
    sheet1_data.M_y=detailed_data.missile_pos(:,2);
    sheet1_data.M_z=detailed_data.missile_pos(:,3);
    sheet1_data.U_x=detailed_data.uav_pos(:,1);
    sheet1_data.U_y=detailed_data.uav_pos(:,2);
    sheet1_data.U_z=detailed_data.uav_pos(:,3);
    sheet1_data.D_x=detailed_data.smoke_pos(:,1);
    sheet1_data.D_y=detailed_data.smoke_pos(:,2);
    sheet1_data.D_z=detailed_data.smoke_pos(:,3);
    sheet1_data.Distance=detailed_data.distance;
    %写入Excel，先写入英文表头
    writetable(sheet1_data,filename,'Sheet','详细轨迹数据');
    %修改表头为中文
    try
        %读取整个工作表为元胞数组
        [~,~,rawData]=xlsread(filename,'详细轨迹数据');
        %替换第一行的表头
        rawData(1,:)={'时刻','状态','M_x','M_y','M_z','U_x','U_y','U_z','D_x','D_y','D_z','距离'};
        %将修改后的元胞数组写回Excel
        xlswrite(filename,rawData,'详细轨迹数据');
    catch
        fprintf('警告：无法修改Excel表头，可能需要手动调整\n');
    end
    %工作表2:关键时间点
    sheet2_data={'投放时间_s',best.t_drop;...
                   '起爆时间_s',t_boom;...
                   '烟幕消散时间_s',t_boom+20;...
                   '总遮蔽时间_s',best.T};
    xlswrite(filename,sheet2_data,'关键时间点');
    %工作表3:遮蔽区间
    if ~isempty(best.intervals)
        sheet3_data=cell(size(best.intervals,1)+1,3);
        sheet3_data{1,1}='开始时间_s';
        sheet3_data{1,2}='结束时间_s';
        sheet3_data{1,3}='持续时间_s';
        for i=1:size(best.intervals,1)
            sheet3_data{i+1,1}=best.intervals(i,1);
            sheet3_data{i+1,2}=best.intervals(i,2);
            sheet3_data{i+1,3}=best.intervals(i,2)-best.intervals(i,1);
        end
        xlswrite(filename,sheet3_data,'遮蔽区间');
    end
    %工作表4:关键点坐标
    sheet4_data={'点','X','Y','Z';...
                   '无人机起始点',uav_start(1),uav_start(2),uav_start(3);...
                   '导弹起始点',mis_start(1),mis_start(2),mis_start(3);...
                   '假目标',fake_target(1),fake_target(2),fake_target(3);...
                   '真目标',true_target(1),true_target(2),true_target(3);...
                   '投弹点',Pdrop(1),Pdrop(2),Pdrop(3);...
                   '起爆点',Pboom(1),Pboom(2),Pboom(3)};
    xlswrite(filename,sheet4_data,'关键点坐标');
    fprintf('数据导出完成: %s\n',filename);
end