function q3_2()
%问题三点到线距离模型
g=9.805;%重力加速度 (m/s^2)
r_smoke=10;%烟幕球半径 (m)
sink_v=3;%起爆后云团中心下沉速度 (m/s)
smoke_window=20;%起爆后有效遮蔽时窗 (s)
dt_scan=0.005;%遮蔽判定的时间扫描步长
scan_horizon=20.0;%单枚烟幕起爆后向后扫描的时间长度（足以覆盖主要遮蔽段）- 已修改
%真目标与假目标
R=[0,200,0];%真目标坐标
D=[0,0,0];%假目标坐标（导弹朝向此点）
%导弹 M1
M0=[20000,0,2000];
vm=300;%导弹速度
d_hat=(D-M0)./norm(D-M0);%指向假目标的单位方向
%M(t) = M0 + vm * d_hat * t
T_end=norm(D-M0)/vm;%抵达假目标的大致时间（~67 s）
%无人机 FY1
F0=[17800,0,1800];
v=140;%固定速度（取上限）
%航向参数：k = uy/ux（ux<0 表示向西），轻微偏北（uy>0）
k=-0.011;
u=[-1,-k]/sqrt(1+k^2);%航向单位向量（几乎正西）
ux=u(1);uy=u(2);
heading_deg_from_x=mod(atan2d(uy,ux),360);%与 +x 轴（向东）夹角，逆时针为正
%固定三次起爆时刻（并集≈6.274 s 的方案）
tes=[4.00,7.32,9.60];
%计算投弹/起爆与遮蔽区间
expl_xyz=zeros(3,3);%起爆点坐标
drop_xyz=zeros(3,3);%投弹点坐标
tds=zeros(1,3);%投弹时刻
fuse_dt=zeros(1,3);%引信（自由落体）时长 Δt
intervals=nan(3,2);%三枚烟幕对应的遮蔽区间 [ts, tf]
for i=1:3
    te=tes(i);
    %起爆点的水平坐标（无人机水平速度延续）
    xe=F0(1)+v*ux*te;
    ye=F0(2)+v*uy*te;
    %竖直对齐：让起爆高度贴合导弹-真目标视线在 x=xe 平面的交点高度
    ze=0.1*xe;
    if ze>=F0(3)
        error('起爆高度不能高于无人机飞行高度（ze >= 1800）。');
    end
    %自由落体时长：从 1800 m 下落至 ze
    dt_fall=sqrt(max(0.0,2*(F0(3)-ze)/g));
    td=te-dt_fall;%投弹时刻
    if td<0
        error('出现负的投弹时刻（td < 0），不满足从发现时刻开始投弹。');
    end
    expl_xyz(i,:)=[xe,ye,ze];
    drop_xyz(i,:)=[F0(1)+v*ux*td,F0(2)+v*uy*td,F0(3)];
    tds(i)=td;
    fuse_dt(i)=dt_fall;
end
%连续投弹间隔约束：相邻两次投弹至少 1 s
if ~((tds(2)-tds(1)>=1)&&(tds(3)-tds(2)>=1))
    error('投弹间隔不满足 ≥ 1 s 的约束。');
end
%逐枚计算遮蔽区间
for i=1:3
    [ts,tf]=coverage_interval_for_bomb(M0,vm,d_hat,R,...
        expl_xyz(i,:),tes(i),r_smoke,sink_v,smoke_window,dt_scan,scan_horizon,T_end);
    intervals(i,:)=[ts,tf];
end
%合并三段区间求并集长度
union_len=intervals_union_length(intervals);
%打印结果
fprintf(' 固定方案（目标并集 ~6.274 s）\n');
fprintf('无人机速度: %.3f m/s\n',v);
fprintf('航向角（相对 +x 轴，度）= %.6f  （等价：西偏北 %.3f 度）\n',...
    heading_deg_from_x,180-heading_deg_from_x);
fprintf('起爆时刻 t_e = [%.3f, %.3f, %.3f] s\n',tes(1),tes(2),tes(3));
fprintf('投弹时刻 t_d = [%.3f, %.3f, %.3f] s  （相邻间隔: %.3f s, %.3f s）\n',...
    tds(1),tds(2),tds(3),tds(2)-tds(1),tds(3)-tds(2));
for i=1:3
    fprintf('第 %d 枚:\n',i);
    fprintf('  起爆点 (%.2f, %.2f, %.2f)\n',expl_xyz(i,1),expl_xyz(i,2),expl_xyz(i,3));
    fprintf('  投弹点 (%.2f, %.2f, %.2f), Δt=%.3f s（自由落体时长）\n',...
        drop_xyz(i,1),drop_xyz(i,2),drop_xyz(i,3),fuse_dt(i));
    fprintf('  遮蔽区间: [%.6f, %.6f]  （%.6f s）\n',...
        intervals(i,1),intervals(i,2),intervals(i,2)-intervals(i,1));
end
fprintf('三段并集遮蔽时间 = %.6f s\n',union_len);
%计算有效干扰时长
cover_duration=intervals(:,2)-intervals(:,1);
%写出 Excel
T=table(...
    repmat(heading_deg_from_x,3,1),...%无人机运动方向
    repmat(v,3,1),...%无人机运动速度 (m/s)
    (1:3)',...%烟幕干扰弹编号
    drop_xyz(:,1),drop_xyz(:,2),drop_xyz(:,3),...%投放点坐标
    expl_xyz(:,1),expl_xyz(:,2),expl_xyz(:,3),...%起爆点坐标
    cover_duration,...%有效干扰时长 (s)
    'VariableNames',{'无人机运动方向','无人机运动速度_m_s_','烟幕干扰弹编号',...
                      '烟幕干扰弹投放点的x坐标_m_','烟幕干扰弹投放点的y坐标_m_','烟幕干扰弹投放点的z坐标_m_',...
                      '烟幕干扰弹起爆点的x坐标_m_','烟幕干扰弹起爆点的y坐标_m_','烟幕干扰弹起爆点的z坐标_m_',...
                      '有效干扰时长_s_'});
%删除已存在的文件
if exist('result1_q3_2.xlsx','file')
    delete('result1_q3_2.xlsx');
end
writetable(T,'result1_q3_2.xlsx','Sheet','Sheet1');
%绘制图形（四个独立的图）
% 导弹和烟幕轨迹图
figure('Position',[100,100,800,600],'Name','导弹和烟幕轨迹');
hold on;
grid on;
%绘制导弹轨迹
t_missile=linspace(0,T_end,100);
missile_path=M0+t_missile'*vm.*d_hat;
plot3(missile_path(:,1),missile_path(:,2),missile_path(:,3),'r-','LineWidth',2);
%绘制无人机轨迹
t_drone=linspace(0,max(tes)+5,100);
drone_path=F0+t_drone'*v.*[ux,uy,0];
plot3(drone_path(:,1),drone_path(:,2),drone_path(:,3),'b-','LineWidth',2);
%绘制投弹点和起爆点
for i=1:3
    plot3(drop_xyz(i,1),drop_xyz(i,2),drop_xyz(i,3),'bo','MarkerSize',8,'MarkerFaceColor','b');
    plot3(expl_xyz(i,1),expl_xyz(i,2),expl_xyz(i,3),'go','MarkerSize',8,'MarkerFaceColor','g');
    %绘制烟幕下沉轨迹
    t_smoke=linspace(tes(i),tes(i)+20,50);
    smoke_path=[expl_xyz(i,1)*ones(size(t_smoke')),...
                 expl_xyz(i,2)*ones(size(t_smoke')),...
                 expl_xyz(i,3)-sink_v*(t_smoke'-tes(i))];
    plot3(smoke_path(:,1),smoke_path(:,2),smoke_path(:,3),'m--');
end
%绘制目标
plot3(R(1),R(2),R(3),'ks','MarkerSize',10,'MarkerFaceColor','k');
plot3(D(1),D(2),D(3),'k^','MarkerSize',10,'MarkerFaceColor','k');
xlabel('X (m)');ylabel('Y (m)');zlabel('Z (m)');
title('导弹、无人机和烟幕轨迹');
legend('导弹轨迹','无人机轨迹','投弹点','起爆点','烟幕下沉','真目标','假目标');
view(3);
axis equal;
saveas(gcf,'q3_2_轨迹图.png');
% 距离随时间变化曲线
figure('Position',[200,200,800,600],'Name','距离随时间变化');
hold on;
grid on;
t_span=linspace(0,T_end,1000);
colors=['r','g','b'];
for i=1:3
    %计算每个时间点的距离
    d_vals=zeros(size(t_span));
    for j=1:length(t_span)
        t=t_span(j);
        %导弹位置
        M=M0+t*vm.*d_hat;
        %烟幕中心位置
        if t>=tes(i)
            S=[expl_xyz(i,1),expl_xyz(i,2),expl_xyz(i,3)-sink_v*(t-tes(i))];
        else
            S=[expl_xyz(i,1),expl_xyz(i,2),expl_xyz(i,3)];
        end
        %计算距离（点到线段）
        d_vals(j)=dist_point_to_segment_vec(S,M,R);
    end
    plot(t_span,d_vals,colors(i),'LineWidth',1.5);
    %标记有效遮蔽区间
    mask=d_vals<=r_smoke;
    if any(mask)
        plot(t_span(mask),d_vals(mask),[colors(i) '.'],'MarkerSize',8);
    end
end
plot([0 T_end],[r_smoke r_smoke],'k--','LineWidth',1.5);
xlabel('时间 (s)');
ylabel('距离 (m)');
title('烟幕-目标距离随时间变化');
legend('烟幕1','烟幕1有效','烟幕2','烟幕2有效','烟幕3','烟幕3有效','阈值');
ylim([0,50]);
saveas(gcf,'q3_2_距离随时间变化.png');
% 遮蔽时间区间图
figure('Position',[300,300,800,600],'Name','遮蔽时间区间');
hold on;
for i=1:3
    if ~isnan(intervals(i,1))
        plot(intervals(i,:),[i i],'LineWidth',10);
        text(mean(intervals(i,:)),i,sprintf('%.2fs',diff(intervals(i,:))),...
            'VerticalAlignment','bottom','HorizontalAlignment','center');
    end
end
xlabel('时间 (s)');
ylabel('烟幕编号');
title('各烟幕有效遮蔽时间区间');
ylim([0.5,3.5]);
grid on;
saveas(gcf,'q3_2_遮蔽时间区间.png');
% 并集遮蔽时间分析
figure('Position',[400,400,800,600],'Name','并集遮蔽时间分析');
%创建时间向量并计算并集遮蔽
t_fine=linspace(0,T_end,10000);
union_mask=false(size(t_fine));
for i=1:3
    if ~isnan(intervals(i,1))
        mask_i=(t_fine>=intervals(i,1))&(t_fine<=intervals(i,2));
        union_mask=union_mask|mask_i;
    end
end
%计算并集遮蔽的连续区间
dmask=diff([0,union_mask,0]);
start_times=t_fine(dmask(1:end-1)==1);
end_times=t_fine(dmask(2:end)==-1);
%绘制并集遮蔽
hold on;
for i=1:length(start_times)
    plot([start_times(i),end_times(i)],[1,1],'LineWidth',10,'Color','m');
end
xlabel('时间 (s)');
title(sprintf('并集遮蔽时间: %.2f s',union_len));
ylim([0.9,1.1]);
set(gca,'YTick',[]);
grid on;
saveas(gcf,'q3_2_并集遮蔽时间分析.png');
%==局部函数==
    function [ts,tf]=coverage_interval_for_bomb(M0,vm,d_hat,R,Pe,te,r,sink_v,smoke_window,dt,scan_horizon,T_end)
        %计算单枚烟幕的遮蔽区间 [ts, tf]
        %判据：点到线段的最短距离 dist(S(t), 线段(M(t)->R)) ≤ r
        %扫描时间范围：[te, min(te + min(smoke_window, scan_horizon), T_end)]
        t0=te;
        t1=min(te+min(smoke_window,scan_horizon),T_end-1e-6);
        if t1<=t0
            ts=NaN;tf=NaN;return;
        end
        t=t0:dt:t1;nt=numel(t);
        A=M0+(vm.*t(:)).*d_hat;%导弹位置序列 (nt x 3)
        B=repmat(R,nt,1);%真目标（复制成同维）
        %烟幕中心：水平固定为起爆点，竖直以 sink_v 匀速下沉
        S=zeros(nt,3);
        S(:,1)=Pe(1);
        S(:,2)=Pe(2);
        S(:,3)=Pe(3)-sink_v*(t(:)-te);
        %计算点到线段最短距离
        d=dist_point_to_segment_vec(S,A,B);
        mask=(d<=r);
        if ~any(mask)
            ts=NaN;tf=NaN;return;
        end
        idx=find(mask);
        i1=idx(1);i2=idx(end);
        %线性插值细化边界
        ts=t(i1);
        if i1>1
            ts=refine_linear(t(i1-1),t(i1),d(i1-1),d(i1),r);
        end
        tf=t(i2);
        if i2<nt
            tf=refine_linear(t(i2),t(i2+1),d(i2),d(i2+1),r);
        end
    end
    function dist=dist_point_to_segment_vec(P,A,B)
        %向量化计算：点集 P 到对应线段 A->B 的最短距离
        AB=B-A;%(n x 3)
        AP=P-A;%(n x 3)
        AB2=sum(AB.^2,2);%(n x 1)
        %健壮性保护：处理零长度线段
        zero_mask=AB2<eps;
        AB2(zero_mask)=1;%避免除以零，实际值不重要因为tau会被截断
        t0=sum(AP.*AB,2)./AB2;
        t0=max(0,min(1,t0));%将投影系数截断到 [0,1]
        closest=A+t0.*AB;%线段上最近点
        %对于零长度线段，使用A点作为最近点
        closest(zero_mask,:)=A(zero_mask,:);
        diffv=P-closest;
        dist=sqrt(sum(diffv.^2,2));
    end
    function tr=refine_linear(t1,t2,d1,d2,r)
        %线性插值估计距离曲线 d(t) 在 [t1,t2] 区间上与阈值 r 的交点
        if d1==d2
            tr=(t1+t2)/2;return;
        end
        tr=t1+(t2-t1)*(r-d1)/(d2-d1);
        tr=max(min(tr,t2),t1);
    end
    function L=intervals_union_length(intervals)
        %合并多段区间并计算时间并集长度
        I=intervals;
        I(any(isnan(I),2),:)=[];%去掉无效行
        if isempty(I),L=0;return;end
        I=sortrows(I,1);%按起点排序
        cur=I(1,:);
        total=0;
        for i=2:size(I,1)
            if I(i,1)<=cur(2)
                cur(2)=max(cur(2),I(i,2));%合并重叠
            else
                total=total+(cur(2)-cur(1));
                cur=I(i,:);
            end
        end
        total=total+(cur(2)-cur(1));
        L=total;
    end
end