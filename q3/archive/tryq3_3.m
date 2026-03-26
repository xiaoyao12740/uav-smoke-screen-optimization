function tryq3_3()
%本代码只是把3_3的四图放在一张画布上输出的代码
%问题三：圆柱面/顶面模型（
%输出打印 : result1_q3_3.xlsx
g=9.805;%重力加速度
r_smoke=10;%烟幕半径
sink_v=3;%下沉速度
smoke_window=20;%起爆后有效时窗
dt_scan=0.01;%判据时间步长
scan_horizon=20.0;%每弹向后扫描20s-已修改
%圆柱几何：底心(0,200,0)，半径7m，高10m
cyl_R=7;cyl_H=10;cyl_cx=0;cyl_cy=200;
%角度+高度采样
Ntheta=90;Nz=11;
thetas=linspace(0,2*pi,Ntheta);
zs=linspace(0,cyl_H,Nz);
[TH,ZZ]=meshgrid(thetas,zs);
CX=cyl_cx+cyl_R*cos(TH);
CY=cyl_cy+cyl_R*sin(TH);
cyl_pts=[CX(:),CY(:),ZZ(:)];%侧面+顶面环（底面内部不必采样）
%---新增：顶面内部采样---
r_inner=linspace(0,cyl_R,4);%从圆心到边缘采4个半径（包括圆心）
theta_inner=linspace(0,2*pi,12);%每个半径采12个点
[RI,THI]=meshgrid(r_inner(2:end-1),theta_inner);%忽略r=0和r=cyl_R（边缘已采）
CIX=cyl_cx+RI(:).*cos(THI(:));
CIY=cyl_cy+RI(:).*sin(THI(:));
CIZ=repmat(cyl_H,numel(RI),1);%Z坐标固定为高度10m
top_inner_pts=[CIX,CIY,CIZ];
%合并所有采样点（侧面环+顶面边缘环+顶面内部）
cyl_pts=[cyl_pts;top_inner_pts];
%---新增结束---
%导弹
M0=[20000,0,2000];
vm=300;
D=[0,0,0];
d_hat=(D-M0)./norm(D-M0);
T_end=norm(D-M0)/vm;
%无人机
F0=[17800,0,1800];
v=140;
k=-0.011;
u=[-1,-k]./sqrt(1+k^2);ux=u(1);uy=u(2);
heading_deg=mod(atan2d(uy,ux),360);
%搜索范围
%稍放宽te2/te3的右端，便于找到非空区间
te1_vals=3.8:0.1:4.2;
te2_vals=7.0:0.1:7.6;
te3_vals=9.4:0.1:10.2;
best.union_time=-inf;
best.plan=[];
%穷举三次起爆时刻
for te1=te1_vals
  for te2=te2_vals
    if te2<=te1,continue;end
    for te3=te3_vals
      if te3<=te2,continue;end
      plan=eval_plan_cylinder(te1,te2,te3);
      if ~plan.feasible,continue;end
      if plan.union_time>best.union_time
        best=plan;
      end
    end
  end
end
if ~best.feasible
  error('当前网格未找到可行解：请放宽窗口或减小时间步长/增大采样密度。');
end
%打印并导出
P=best;
fprintf(' q3_3 圆柱面模型（推荐最终分析）\n');
fprintf('速度 v=%.3fm/s，航向角=%.6f度（相对+x）=西偏北%.3f度\n',...
  v,heading_deg,180-heading_deg);
fprintf('起爆时刻 te=[%.3f,%.3f,%.3f]s\n',P.tes(1),P.tes(2),P.tes(3));
fprintf('投弹时刻 td=[%.3f,%.3f,%.3f]s（间隔%.3f,%.3f≥1s）\n',...
  P.tds(1),P.tds(2),P.tds(3),P.tds(2)-P.tds(1),P.tds(3)-P.tds(2));
for i=1:3
  fprintf('第%d弹：爆点(%.2f,%.2f,%.2f)，投点(%.2f,%.2f,%.2f)，Δt=%.3fs\n',...
    i,P.expl(i,1),P.expl(i,2),P.expl(i,3),P.drop(i,1),P.drop(i,2),P.drop(i,3),P.fuse(i));
  fprintf('         遮蔽区间[%.6f,%.6f]，单弹时长%.6fs\n',...
    P.intervals(i,1),P.intervals(i,2),diff(P.intervals(i,:)));
end
fprintf('三弹并集（圆柱面）=%.6fs\n',P.union_time);
%计算有效干扰时长
cover_duration=P.intervals(:,2)-P.intervals(:,1);
%写Excel（所有列都3行）
T=table(...
    repmat(heading_deg,3,1),...%无人机运动方向
    repmat(v,3,1),...%无人机运动速度(m/s)
    (1:3)',...%烟幕干扰弹编号
    P.drop(:,1),P.drop(:,2),P.drop(:,3),...%投放点坐标
    P.expl(:,1),P.expl(:,2),P.expl(:,3),...%起爆点坐标
    cover_duration,...%有效干扰时长(s)
    'VariableNames',{'无人机运动方向','无人机运动速度_m_s_','烟幕干扰弹编号',...
                      '烟幕干扰弹投放点的x坐标_m_','烟幕干扰弹投放点的y坐标_m_','烟幕干扰弹投放点的z坐标_m_',...
                      '烟幕干扰弹起爆点的x坐标_m_','烟幕干扰弹起爆点的y坐标_m_','烟幕干扰弹起爆点的z坐标_m_',...
                      '有效干扰时长_s_'});
%删除已存在的文件
if exist('result1_q3_3.xlsx','file')
    delete('result1_q3_3.xlsx');
end
writetable(T,'result1_q3_3.xlsx','Sheet','Sheet1');
%绘制图形
%导弹和烟幕轨迹图
figure('Position',[100,100,1200,800]);
subplot(2,2,1);
hold on;
grid on;
%绘制导弹轨迹
t_missile=linspace(0,T_end,100);
missile_path=M0+t_missile'*vm.*d_hat;
plot3(missile_path(:,1),missile_path(:,2),missile_path(:,3),'r-','LineWidth',2);
%绘制无人机轨迹
t_drone=linspace(0,max(P.tes)+5,100);
drone_path=F0+t_drone'*v.*[ux,uy,0];
plot3(drone_path(:,1),drone_path(:,2),drone_path(:,3),'b-','LineWidth',2);
%绘制投弹点和起爆点
for i=1:3
    plot3(P.drop(i,1),P.drop(i,2),P.drop(i,3),'bo','MarkerSize',8,'MarkerFaceColor','b');
    plot3(P.expl(i,1),P.expl(i,2),P.expl(i,3),'go','MarkerSize',8,'MarkerFaceColor','g'); 
    %绘制烟幕下沉轨迹
    t_smoke=linspace(P.tes(i),P.tes(i)+20,50);
    smoke_path=[P.expl(i,1)*ones(size(t_smoke')),...
                 P.expl(i,2)*ones(size(t_smoke')),...
                 P.expl(i,3)-sink_v*(t_smoke'-P.tes(i))];
    plot3(smoke_path(:,1),smoke_path(:,2),smoke_path(:,3),'m--');
end
%绘制目标圆柱
draw_cylinder(cyl_cx,cyl_cy,0,cyl_R,cyl_H,20);
xlabel('X (m)');ylabel('Y (m)');zlabel('Z (m)');
title('导弹、无人机和烟幕轨迹');
legend('导弹轨迹','无人机轨迹','投弹点','起爆点','烟幕下沉','目标圆柱');
view(3);
axis equal;
%距离随时间变化曲线
subplot(2,2,2);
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
        if t>=P.tes(i)
            S=[P.expl(i,1),P.expl(i,2),P.expl(i,3)-sink_v*(t-P.tes(i))];
        else
            S=[P.expl(i,1),P.expl(i,2),P.expl(i,3)];
        end
        %计算距离（圆柱模型）
        d_vals(j)=min_distance_to_segments(S,M,cyl_pts);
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
%遮蔽时间区间图
subplot(2,2,3);
hold on;
for i=1:3
    if ~isnan(P.intervals(i,1))
        plot(P.intervals(i,:),[i i],'LineWidth',10);
        text(mean(P.intervals(i,:)),i,sprintf('%.2fs',diff(P.intervals(i,:))),...
            'VerticalAlignment','bottom','HorizontalAlignment','center');
    end
end
xlabel('时间 (s)');
ylabel('烟幕编号');
title('各烟幕有效遮蔽时间区间');
ylim([0.5,3.5]);
grid on;
%并集遮蔽时间分析
subplot(2,2,4);
%创建时间向量并计算并集遮蔽
t_fine=linspace(0,T_end,10000);
union_mask=false(size(t_fine));
for i=1:3
    if ~isnan(P.intervals(i,1))
        mask_i=(t_fine>=P.intervals(i,1))&(t_fine<=P.intervals(i,2));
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
title(sprintf('并集遮蔽时间:%.2fs',P.union_time));
ylim([0.9,1.1]);
set(gca,'YTick',[]);
grid on;
%保存图形
saveas(gcf,'q3_3_analysis.png');
%辅函数 
  function plan=eval_plan_cylinder(te1,te2,te3)
    %计算：爆点/投点/约束/区间/并集（圆柱核）
    plan=struct('feasible',false);
    tes=[te1,te2,te3];expl=zeros(3,3);drop=zeros(3,3);
    tds=zeros(1,3);fuse=zeros(1,3);intervals=nan(3,2);
    %爆点与投点
    for i=1:3
      te=tes(i);
      xe=F0(1)+v*ux*te;
      ye=F0(2)+v*uy*te;
      ze=0.1*xe;%竖直对齐
      if ze>=F0(3),return;end
      dt_fall=sqrt(max(0,2*(F0(3)-ze)/g));
      td=te-dt_fall;if td<0,return;end
      expl(i,:)=[xe,ye,ze];
      drop(i,:)=[F0(1)+v*ux*td,F0(2)+v*uy*td,F0(3)];
      tds(i)=td;fuse(i)=dt_fall;
    end
    if ~((tds(2)-tds(1)>=1)&&(tds(3)-tds(2)>=1)),return;end
    %遮蔽区间：dmin(S,segment(M->Q_j))≤r_smoke
    for i=1:3
      [ts,tf]=interval_cylinder(expl(i,:),tes(i));
      intervals(i,:)=[ts,tf];
    end
    union_time=union_len(intervals);
    plan.feasible=true;
    plan.tes=tes;plan.tds=tds;
    plan.expl=expl;plan.drop=drop;plan.fuse=fuse;
    plan.intervals=intervals;plan.union_time=union_time;
  end
  function [ts,tf]=interval_cylinder(Pe,te)
    %对圆柱侧面+顶面环的采样点，逐时刻取最小距离，得到遮蔽区间
    t0=te;t1=min(te+min(smoke_window,scan_horizon),T_end-1e-6);
    if t1<=t0,ts=NaN;tf=NaN;return;end
    t=t0:dt_scan:t1;nt=numel(t);
    dmin=inf(nt,1);
    for ii=1:nt
      ti=t(ii);
      A=M0+vm*ti*d_hat;%线段起点
      S=[Pe(1),Pe(2),Pe(3)-sink_v*(ti-te)];%烟幕中心
      dmin(ii)=min_distance_to_segments(S,A,cyl_pts);
    end
    mask=(dmin<=r_smoke);
    if ~any(mask),ts=NaN;tf=NaN;return;end
    idx=find(mask);i1=idx(1);i2=idx(end);
    ts=t(i1);if i1>1,ts=refine_linear(t(i1-1),t(i1),dmin(i1-1),dmin(i1),r_smoke);end
    tf=t(i2);if i2<nt,tf=refine_linear(t(i2),t(i2+1),dmin(i2),dmin(i2+1),r_smoke);end
  end
  %公共小函数
  function dmin=min_distance_to_segments(P,A,Qs)
    %P:1×3；A:1×3；Qs:N×3（每个Q_j与A构成一条线段）
    V=Qs-A;%N×3
    denom=sum(V.^2,2);%N×1
    %健壮性保护：处理零长度线段
    zero_mask=denom<eps;
    denom(zero_mask)=1;%避免除以零
    w=P-A;%1×3
    tau=(V(:,1)*w(1)+V(:,2)*w(2)+V(:,3)*w(3))./denom;%N×1
    tau=max(0,min(1,tau));
    C=A+V.*tau;%N×3最近点
    %对于零长度线段，使用A点作为最近点
    C(zero_mask,:)=repmat(A,sum(zero_mask),1);
    d=sqrt(sum((C-P).^2,2));
    dmin=min(d);
  end
  function tr=refine_linear(t1,t2,d1,d2,rth)
    if d1==d2,tr=(t1+t2)/2;return;end
    tr=t1+(t2-t1)*(rth-d1)/(d2-d1);
    tr=max(min(tr,t2),t1);
  end
  function L=union_len(I)
    %仅合并"非NaN行"；全NaN时返回0
    I(any(isnan(I),2),:)=[];
    if isempty(I),L=0;return;end
    I=sortrows(I,1);cur=I(1,:);tot=0;
    for k=2:size(I,1)
      if I(k,1)<=cur(2)
        cur(2)=max(cur(2),I(k,2));
      else
        tot=tot+(cur(2)-cur(1));
        cur=I(k,:);
      end
    end
    L=tot+(cur(2)-cur(1));
  end
  function draw_cylinder(cx,cy,cz,r,h,n)
    %绘制圆柱体
    [X,Y,Z]=cylinder(r,n);
    Z=Z*h+cz;
    X=X+cx;
    Y=Y+cy;
    %绘制侧面
    surf(X,Y,Z,'FaceAlpha',0.3,'EdgeColor','none','FaceColor','cyan');
    %绘制顶面
    theta=linspace(0,2*pi,n+1);
    x_top=cx+r*cos(theta);
    y_top=cy+r*sin(theta);
    z_top=cz+h*ones(size(x_top));
    fill3(x_top,y_top,z_top,'cyan','FaceAlpha',0.3,'EdgeColor','none');
    %绘制底面
    z_bottom=cz*ones(size(x_top));
    fill3(x_top,y_top,z_bottom,'cyan','FaceAlpha',0.3,'EdgeColor','none');
  end
end