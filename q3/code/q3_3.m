function q3_3()
%问题三：圆柱面/顶面模型
%输出打印: result1_q3_3.xlsx
g=9.805;%重力加速度
r_smoke=10;%烟幕半径
sink_v=3;%下沉速度
smoke_window=20;%起爆后有效时窗
dt_scan=0.01;%判据时间步长
scan_horizon=20.0;%每弹向后扫描 20 s
%圆柱几何：底心(0,200,0)，半径 7 m，高 10 m
cyl_R=7;cyl_H=10;cyl_cx=0;cyl_cy=200;
%角度×高度采样（可按需加密）
Ntheta=90;Nz=11;
thetas=linspace(0,2*pi,Ntheta);
zs=linspace(0,cyl_H,Nz);
[TH,ZZ]=meshgrid(thetas,zs);
CX=cyl_cx+cyl_R*cos(TH);
CY=cyl_cy+cyl_R*sin(TH);
cyl_pts=[CX(:),CY(:),ZZ(:)];%侧面 + 顶面环（底面内部不必采样）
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
%稍放宽 te2/te3 的右端，便于找到非空区间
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
fprintf('速度 v = %.3f m/s，航向角 = %.6f 度（相对 +x）= 西偏北 %.3f 度\n',...
  v,heading_deg,180-heading_deg);
fprintf('起爆时刻 te = [%.3f, %.3f, %.3f] s\n',P.tes(1),P.tes(2),P.tes(3));
fprintf('投弹时刻 td = [%.3f, %.3f, %.3f] s（间隔 %.3f, %.3f ≥ 1s）\n',...
  P.tds(1),P.tds(2),P.tds(3),P.tds(2)-P.tds(1),P.tds(3)-P.tds(2));
for i=1:3
  fprintf('第%d弹：爆点(%.2f,%.2f,%.2f)，投点(%.2f,%.2f,%.2f)，Δt=%.3f s\n',...
    i,P.expl(i,1),P.expl(i,2),P.expl(i,3),P.drop(i,1),P.drop(i,2),P.drop(i,3),P.fuse(i));
  fprintf('         遮蔽区间[%.6f, %.6f]，单弹时长 %.6f s\n',...
    P.intervals(i,1),P.intervals(i,2),diff(P.intervals(i,:)));
end
fprintf('三弹并集（圆柱面）= %.6f s\n',P.union_time);
%写 Excel（所有列都 3 行）
T=table((1:3)',repmat(heading_deg,3,1),repmat(v,3,1),...
  P.tds(:),P.tes(:),...
  P.drop(:,1),P.drop(:,2),P.drop(:,3),...
  P.expl(:,1),P.expl(:,2),P.expl(:,3),...
  P.fuse(:),P.intervals(:,1),P.intervals(:,2),...
 'VariableNames',{'idx','heading_deg','speed_mps','t_drop_s','t_explode_s',...
  'drop_X','drop_Y','drop_Z','expl_X','expl_Y','expl_Z','fuse_dt_s',...
  'cover_start_s','cover_end_s'});
writetable(T,'result1_q3_3.xlsx','Sheet','result1');
writetable(table(P.union_time,'VariableNames',{'union_coverage_s'}),...
           'result1_q3_3.xlsx','Sheet','summary');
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
    %遮蔽区间：dmin(S, segment(M->Q_j)) ≤ r_smoke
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
    %P: 1×3；A: 1×3；Qs: N×3（每个 Q_j 与 A 构成一条线段）
    V=Qs-A;%N×3
    denom=sum(V.^2,2);%N×1
    w=P-A;%1×3
    tau=(V(:,1)*w(1)+V(:,2)*w(2)+V(:,3)*w(3))./denom;%N×1
    tau=max(0,min(1,tau));
    C=A+V.*tau;%N×3 最近点
    d=sqrt(sum((C-P).^2,2));
    dmin=min(d);
  end
  function tr=refine_linear(t1,t2,d1,d2,rth)
    if d1==d2,tr=(t1+t2)/2;return;end
    tr=t1+(t2-t1)*(rth-d1)/(d2-d1);
    tr=max(min(tr,t2),t1);
  end
  function L=union_len(I)
    %仅合并"非 NaN 行"；全 NaN 时返回 0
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
end