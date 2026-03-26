%问题4主脚本
clear; clc; rng(12345);
%参数
g=9.805; R=10.0; v_sink=3.0; valid_win=20.0;
v_min=70.0; v_max=140.0;
T=[0, 200, 0];%目标中心
M0=[20000, 0, 2000]; vM=300.0; uM=-M0/norm(M0);
t_hit=norm(M0)/vM;%~66.999s
FY=[17800,     0, 1800;%FY1
      12000,  1400, 1400;%FY2
       6000, -3000,  700];%FY3
rad2deg_=@(x) x*180/pi;
deg2rad_=@(x) x*pi/180;
%时间离散与导弹轨迹 
dt=0.01;%可 0.005 提升精度
ts=(0:dt:(t_hit-dt)).';%N×1
N=numel(ts);
M=M0 +(vM.*ts).*uM;%N×3
U=T - M;%N×3
UU=sum(U.*U,2) +1e-12;%N×1
%三段时间窗（硬约束） 
W=[ 8 14;%FY1（略后移）
     23 29;%FY2
     42 48];%FY3
%分窗口 s 范围 
S_RANGE_PER=[0.85 0.98;%FY1
               0.60 0.85;%FY2
               0.35 0.65];%FY3
%网格参数 
GRID_TN=41;%每窗 t_det 网格
GRID_SN=11;%每窗 s 网格
%细化/惩罚参数 
alpha=0.40; beta=0.50; Tmin=2.5;
steps_big=[deg2rad_(6), 8.0, 2.0, 0.8];  iters_big=2400;
steps_small=[deg2rad_(3), 4.0, 1.0, 0.5];  iters_small=2400;
gamma_boost=0.7;   steps_fix=[deg2rad_(3), 3.0, 0.8, 0.4];  iters_fix=1400;
%第一步：每架机窗口内"确定性网格"取前2候选 
cands=cell(1,3);%每元素 K×4: [theta vF t_det tau]
for i=1:3
    Wi=W(i,:); Tgrid=linspace(Wi(1), Wi(2), GRID_TN);
    Sgrid=linspace(S_RANGE_PER(i,1), S_RANGE_PER(i,2), GRID_SN);
    best_list=[];%行：[t_single, theta, vF, t_det, tau]
    for td=Tgrid
        for s=Sgrid
            [th,vF,td2,tau,ok]=design_candidate(FY(i,:), td, s, Wi, T,M0,vM,uM,g, v_min,v_max, t_hit);
            if ~ok, continue; end
            t_single=score_single(FY(i,:), [th,vF,td2,tau], ts, dt, R,g,v_sink,valid_win, M,U,UU);
            if t_single > 0
                best_list=[best_list; t_single, th, vF, td2, tau]; 
            end
        end
    end
    if isempty(best_list)%兜底扩大 s
        Sgrid2=linspace(0.30, 0.99, 15);
        for td=Tgrid
            for s=Sgrid2
                [th,vF,td2,tau,ok]=design_candidate(FY(i,:), td, s, Wi, T,M0,vM,uM,g, v_min,v_max, t_hit);
                if ~ok, continue; end
                t_single=score_single(FY(i,:), [th,vF,td2,tau], ts, dt, R,g,v_sink,valid_win, M,U,UU);
                if t_single > 0
                    best_list=[best_list; t_single, th, vF, td2, tau]; 
                end
            end
        end
    end
    if isempty(best_list)
        [th,vF,td2,tau]=random_feasible(FY(i,:), v_min, v_max, Wi);
        cands{i}=[th,vF,td2,tau];
    else
        best_list=sortrows(best_list, -1);
        K=min(2, size(best_list,1));
        cands{i}=best_list(1:K, 2:5);
    end
end
%第二步：组合候选的带惩罚细化与无惩罚收敛 
comb_params_all=enumerate_combos(cands);%行向量 1×12
best_uni=-inf; best_params=[];
for r=1:size(comb_params_all,1)
    params0=reshape(comb_params_all(r,:), [4,3]).';%3×4
    params1=local_refine_with_penalties(params0, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU, v_min,v_max, alpha,beta,Tmin, steps_big, iters_big, W);
    params2=local_refine_with_penalties(params1, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU, v_min,v_max, 0,0,0, steps_small, iters_small, W);
    [uni_time, ~, ~, ~, ~]=score_union_and_overlap(params2, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU);
    if uni_time > best_uni, best_uni=uni_time; best_params=params2; end
end
%第三步：单机修复（逐架只动自己） 
for i_fix=1:3
    best_params=single_uav_boost(i_fix, best_params, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU, v_min,v_max, gamma_boost, steps_fix, iters_fix, W(i_fix,:));
end
%最终计算（区间+增量） 
[uni_time, ovlp_time, d2min, ~, indiv_times]=score_union_and_overlap(best_params, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU);
[U_intervals, ~]=extract_intervals_precise(d2min, ts, R);%并集区间（稳健插值）
%逐机独立区间/增量/几何点（绝不 NaN）
per=struct('phi',[],'v',[],'trel',[],'tau',[],'tdet',[],'D',[],'C0',[], ...
             'ints',[],'dur',[],'inc_ints',[],'inc_dur',[]);
U_so_far=zeros(0,2);
for i=1:3
    th=best_params(i,1); vF=best_params(i,2); td=best_params(i,3); tau=best_params(i,4);
    trel=td - tau; dir=[cos(th), sin(th), 0];
    D=FY(i,:) +vF*trel*dir;
    C0=[D(1)+vF*tau*dir(1), D(2)+vF*tau*dir(2), D(3)-0.5*g*tau^2];
    [Cx,Cy,Cz,mask]=cloud_center_series(FY(i,:), th, vF, td, tau, ts, g, v_sink, valid_win);
    d2=dist2_point_to_segment_series(Cx,Cy,Cz,M,U,UU); d2(~mask)=inf;
    [ints_i, dur_i]=extract_intervals_precise(d2, ts, R);
    inc_list=difference_intervals(ints_i, U_so_far);
    inc_dur=length_of_intervals(inc_list);
    U_so_far=union_intervals({U_so_far, ints_i});
    per(i).phi=rad2deg_(th);
    per(i).v=vF;
    per(i).trel=trel;
    per(i).tau=tau;
    per(i).tdet=td;
    per(i).D=D;
    per(i).C0=C0;
    per(i).ints=ints_i;
    per(i).dur=dur_i;
    per(i).inc_ints=inc_list;
    per(i).inc_dur=inc_dur;
end
%打印日志 
fprintf('逐发结果（按无人机编号排序）\n');
for i=1:3
    fprintf('FY%d: 航向=%.1f°, 速度=%.1f m/s, 投放=%.3f s, 引信=%.3f s, 起爆=%.3f s\n', ...
        i, per(i).phi, per(i).v, per(i).trel, per(i).tau, per(i).tdet);
    fprintf('单弹独立时长=%.3f s, 区间:%s\n', per(i).dur, intervals_str(per(i).ints));
    fprintf('并集增量时长=%.3f s, 区间:%s\n', per(i).inc_dur, intervals_str(per(i).inc_ints));
end
fprintf('三机联合并集 \n总时长=%.3f s（重叠=%.3f s）\n区间:%s\n', uni_time, ovlp_time, intervals_str(U_intervals));
%只写result2.xlsx 的 B2:J4
%列顺序：B 方向(°)C 速度D-F 投放点xyzG-I 起爆点xyzJ 有效干扰时长
out_cells=cell(3,9);
for r=1:3
    out_cells{r,1}=round(per(r).phi,6);
    out_cells{r,2}=round(per(r).v,6);
    out_cells{r,3}=round(per(r).D(1),6);
    out_cells{r,4}=round(per(r).D(2),6);
    out_cells{r,5}=round(per(r).D(3),6);
    out_cells{r,6}=round(per(r).C0(1),6);
    out_cells{r,7}=round(per(r).C0(2),6);
    out_cells{r,8}=round(per(r).C0(3),6);
    out_cells{r,9}=round(per(r).dur,3);%时长保留 0.001 s
end
writecell(out_cells, 'result2.xlsx', 'Sheet', 1, 'Range', 'B2:J4');
disp('已按要求写入 result2.xlsx 的 B2:J4 ');
%作图与 PNG（中文文件名） 
%图1：最小距离曲线
f1=figure('Name','图1_最小距离曲线','Color','w'); hold on; grid on;
plot(ts, sqrt(max(d2min,0)), 'LineWidth',1.6);
yline(R,'--','R','LineWidth',1.2);
title('图1  最小距离曲线 d_{min}(t)'); xlabel('时间 / s'); ylabel('距离 / m');
save_png(f1, '图1_最小距离曲线.png');
%图2：三机各自距离曲线
f2=figure('Name','图2_各无人机距离曲线','Color','w'); hold on; grid on;
colors=get(gca,'ColorOrder'); leg=cell(1,3);
for i=1:3
    [Cx,Cy,Cz,mask]=cloud_center_series(FY(i,:), best_params(i,1), best_params(i,2), best_params(i,3), best_params(i,4), ts, g, v_sink, valid_win);
    d2=dist2_point_to_segment_series(Cx,Cy,Cz,M,U,UU); d2(~mask)=nan;%只画有效窗
    plot(ts, sqrt(d2), 'LineWidth',1.4, 'Color', colors(i,:));
    leg{i}=sprintf('FY%d',i);
end
yline(R,'--','R','LineWidth',1.2);
title('图2  各无人机 d(t)'); xlabel('时间 / s'); ylabel('距离 / m'); legend(leg,'Location','best');
save_png(f2, '图2_各无人机距离曲线.png');
%图3：区间时间轴（3 行独立 +1 行并集）
f3=figure('Name','图3_时间轴区间','Color','w'); tiledlayout(4,1,'Padding','compact','TileSpacing','compact');
for i=1:3
    nexttile; hold on; grid on; draw_intervals(per(i).ints, i, sprintf('FY%d 独立区间',i));
end
nexttile; hold on; grid on; draw_intervals(U_intervals, 4, '并集区间');
save_png(f3, '图3_时间轴区间.png');
%图4：三维场景
f4=figure('Name','图4_三维场景','Color','w'); hold on; grid on; axis equal;
plot3(M(:,1),M(:,2),M(:,3),'k-','LineWidth',1.2);
scatter3(T(1),T(2),T(3),60,'filled','d'); text(T(1),T(2),T(3)+2,'T');
for i=1:3
    C0=per(i).C0;
    scatter3(C0(1),C0(2),C0(3),50,'filled'); text(C0(1),C0(2),C0(3)+2,sprintf('C0_%d',i));
end
xlabel('x / m'); ylabel('y / m'); zlabel('z / m'); view(45,22);
title('图4  场景示意（导弹轨迹 +起爆点）');
save_png(f4, '图4_三维场景.png');
%二合一：图1+图3（并集）
f2in1=figure('Name','图_二合一','Color','w'); tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
nexttile; copyobj(allchild(f1.CurrentAxes), gca); grid on; xlabel('时间 / s'); ylabel('距离 / m'); title('最小距离曲线'); yline(R,'--','R');
nexttile; draw_intervals(U_intervals, 1, '并集区间（缩略）'); grid on;
save_png(f2in1, '图_二合一.png');
%四合一：图1~图4
f4in1=figure('Name','图_四合一','Color','w'); tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
ax=gobjects(4,1); for k=1:4, ax(k)=nexttile; end
axes(ax(1)); copyobj(allchild(f1.CurrentAxes), gca); title('最小距离曲线'); grid on; xlabel('时间 / s'); ylabel('距离 / m'); yline(R,'--','R');
axes(ax(2)); copy_children(f2, gca); title('各无人机 d(t)'); grid on; xlabel('时间 / s'); ylabel('距离 / m'); yline(R,'--','R');
axes(ax(3)); draw_intervals(U_intervals, 1, '并集区间'); grid on;
axes(ax(4)); copy_children(f4, gca); axis equal; title('场景三维'); grid on; xlabel('x / m'); ylabel('y / m'); zlabel('z / m');
save_png(f4in1, '图_四合一.png');
disp('PNG 已保存：图1_最小距离曲线.png, 图2_各无人机距离曲线.png, 图3_时间轴区间.png, 图4_三维场景.png, 图_二合一.png, 图_四合一.png');
%函数区
function combos=enumerate_combos(cands)
    K1=size(cands{1},1); K2=size(cands{2},1); K3=size(cands{3},1);
    combos=zeros(K1*K2*K3, 12); r=1;
    for a=1:K1, for b=1:K2, for c=1:K3
        combos(r,:)=[cands{1}(a,:), cands{2}(b,:), cands{3}(c,:)]; r=r+1;
    end, end, end
end
function [th,vF,td,tau,ok]=design_candidate(F0, td_in, s, Wi, T, M0, vM, uM, g, v_min, v_max, t_hit)
    ok=false; td=min(Wi(2), max(Wi(1), td_in));
    Mt=M0 +vM*td*uM;  P=T +s*(Mt - T);
    dx=P(1)-F0(1); dy=P(2)-F0(2); dist_xy=hypot(dx,dy);
    if td<1e-6, td=Wi(1); end
    vF=dist_xy/td;
    if vF<v_min || vF>v_max
        v_target=min(max(vF, v_min), v_max);
        td=min(Wi(2), max(Wi(1), dist_xy/v_target));
        Mt=M0 +vM*td*uM;  P=T +s*(Mt - T);
        dx=P(1)-F0(1); dy=P(2)-F0(2); dist_xy=hypot(dx,dy);
        vF=dist_xy/td;
    end
    th=atan2(dy,dx);
%垂直对齐
    zz=F0(3)-P(3);
    tau=0.0; tau2=2.0*zz/g; if tau2>0, tau=sqrt(max(tau2,0)); end
    if td <=tau, tau=max(0.0, td - 0.3); end
    if td>=Wi(1) && td<=Wi(2) && vF>=v_min && vF<=v_max && td>=tau && td<=t_hit-2.0
        ok=true;
    end
end
function t_single=score_single(F0, p, ts, dt, R, g, v_sink, valid_win, M, U, UU)
    [Cx,Cy,Cz,mask]=cloud_center_series(F0, p(1), p(2), p(3), p(4), ts, g, v_sink, valid_win);
    d2=dist2_point_to_segment_series(Cx,Cy,Cz,M,U,UU); d2(~mask)=inf;
    t_single=sum(d2 <=R*R)*dt;
end
function params=local_refine_with_penalties(params0, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU, v_min,v_max, alpha,beta,Tmin, steps0, iters, W)
    params=params0; steps=steps0;
    [uni0, ovl0, ~, ~, indiv0]=score_union_and_overlap(params, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU);
    bestScore=uni0 - alpha*ovl0 - beta*sum(max(0, Tmin - indiv0));
    for k=1:iters
        i=mod(k-1,3)+1;
        th=params(i,1); vF=params(i,2); td=params(i,3); tau=params(i,4);
        dth=(2*rand-1)*steps(1); dv=(2*rand-1)*steps(2);
        dtd=(2*rand-1)*steps(3); dtau=(2*rand-1)*steps(4);
        th2=th+dth; vF2=min(max(vF+dv, v_min), v_max);
        td2=min(W(i,2), max(W(i,1), td +dtd)); tau2=max(0.0, tau +dtau);
        if td2 < tau2, continue; end
        trial=params; trial(i,:)=[th2,vF2,td2,tau2];
        [uni2, ovl2, ~, ~, indiv2]=score_union_and_overlap(trial, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU);
        score2=uni2 - alpha*ovl2 - beta*sum(max(0, Tmin - indiv2));
        if score2 > bestScore, bestScore=score2; params=trial; steps=steps*0.996; end
    end
end
function params=single_uav_boost(iFix, params0, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU, v_min,v_max, gamma, steps0, iters, Wi)
    params=params0; steps=steps0;
    [uni0,~,~,~,indiv0]=score_union_and_overlap(params,FY,ts,dt,R,g,v_sink,valid_win,M,U,UU);
    bestScore=uni0 +gamma*indiv0(iFix);
    for k=1:iters
        th=params(iFix,1); vF=params(iFix,2); td=params(iFix,3); tau=params(iFix,4);
        dth=(2*rand-1)*steps(1); dv=(2*rand-1)*steps(2);
        dtd=(2*rand-1)*steps(3); dtau=(2*rand-1)*steps(4);
        th2=th+dth; vF2=min(max(vF+dv, v_min), v_max);
        td2=min(Wi(2), max(Wi(1), td +dtd)); tau2=max(0.0, tau +dtau);
        if td2<tau2, continue; end
        trial=params; trial(iFix,:)=[th2,vF2,td2,tau2];
        [uni2,~,~,~,indiv2]=score_union_and_overlap(trial,FY,ts,dt,R,g,v_sink,valid_win,M,U,UU);
        score2=uni2 +gamma*indiv2(iFix);
        if score2 > bestScore, bestScore=score2; params=trial; steps=steps*0.996; end
    end
end
function [uni, ovlp, d2min, anyCov, indiv]=score_union_and_overlap(params3, FY, ts, dt, R,g,v_sink,valid_win, M,U,UU)
    N=numel(ts);
    d2s=inf(N,3); covB=false(N,3); indiv=zeros(1,3);
    for i=1:3
        [Cx,Cy,Cz,mask]=cloud_center_series(FY(i,:), params3(i,1), params3(i,2), params3(i,3), params3(i,4), ts, g, v_sink, valid_win);
        if all(isnan(Cx)), uni=-1; ovlp=inf; d2min=[]; anyCov=[]; indiv(:)=0; return; end
        d2=dist2_point_to_segment_series(Cx,Cy,Cz,M,U,UU); d2(~mask)=inf;
        d2s(:,i)=d2; covB(:,i)=(d2<=R*R); indiv(i)=sum(covB(:,i))*dt;
    end
    anyCov=any(covB,2);
    uni=sum(anyCov)*dt;
    multi=sum(covB,2);
    ovlp=sum(multi)*dt - uni;
    d2min=min(d2s,[],2);
end
function [Cx, Cy, Cz, mask]=cloud_center_series(F0, theta, vF, t_det, tau, ts, g, v_sink, valid_win)
    N=numel(ts);
    Cx=nan(N,1); Cy=nan(N,1); Cz=nan(N,1); mask=false(N,1);
    if (vF<70)||(vF>140)||(t_det<0)||(tau<0)||(t_det<tau), return; end
    x0=F0(1)+vF*cos(theta)*t_det;
    y0=F0(2)+vF*sin(theta)*t_det;
    z0=F0(3)-0.5*g*tau^2;
    mask=(ts>=t_det)&(ts<=t_det+valid_win);
    Cx(mask)=x0; Cy(mask)=y0; Cz(mask)=z0 - v_sink*(ts(mask)-t_det);
end
function d2=dist2_point_to_segment_series(Px,Py,Pz,M,U,UU)
    Wx=Px(:)-M(:,1); Wy=Py(:)-M(:,2); Wz=Pz(:)-M(:,3);
    WU=Wx.*U(:,1)+Wy.*U(:,2)+Wz.*U(:,3);
    lam=max(0,min(1, WU./UU));
    PxS=M(:,1)+lam.*U(:,1); PyS=M(:,2)+lam.*U(:,2); PzS=M(:,3)+lam.*U(:,3);
    dx=Px(:)-PxS; dy=Py(:)-PyS; dz=Pz(:)-PzS;
    d2=dx.*dx+dy.*dy+dz.*dz;
end
function [th,vF,t_det,tau]=random_feasible(~, v_min, v_max, Wi)
    th=(rand*2*pi - pi); vF=v_min +(v_max-v_min)*rand;
    t_det=Wi(1) +(Wi(2)-Wi(1))*rand;
    tau=rand*max(0.0, min(10.0, t_det-0.3));
end
%起点在内无穷趋近的有限交叉、尾点在内都能处理
function [intervals,total]=extract_intervals_precise(d2, ts, R)
%d2: 距离平方（含 Inf），ts: 时间列向量，R: 半径
    y=sqrt(max(d2,0)) - R;%y<=0 表示命中
    y(~isfinite(y))=1e9;%把 Inf 裁成大正数，避免 ∞/∞
    hit=(y <=0);
    intervals=zeros(0,2);
    if isempty(ts), total=0; return; end
    in_seg=hit(1);%起点是否已在内
    t_enter=[];%当前段的进入时刻
    if in_seg
        t_enter=ts(1);%起点就命中：从窗口起点开始计
    end
    for i=1:numel(ts)-1
        if hit(i) ~=hit(i+1)
            di=y(i); dj=y(i+1);
            denom=(dj - di);
            if ~isfinite(denom) || denom==0
                t_cross=ts(i);%极端退化：用左端点兜底
            else
                t_cross=ts(i) +(0 - di) * (ts(i+1)-ts(i)) / denom;
            end
            if ~hit(i) && hit(i+1)
                t_enter=t_cross; in_seg=true;
            elseif hit(i) && ~hit(i+1)
                if isempty(t_enter), t_enter=ts(1); end
                intervals(end+1,:)=[t_enter, t_cross]; 
                t_enter=[]; in_seg=false;
            end
        end
    end
    %如果一直在内或以命中结束，补尾
    if in_seg
        if isempty(t_enter), t_enter=ts(1); end
        intervals(end+1,:)=[t_enter, ts(end)]; 
    end
    %去除非正宽度
    if ~isempty(intervals)
        intervals=intervals(intervals(:,2) > intervals(:,1), :);
    end
    total=length_of_intervals(intervals);
end
%区间集合工具（辅助函数）
function U=union_intervals(cells)
    all=vertcat(cells{:});
    if isempty(all), U=zeros(0,2); return; end
    all=sortrows(all,1);
    U=all(1,:);
    for i=2:size(all,1)
        if all(i,1) <=U(end,2), U(end,2)=max(U(end,2), all(i,2));
        else, U=[U; all(i,:)]; 
        end
    end
end
function D=difference_intervals(A, B)
    if isempty(A), D=zeros(0,2); return; end
    if isempty(B), D=A; return; end
    D=zeros(0,2); i=1; j=1;
    while i<=size(A,1)
        a1=A(i,1); a2=A(i,2);
        while j<=size(B,1) && B(j,2) <=a1, j=j+1; end
        cur=[a1, a2]; jj=j;
        while jj<=size(B,1) && B(jj,1) < cur(2)
            b1=B(jj,1); b2=B(jj,2);
            if b1 <=cur(1) && b2 >=cur(2), cur=[]; break;
            elseif b1 <=cur(1) && b2 < cur(2), cur(1)=max(cur(1), b2);
            elseif b1 > cur(1) && b2 < cur(2), D=[D; cur(1), b1]; cur(1)=b2; 
            elseif b1 > cur(1) && b1 < cur(2) && b2 >=cur(2), D=[D; cur(1), b1]; cur=[]; break; 
            end
            jj=jj+1;
        end
        if ~isempty(cur) && cur(2) > cur(1), D=[D; cur]; end 
        i=i+1;
    end
    if ~isempty(D), D=union_intervals({D}); end
end
function total=length_of_intervals(ints)
    if isempty(ints), total=0; else, total=sum(ints(:,2)-ints(:,1)); end
end
%打印与输出辅助函数
function s=intervals_str(ints)
    if isempty(ints), s='（无）'; return; end
    parts=arrayfun(@(i) sprintf('[%.3f,%.3f]',ints(i,1),ints(i,2)), (1:size(ints,1))','UniformOutput',false);
    s=strjoin(parts,'+');
end
%作图辅助
function draw_intervals(ints, row, ttl)
    if isempty(ints), title([ttl,'（无）']); plot(NaN,NaN); return; end
    y=(row-0.4) * ones(size(ints,1),1);
    for k=1:size(ints,1)
        plot([ints(k,1),ints(k,2)],[y(k),y(k)],'LineWidth',6); hold on;
    end
    title(ttl); xlabel('时间 / s'); ylim([row-1,row]);
end
function save_png(fig_handle, filename)
    try exportgraphics(fig_handle, filename, 'Resolution', 200);
    catch, saveas(fig_handle, filename); end
end
function copy_children(srcFig, dstAx)
    axes(srcFig.CurrentAxes);
    ch=allchild(gca);
    copyobj(ch, dstAx);
end
