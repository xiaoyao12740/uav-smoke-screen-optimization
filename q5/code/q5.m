function q5
clc;clear;close all;try rng('default');end
fprintf('问题5 一体化求解开始\n');
%目标圆柱
T=[0,200,0];rT=7;hT=10;
%三枚导弹从远处指向真目标
M0=[20000,0,2000;%M1
      19000,600,2100;%M2
      18000,-600,1900];%M3
vM=300;%m/s
uM=unit(T- M0);
%五架无人机
FY=[17800,0,1800;%FY1
      12000,1400,1400;%FY2
       6000,-3000,700;%FY3
      11000,2000,1800;%FY4
      13000,-2000,1300];%FY5
%物理约束与评估
g=9.805;v_sink=3.0;R=10.0;t_cloud=20.0;
vmin=70;vmax=140;sep_min=1.0;Tmax=58;dt_eval=0.02;
excelFile='result3.xlsx';sheet=1;
%主方案选择的发数（论文主结果），建议8~12
K_select=11;
%灵敏度分析：K从 6 到 14（做曲线与PNG）
K_sense=6:14;
%贪心加权
w_base_eps=0.25;%欠覆盖平滑项
uav_bonus=0.25;%每少用一档(0/1/2/3)加的软奖励秒数
quota_pref=2;%每枚导弹预热目标（优先凑够前2发）
%候选生成参数（LOS引导）
Tq=6:2:44;%参考时刻
slist=[0.15,0.35,0.55,0.75,0.90,0.97];
vgrid=70:10:140;
keepPerM=240;%每导弹保留上限
%预计算
tgrid=0:dt_eval:Tmax;
Mpos=@(m,t) M0(m,:)+vM*t.*uM(m,:);
%步骤1/5 候选生成（LOS引导+分池）
fprintf('步骤1/5 候选生成（LOS 引导 & 分导弹分池）...\n');
candPools=cell(3,1);
for m=1:3
    buf=struct('m',{},'fy',{},'theta',{},'v',{},'t_rel',{},'fuse',{},...
                 't_det',{},'P_rel',{},'C_e',{},'dur',{},'ivals',{});
    for Tref=Tq
        B=Mpos(m,Tref);
        A=cyl_touch_point(T,rT,hT,B);
        vseg=B- A;
        for s=slist
            Q=A+s*vseg;Qxy=Q(1:2);Qz=Q(3);
            for fyIdx=1:5
                F0=FY(fyIdx,:);
                dxy=Qxy- F0(1:2);Lxy=norm(dxy);
                if Lxy<1e-6,continue;end
                dir=dxy/Lxy;theta=atan2d(dir(2),dir(1));
                for v=vgrid
                    t_det=Lxy/v;
                    if t_det<=0 || t_det>Tmax,continue;end
                    dz=F0(3)- Qz;if dz<=0,continue;end
                    fuse=sqrt(2*dz/g);
                    t_rel=t_det- fuse;if t_rel<0,continue;end
                    %投放/起爆点
                    P_rel=[F0(1:2)+v*t_rel*dir,F0(3)];
                    C_e=[F0(1:2)+v*t_det*dir,F0(3)-0.5*g*fuse^2];
                    %单导弹 m 的覆盖时间窗（R=10固定）
                    [dur,ivals]=eval_one_missile(M0(m,:),uM(m,:),vM,...
                        T,C_e,t_det,R,v_sink,t_cloud,dt_eval,Tmax);
                    if dur>0.02
                        rec=struct('m',m,'fy',fyIdx,'theta',theta,'v',v,...
                                   't_rel',t_rel,'fuse',fuse,'t_det',t_det,...
                                   'P_rel',P_rel,'C_e',C_e,'dur',dur,'ivals',ivals);
                        buf(end+1)=rec;
                    end
                end
            end
        end
    end
    %去重+截断
    if ~isempty(buf)
        key=arrayfun(@(r) sprintf('%d_%.1f_%d_%.2f',r.fy,r.theta,round(r.v),r.t_det),buf,'uni',0);
        [~,ia]=unique(key);buf=buf(ia);
        [~,ord]=sort([buf.dur],'descend');buf=buf(ord);
        buf=buf(1:min(keepPerM,numel(buf)));
    end
    candPools{m}=buf;
    fprintf('  M%d 候选：%d 条\n',m,numel(buf));
end
%步骤2/5 主方案求解（K_select）并输出到 Excel、画图
[picked,covered,logSel]=solve_once(K_select,candPools,tgrid,dt_eval,...
    w_base_eps,uav_bonus,quota_pref,sep_min);
%覆盖统计（分导弹 & 并集）
tot_m=sum(covered,2)*dt_eval;
union_mask=any(covered,1);
tot_union=sum(union_mask)*dt_eval;
fprintf('步骤2/5 统计：M1=%.3fs, M2=%.3fs, M3=%.3fs, 并集=%.3fs, 合计(逐导弹相加)=%.3fs\n',...
    tot_m(1),tot_m(2),tot_m(3),tot_union,sum(tot_m));
%详细日志（便于论文引用）
fprintf('选中明细（按加入顺序）\n');
for q=1:numel(logSel)
    L=logSel(q);
    fprintf('第#%02d号遮蔽弹 装载于无人机FY%d 作用于导弹 M%d 投放时刻=%.2f, 起爆时刻=%.2f, 该弹有效遮蔽时间=%.2fs, 边际=%.2fs\n',...
        q,L.fy,L.m,L.t_rel,L.t_det,L.dur,L.gain);
end
%写Excel（两次锁表写入）
write_to_excel(picked,candPools,excelFile,sheet);
%绘图与保存
plot_coverage_masks(covered,tgrid,'覆盖序列_分导弹.png');%三导弹覆盖序列
plot_union_mask(union_mask,tgrid,'覆盖序列_时间并集.png');%并集序列
plot_marginal_curve(logSel,'边际收益曲线.png');%边际收益曲线
plot_plan_xy(picked,candPools,FY,M0,uM,T,'几何示意_XY.png');%XY 平面几何图
plot_gantt_by_shot(picked,candPools,'甘特图_每发覆盖.png');%每发甘特图
%步骤3/5 K灵敏度（中文图名）
fprintf('步骤3/5 灵敏度（K=6到14），正在分析临界K值……\n');
S_m=zeros(3,numel(K_sense));
S_u=zeros(1,numel(K_sense));
for idx=1:numel(K_sense)
    K=K_sense(idx);
    [~,coveredK,~]=solve_once(K,candPools,tgrid,dt_eval,...
        w_base_eps,uav_bonus,quota_pref,sep_min);
    S_m(:,idx)=sum(coveredK,2)*dt_eval;
    S_u(idx)=sum(any(coveredK,1))*dt_eval;
end
plot_sensitivity(K_sense,S_m,S_u,'灵敏度_K.png');
[Ksuggest,elbowInfo]=pick_K_by_elbow(K_sense,S_u);
fprintf('步骤3/5 K建议（并集肘部法）：%d（拐点=%.2fs→%.2fs，斜率变化=%.2f）\n',...
    Ksuggest,elbowInfo.y1,elbowInfo.y2,elbowInfo.deltaSlope);
%步骤4/5 物理参数 ±10%灵敏度检验（中文图名）
fprintf('步骤4/5 物理参数±10%灵敏度检验……\n');
factors=[0.9,1.0,1.1];
%云团寿命 t_cloud
Su_tc=zeros(1,3); Sm_tc=zeros(3,3);
for i=1:3
    tc=t_cloud*factors(i);
    cand=make_candPools(T,rT,hT,M0,uM,vM,FY,g,v_sink,tc,Tmax,dt_eval,Tq,slist,vgrid,keepPerM);
    [~,covK,~]=solve_once(K_select,cand,tgrid,dt_eval,w_base_eps,uav_bonus,quota_pref,sep_min);
    Sm_tc(:,i)=sum(covK,2)*dt_eval; Su_tc(i)=sum(any(covK,1))*dt_eval;
end
plot_param_sens_chs(factors,Sm_tc,Su_tc,'云团寿命 × (1±10%)','灵敏度_云团寿命.png');
E_tc=(Su_tc(3)-Su_tc(1))/(0.2*Su_tc(2));
fprintf('  云团寿命 弹性（对并集时长）：%.3f\n',E_tc);
%下沉速度 v_sink
Su_vs=zeros(1,3); Sm_vs=zeros(3,3);
for i=1:3
    vs=v_sink*factors(i);
    cand=make_candPools(T,rT,hT,M0,uM,vM,FY,g,vs,t_cloud,Tmax,dt_eval,Tq,slist,vgrid,keepPerM);
    [~,covK,~]=solve_once(K_select,cand,tgrid,dt_eval,w_base_eps,uav_bonus,quota_pref,sep_min);
    Sm_vs(:,i)=sum(covK,2)*dt_eval; Su_vs(i)=sum(any(covK,1))*dt_eval;
end
plot_param_sens_chs(factors,Sm_vs,Su_vs,'下沉速度 × (1±10%)','灵敏度_下沉速度.png');
E_vs=(Su_vs(3)-Su_vs(1))/(0.2*Su_vs(2));
fprintf('  下沉速度 弹性（对并集时长）：%.3f\n',E_vs);
%重力加速度 g
Su_g=zeros(1,3); Sm_g=zeros(3,3);
for i=1:3
    gk=g*factors(i);
    cand=make_candPools(T,rT,hT,M0,uM,vM,FY,gk,v_sink,t_cloud,Tmax,dt_eval,Tq,slist,vgrid,keepPerM);
    [~,covK,~]=solve_once(K_select,cand,tgrid,dt_eval,w_base_eps,uav_bonus,quota_pref,sep_min);
    Sm_g(:,i)=sum(covK,2)*dt_eval; Su_g(i)=sum(any(covK,1))*dt_eval;
end
plot_param_sens_chs(factors,Sm_g,Su_g,'重力加速度 × (1±10%)','灵敏度_重力加速度.png');
E_g=(Su_g(3)-Su_g(1))/(0.2*Su_g(2));
fprintf('  重力加速度 弹性（对并集时长）：%.3f\n',E_g);
%速度能力（用 vgrid 等比缩放模拟）
Su_sp=zeros(1,3); Sm_sp=zeros(3,3);
for i=1:3
    scale=factors(i);
    vgrid_s=unique(max(50,min(200,round(vgrid*scale))));
    cand=make_candPools(T,rT,hT,M0,uM,vM,FY,g,v_sink,t_cloud,Tmax,dt_eval,Tq,slist,vgrid_s,keepPerM);
    [~,covK,~]=solve_once(K_select,cand,tgrid,dt_eval,w_base_eps,uav_bonus,quota_pref,sep_min);
    Sm_sp(:,i)=sum(covK,2)*dt_eval; Su_sp(i)=sum(any(covK,1))*dt_eval;
end
plot_param_sens_chs(factors,Sm_sp,Su_sp,'无人机速度能力 × (1±10%)','灵敏度_速度能力.png');
E_sp=(Su_sp(3)-Su_sp(1))/(0.2*Su_sp(2));
fprintf('  无人机速度能力 弹性（对并集时长）：%.3f\n',E_sp);
fprintf('步骤5/5 全部完成。K灵敏度与物理参数灵敏度的中文图像已保存。\n');
end
%子函数：一次求解（返回选择集合、覆盖mask、选择日志）
function [picked,covered,logSel]=solve_once(K_select,candPools,tgrid,dt_eval,...
    w_base_eps,uav_bonus,quota_pref,sep_min)
covered=false(3,numel(tgrid));
usedCnt=zeros(1,5);
lastRel=-inf(1,5);
picked=struct('m',{},'k',{});
logSel=struct('m',{},'fy',{},'t_rel',{},'t_det',{},'dur',{},'gain',{});
%汇总大列表并按单发时长排序（初始优先级）
big=struct('m',{},'idx',{},'dur',{});
for m=1:3
    for k=1:numel(candPools{m})
        big(end+1)=struct('m',m,'idx',k,'dur',candPools{m}(k).dur);
    end
end
if isempty(big),return;end
[~,ord]=sort([big.dur],'descend');big=big(ord);
while numel(picked)<K_select
    bestGain=0;bestPick=[];
    %导弹欠覆盖权重（覆盖越少越大）
    w=zeros(1,3);
    for m=1:3
        frac=sum(covered(m,:))/numel(tgrid);
        w(m)=1/(w_base_eps+frac);
    end
    for p=1:numel(big)
        m=big(p).m;k=big(p).idx;R=candPools{m}(k);fy=R.fy;
        if usedCnt(fy)>=3,continue;end
        if R.t_rel < lastRel(fy)+sep_min,continue;end
        %候选覆盖mask（只对其目标导弹 m）
        cmask=false(1,numel(tgrid));
        for iv=1:size(R.ivals,1)
            idx=(tgrid>=R.ivals(iv,1))&(tgrid<=R.ivals(iv,2));
            cmask(idx)=true;
        end
        inc=sum(~covered(m,:) & cmask)*dt_eval;%纯边际覆盖
        %预热补偿（每导弹前 quota_pref 发加倍）
        if isempty(picked),cnt_m=0;else,cnt_m=sum([picked.m]==m);end
        w_use=w(m) * ( (cnt_m<quota_pref)*2.0+(cnt_m>=quota_pref)*1.0 );
        %无人机均衡"软奖励"
        bonus=uav_bonus * (1- usedCnt(fy)/3);
        gain=w_use*inc+bonus;
        if gain > bestGain+1e-9
            bestGain=gain;bestPick=[m,k,fy,inc,R.t_rel,R.t_det,R.dur];
        end
    end
    if isempty(bestPick) || bestGain<=1e-6,break;end
    m=bestPick(1);k=bestPick(2);fy=bestPick(3);R=candPools{m}(k);
    %接受
    cmask=false(1,numel(tgrid));
    for iv=1:size(R.ivals,1)
        idx=(tgrid>=R.ivals(iv,1))&(tgrid<=R.ivals(iv,2));
        cmask(idx)=true;
    end
    covered(m,:)=covered(m,:)|cmask;
    usedCnt(fy)=usedCnt(fy)+1;lastRel(fy)=R.t_rel;
    picked(end+1)=struct('m',m,'k',k);
    logSel(end+1)=struct('m',m,'fy',fy,'t_rel',R.t_rel,'t_det',R.t_det,...
                         'dur',R.dur,'gain',bestGain);
    %移除已选
    rm=find([big.m]==m & [big.idx]==k,1);if ~isempty(rm),big(rm)=[];end
end
end
%子函数：写 Excel（两次锁表；A/D 不动）
function write_to_excel(picked,candPools,excelFile,sheet)
fprintf('写表：准备 Excel 行号……\n');
raw=readcell(excelFile,'Sheet',sheet);
Acol=raw(2:end,1);Dcol=raw(2:end,4);
rowIdx=nan(5,3);
for r=1:numel(Acol)
    fyid=parseFY(Acol{r});dnum=Dcol{r};
    if ~isnan(fyid) && isnumeric(dnum) && dnum>=1 && dnum<=3
        rowIdx(fyid,dnum)=r+1;%+1还原到整表行号
    end
end
rowsAll=rowIdx(~isnan(rowIdx));
blank8=repmat({''},1,8);blank2=repmat({''},1,2);
%分FY桶并排序（按t_rel）
bkt=cell(5,1);
for q=1:numel(picked)
    m=picked(q).m;k=picked(q).k;R=candPools{m}(k);
    bkt{R.fy}=[bkt{R.fy};struct('m',m,'R',R)];
end
for fy=1:5
    if isempty(bkt{fy}),continue;end
    [~,ord]=sort(arrayfun(@(x)x.R.t_rel,bkt{fy}));
    bkt{fy}=bkt{fy}(ord);
    if numel(bkt{fy})>3,bkt{fy}=bkt{fy}(1:3);end
end
%先清除E–L，再填写
for rr=rowsAll(:).',writecell(blank8,excelFile,'Sheet',sheet,'Range',sprintf('E%d:L%d',rr,rr));end
for fy=1:5
    availRows=rowIdx(fy,:);availRows=availRows(~isnan(availRows));
    if isempty(availRows) || isempty(bkt{fy}),continue;end
    nfill=min(numel(bkt{fy}),numel(availRows));
    for j=1:nfill
        rr=availRows(j);R=bkt{fy}(j).R;
        rowEL={R.P_rel(1),R.P_rel(2),R.P_rel(3),R.C_e(1),R.C_e(2),R.C_e(3),R.dur,bkt{fy}(j).m};
        writecell(rowEL,excelFile,'Sheet',sheet,'Range',sprintf('E%d:L%d',rr,rr));
    end
end
%同理B–C（同一FY三行同填第一枚的方向/速度）
for rr=rowsAll(:).',writecell(blank2,excelFile,'Sheet',sheet,'Range',sprintf('B%d:C%d',rr,rr));end
for fy=1:5
    availRows=rowIdx(fy,:);availRows=availRows(~isnan(availRows));
    if isempty(availRows) || isempty(bkt{fy}),continue;end
    th=bkt{fy}(1).R.theta;vv=bkt{fy}(1).R.v;
    for rr=availRows(:).'
        writematrix([th,vv],excelFile,'Sheet',sheet,'Range',sprintf('B%d:C%d',rr,rr));
    end
end
fprintf('写表已完成，（按题中要求写入B–C，E–L列）。\n');
end
%子函数：覆盖序列（分导弹）
function plot_coverage_masks(covered,tgrid,fn)
figure('Color','w');hold on;
for m=1:3
    y=m+0.8*covered(m,:);%把0/1抬高到对应导弹的y轨
    plot(tgrid,y,'LineWidth',1.2);
end
yticks(1:3);yticklabels({'M1','M2','M3'});
xlabel('时间 / s');ylabel('导弹编号（覆盖=高亮）');
title('分导弹覆盖序列（0/1）');
grid on;box on;
exportgraphics(gcf,fn,'Resolution',150);close;
end
%子函数：时间并集序列
function plot_union_mask(union_mask,tgrid,fn)
figure('Color','w');
stairs(tgrid,union_mask,'LineWidth',1.5);
xlabel('时间 / s');ylabel('是否被至少一枚导弹遮蔽（并集）');
title(sprintf('时间并集覆盖（总时长=%.2fs）',sum(union_mask)*mean(diff(tgrid))));
ylim([-0.1,1.1]);grid on;box on;
exportgraphics(gcf,fn,'Resolution',150);close;
end
%子函数：边际收益曲线
function plot_marginal_curve(logSel,fn)
mg=[logSel.gain];
figure('Color','w');
plot(1:numel(mg),mg,'-o','LineWidth',1.5);
xlabel('第 K发');ylabel('边际收益（加权秒）');
title('边际收益曲线（用于"肘部"判断）');grid on;box on;
exportgraphics(gcf,fn,'Resolution',150);close;
end
%子函数：XY 平面几何示意
function plot_plan_xy(picked,candPools,FY,M0,uM,T,fn)
figure('Color','w');hold on;axis equal;
%FY起点
plot(FY(:,1),FY(:,2),'ks','MarkerFaceColor','y','DisplayName','UAV 起点');
text(FY(:,1)+50,FY(:,2)+50,compose('FY%d',1:5));
%目标圆柱在 XY 的投影圆
th=linspace(0,2*pi,200);rT=7;
plot(T(1)+rT*cos(th),T(2)+rT*sin(th),'k--','DisplayName','目标圆柱投影');
%导弹参考轨迹（前 0~50 s）
for m=1:3
    tt=linspace(0,50,200);
    M=M0(m,:)+tt(:)*300.*uM(m,:);
    plot(M(:,1),M(:,2),'-','LineWidth',1.2,'DisplayName',sprintf('M%d 轨迹',m));
end
%画选中弹的投放/起爆点
cols=lines(3);
for q=1:numel(picked)
    m=picked(q).m;k=picked(q).k;R=candPools{m}(k);
    plot(R.P_rel(1),R.P_rel(2),'o','Color',cols(m,:),'MarkerFaceColor',cols(m,:)*0.4,'DisplayName','投放点');
    plot(R.C_e(1),R.C_e(2),'^','Color',cols(m,:),'MarkerFaceColor',cols(m,:),'DisplayName','起爆点');
    plot([R.P_rel(1),R.C_e(1)],[R.P_rel(2),R.C_e(2)],':','Color',cols(m,:));
end
legend('Location','bestoutside');xlabel('X / m');ylabel('Y / m');
title('XY 平面：UAV 起点、导弹轨迹、投放与起爆点');
grid on;box on;
exportgraphics(gcf,fn,'Resolution',150);close;
end
%子函数：每一发覆盖时间段（甘特图）
function plot_gantt_by_shot(picked,candPools,fn)
figure('Color','w');hold on;
yt=1:numel(picked);
for q=1:numel(picked)
    m=picked(q).m;k=picked(q).k;R=candPools{m}(k);
    for iv=1:size(R.ivals,1)
        x=[R.ivals(iv,1),R.ivals(iv,2)];
        plot(x,[yt(q) yt(q)],'LineWidth',4);
    end
end
xlabel('时间 / s');ylabel('选中弹序号');
title('每一发的覆盖时间段（甘特图）');grid on;box on;
exportgraphics(gcf,fn,'Resolution',150);close;
end
%子函数：K灵敏度曲线（中文图名）
function plot_sensitivity(Ks,Sm,Su,fn)
figure('Color','w');
subplot(2,1,1);
plot(Ks,Sm','-o','LineWidth',1.5);
xlabel('选择弹数 K');ylabel('分导弹总时长 / s');
legend({'M1','M2','M3'},'Location','best');grid on;box on;
title('灵敏度：分导弹覆盖总时长 随 K变化');
subplot(2,1,2);
plot(Ks,Su,'-o','LineWidth',1.5);
xlabel('选择弹数 K');ylabel('时间并集总时长 / s');grid on;box on;
title('灵敏度：时间并集总时长 随 K变化');
set(gcf,'Position',[100,100,720,680]);
exportgraphics(gcf,fn,'Resolution',150);close;
end
%子函数：参数灵敏度图（中文图名）
function plot_param_sens_chs(factors,Sm,Su,labelTitle,fn)
figure('Color','w');
subplot(2,1,1);
plot(100*(factors-1),Sm','-o','LineWidth',1.5);
xlabel([labelTitle,' 变化 (%)']);ylabel('分导弹总时长 / s');
legend({'M1','M2','M3'},'Location','best');grid on;box on;
title(['灵敏度检验：',labelTitle]);
subplot(2,1,2);
plot(100*(factors-1),Su,'-o','LineWidth',1.5);
xlabel([labelTitle,' 变化 (%)']);ylabel('时间并集总时长 / s');
grid on;box on;
set(gcf,'Position',[100,100,720,680]);
exportgraphics(gcf,fn,'Resolution',150);close;
end
%子函数：简单肘部（与原风格一致）
function [Kstar,info]=pick_K_by_elbow(Ks,Su)
%简单肘部：看一阶差分的最大降幅点
d=diff(Su);[~,i]=min(d);
if isempty(i),Kstar=Ks(1);info=struct('y1',NaN,'y2',NaN,'deltaSlope',NaN);return;end
Kstar=Ks(max(1,i));
info.y1=Su(max(1,i));
info.y2=Su(min(numel(Su),i+1));
info.deltaSlope=d(max(1,i))- d(min(numel(d),i+1));
end
%子函数：抽象候选生成（用于灵敏度检验重复生成）
function candPools=make_candPools(T,rT,hT,M0,uM,vM,FY,g,v_sink,t_cloud,Tmax,dt_eval,Tq,slist,vgrid,keepPerM)
Mpos=@(m,t) M0(m,:)+vM*t.*uM(m,:);
candPools=cell(3,1);
for m=1:3
    buf=struct('m',{},'fy',{},'theta',{},'v',{},'t_rel',{},'fuse',{},'t_det',{},'P_rel',{},'C_e',{},'dur',{},'ivals',{});
    for Tref=Tq
        B=Mpos(m,Tref); A=cyl_touch_point(T,rT,hT,B); vseg=B-A;
        for s=slist
            Q=A+s*vseg; Qxy=Q(1:2); Qz=Q(3);
            for fyIdx=1:5
                F0=FY(fyIdx,:); dxy=Qxy- F0(1:2); Lxy=norm(dxy);
                if Lxy<1e-6,continue;end
                dir=dxy/Lxy; theta=atan2d(dir(2),dir(1));
                for v=vgrid
                    t_det=Lxy/v; if t_det<=0 || t_det>Tmax,continue;end
                    dz=F0(3)- Qz; if dz<=0,continue;end
                    fuse=sqrt(2*dz/g);
                    t_rel=t_det- fuse; if t_rel<0,continue;end
                    P_rel=[F0(1:2)+v*t_rel*dir,F0(3)];
                    C_e=[F0(1:2)+v*t_det*dir,F0(3)-0.5*g*fuse^2];
                    [dur,ivals]=eval_one_missile(M0(m,:),uM(m,:),vM,T,C_e,t_det,10.0,v_sink,t_cloud,dt_eval,Tmax);
                    if dur>0.02
                        rec=struct('m',m,'fy',fyIdx,'theta',theta,'v',v,'t_rel',t_rel,'fuse',fuse,'t_det',t_det,...
                                   'P_rel',P_rel,'C_e',C_e,'dur',dur,'ivals',ivals);
                        buf(end+1)=rec;
                    end
                end
            end
        end
    end
    if ~isempty(buf)
        key=arrayfun(@(r) sprintf('%d_%.1f_%d_%.2f',r.fy,r.theta,round(r.v),r.t_det),buf,'uni',0);
        [~,ia]=unique(key);buf=buf(ia);
        [~,ord]=sort([buf.dur],'descend');buf=buf(ord);
        buf=buf(1:min(keepPerM,numel(buf)));
    end
    candPools{m}=buf;
end
end
function [dur,ivals]=eval_one_missile(M0,uM,vM,T,Ce,t_det,R,v_sink,tCloud,dt,Tmax)
t1=t_det;t2=min(t_det+tCloud,Tmax);
if t2<=t1,dur=0;ivals=[];return;end
ts=t1:dt:t2;covered=false(size(ts));
for i=1:numel(ts)
    t=ts(i);
    B=M0+vM*t*uM;A=cyl_touch_point(T,7,10,B);
    C=[Ce(1),Ce(2),Ce(3)-v_sink*(t-t_det)];
    [d,~]=point_to_segment(C,A,B);
    covered(i)=(d<=R);
end
ivals=[];in=false;s=NaN;
for i=1:numel(ts)
    if covered(i)&&~in,in=true;s=ts(i);end
    if (~covered(i)&&in),in=false;ivals(end+1,:)=[s,ts(i-1)];end
end
if in,ivals(end+1,:)=[s,ts(end)];end
if isempty(ivals),dur=0;else,dur=sum(diff(ivals,1,2));end
end
%基本几何工具
function A=cyl_touch_point(T,rT,hT,B)
z=min(max(B(3),0),hT);
vxy=[B(1)-T(1),B(2)-T(2)];n=norm(vxy);
if n<1e-9,uxy=[1,0];else,uxy=vxy/n;end
A=[T(1)+rT*uxy(1),T(2)+rT*uxy(2),z];
end
function [d,tau]=point_to_segment(P,A,B)
AB=B-A;AP=P-A;L2=dot(AB,AB);
if L2<1e-12,tau=0;Q=A;else
    tau=dot(AP,AB)/L2;tau=max(0,min(1,tau));Q=A+tau*AB;
end
d=norm(P-Q);
end
function u=unit(V)
if size(V,2)~=3,V=reshape(V,1,3);end
n=vecnorm(V,2,2);u=V./max(n,1e-12);
end
function id=parseFY(x)
if isstring(x),x=char(x);end
if ~ischar(x) || isempty(x),id=NaN;return;end
s=strtrim(upper(x));
if numel(s)>=2 && s(1)=='F'&& s(2)=='Y'
    k=str2double(s(3:end));
    if ~isnan(k) && k>=1 && k<=5,id=k;return;end
end
id=NaN;
end