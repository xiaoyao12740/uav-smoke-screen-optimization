function mainq3()
clear;clc;close all;
%主函数：依次运行三个模型，并将最优解（圆柱面模型）的结果填入result1.xlsx
%将运行过程中绘制的图片都保存为png
disp('开始运行外接球模型（q3_1）...');
q3_1();
disp('外接球模型运行完成。');
disp('开始运行球心到导弹真目标质心连线模型（q3_2）...');
q3_2();
disp('点到线段模型运行完成。');
disp('开始运行圆柱面模型（q3_3）...');
q3_3();
disp('圆柱面模型运行完成。');
disp('开始将圆柱面模型结果填入result1.xlsx...');
%读取圆柱面模型的结果
data=readmatrix('result1_q3_3.xlsx','Sheet','Sheet1','Range','A2:J4');
%分离数据：前两列（A-B列）和后七列（D-J列）
direction_speed_data=data(:,1:2);%无人机运动方向和速度
other_data=data(:,4:10);%投放点坐标、起爆点坐标和有效干扰时长
%读取result1.xlsx整个表格
[~,~,raw]=xlsread('result1.xlsx','Sheet1');
%将圆柱面模型的结果填入A2:B4和D2:J4
for i=1:3%行索引
    %A列和B列 (无人机运动方向和速度)
    raw{i+1,1}=direction_speed_data(i,1);%无人机运动方向
    raw{i+1,2}=direction_speed_data(i,2);%无人机运动速度
    %D列到J列 (投放点坐标、起爆点坐标和有效干扰时长)
    for j=4:10%列索引
        raw{i+1,j}=other_data(i,j-3);%j-3是因为other_data从第1列开始对应Excel的D列
    end
end
%保存到result1.xlsx
try
    %写入数据
    writecell(raw,'result1.xlsx','Sheet','Sheet1');
    disp('结果已成功填入result1.xlsx。');
catch
    %如果writecell不可用，使用xlswrite
    xlswrite('result1.xlsx',raw,'Sheet1');
    disp('结果已成功填入result1.xlsx。');
end
end