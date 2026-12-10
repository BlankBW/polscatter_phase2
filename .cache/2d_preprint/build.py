from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

# 注册支持中文的系统字体，供三页 A4 记录单使用。
for name, filename in [('reg', 'Deng.ttf'), ('bold', 'Dengb.ttf')]:
    pdfmetrics.registerFont(TTFont(name, 'C:/Windows/Fonts/' + filename))
out = Path('output/pdf/phase2d_bench_record.pdf')
out.parent.mkdir(parents=True, exist_ok=True)
c = canvas.Canvas(str(out), pagesize=A4)
c.setTitle('阶段 2D｜无膜光路现场记录单')
W,H = A4
L,R = 37, W-37
wide = R-L
ink, teal, faint, line = '#152F3A','#195967','#ECF2F2','#A5B5B9'

# 按距页顶的坐标排字，换算到 PDF 的左下角坐标系；可检查文字是否超出栏宽。
def txt(x,t,value,size=10,face='reg',color=ink,maxw=None):
    if maxw is not None:
        assert pdfmetrics.stringWidth(value,face,size) <= maxw, value
    c.setFillColor(HexColor(color)); c.setFont(face,size); c.drawString(x,H-t,value)
# 绘制表格线或留给手写的横线。
def rule(x,y,x2,y2,colour=line):
    c.setStrokeColor(HexColor(colour)); c.setLineWidth(.55); c.line(x,H-y,x2,H-y2)
# 为每页布置统一页眉、标题、页脚和页码。
def page(n,title,sub):
    txt(L,39,'海洋悬浮颗粒分类研究   /   阶段 2D',10,'bold',teal)
    txt(L,79,title,24,'bold')
    txt(L,105,sub,10,maxw=wide)
    rule(L,119,R,119,teal)
    rule(L,798,R,798); txt(L,815,'无膜光路  /  现场记录单',9,color=teal)
    txt(R-23,815,f'{n} / 3',9,color=teal)
# 绘制表单中的分段标题。
def heading(top,label):
    txt(L,top,label,14,'bold',teal)
# 把一行分成等宽的手写字段，分别画标签与填写线。
def entries(top,labels):
    cols=len(labels); col=wide/cols
    for i,label in enumerate(labels):
        x=L+i*col
        txt(x,top,label,9,color=teal,maxw=col-10)
        rule(x,top+23,x+col-(10 if i<cols-1 else 0),top+23)
# 按指定列宽绘制表头和网格。单元格可预填组名，其余留给现场填写。
def table(top,widths,heads,rows,rowh=34):
    assert abs(sum(widths)-wide)<.01
    hh=24
    c.setFillColor(HexColor(faint)); c.rect(L,H-top-hh,wide,hh,fill=1,stroke=0)
    bottom=top+hh+len(rows)*rowh
    x=L
    for j,(h,w) in enumerate(zip(heads,widths)):
        txt(x+5,top+16,h,9,'bold',maxw=w-9)
        rule(x,top,x,bottom)
        for k,row in enumerate(rows):
            txt(x+5,top+hh+k*rowh+rowh/2+3,row[j],9,maxw=w-9)
        x+=w
    rule(R,top,R,bottom)
    for y in [top,top+hh]+[top+hh+(i+1)*rowh for i in range(len(rows))]:
        rule(L,y,R,y)
# 逐行排版现场提示，并检查行宽。
def note(top,lines):
    for i,l in enumerate(lines): txt(L,top+i*16,l,10,maxw=wide)

# 第一页面向整套光路，记录激光、相机及几何配置。
page(1,'光路与仪器登记','每套光路填一页。重新对光或更改接收几何时，另建配置编号，保留前一批的原始记录。')
entries(144,['光路配置编号','建批日期 / 时间','操作者'])
entries(198,['前一配置编号及调整内容','光路照片 / 示意图 / 批次路径'])
heading(262,'激光盘点')
table(277,[85,94,92,128,wide-399],['标称波长 / nm','型号或序列号','本轮是否启用','实测中心波长 / nm','标定日期或依据'],[['450（候选）','','','',''],['525（候选）','','','',''],['680（候选）','','','',''],['其他','','','','']],31)
heading(461,'相机与接收几何')
entries(489,['相机型号 / 序列号','相机朝向 / 像素格式','曝光 / µs、增益 / dB'])
entries(542,['接收光学件及间距 / mm','样品位置至接收端距离 / mm'])
entries(595,['分析 ROI（x, y, w, h）','触顶检查 ROI（x, y, w, h）'])
entries(648,['四相位映射及依据','观察方向及转角正负号','光斑位置 / 试拍文件'])
entries(701,['每波长响应标定状态 / 采用的配置文件','工作条件 / 功率记录位置'])
note(771,['实测中心波长留给仪器读数。尚无读数时，可在标定依据栏注明“待测”。'])
c.showPage()
# 第二页记录 525 nm 三角度及其质控数据。
page(2,'525 nm 无膜角度复测','每次独立复测填一页。依次采同设置暗场、首次零位、独立角度、回零，保留全部原始 TIFF。')
entries(144,['光路配置编号 / 批次','日期 / 操作者','旋转正方向（+1 或 -1）'])
entries(195,['相机配置文件 / 原始目录','曝光 / µs、增益 / dB','试拍文件 / 档位'])
heading(261,'采集顺序')
table(275,[116,86,65,78,wide-345],['组名','条件','起始时间','实存帧数','文件范围 / 功率读数及单位'],[['dark','遮光','','',''],['A000_01','首次 0°','','',''],['A022p5_01','独立 22.5°','','',''],['A000_02','回零 0°','','','']],34)
note(463,['每组至少 20 帧。用首次零位作参考，以进入独立角度组前确认的旋向计算相对角误差。'])
heading(505,'分析后回填')
table(520,[116,81,93,87,wide-377],['组名','外 ROI 触顶数','AoLP / °','相对角误差 / °','DoLP（0 至 1 标度）'],[['dark','','—','—','—'],['A000_01','','','参考零位',''],['A022p5_01','','','',''],['A000_02','','','','']],29)
entries(694,['回零 S0 变化 / %','回零 DoLP 差（末减初）','质控结论 / 重测批号'])
note(752,['核对暗场与三组亮场外 ROI 零触顶，独立 22.5° 与回零的相对角误差均在 ±3° 内。',
          '记录复测偏差及结果目录，原批次保留。'])
c.showPage()
# 第三页用于每个日期和波长的匹配空白记录。
page(3,'匹配空白与跨日波动','每个日期、每条实际启用激光各填一页。同一光路、介质和采集设置的记录归入同一份跨日清单。')
entries(144,['光路配置编号 / settings_id','实际日期 / 操作者','波长 / nm（注明标称或实测）'])
entries(195,['比色皿编号 / 光程 / 朝向','空白介质 / 批号或配制记录'])
entries(247,['样品位空白编号 / 原始路径','曝光 / µs、增益 / dB','温度 / 其他条件'])
heading(309,'当日帧组')
table(323,[110,117,67,76,wide-370],['目录名','采集内容','起始时间','实存帧数','首末文件 / 异常记录'],[['dark','同设置暗场','','',''],['blank_before','前空白','','',''],['sample','样品位独立空白','','',''],['blank_after','后空白','','','']],34)
note(509,['四组分开采集。样品位使用相同介质，每次保存独立帧，清单中填 label=blank。'])
entries(546,['当日 qc / 触顶计数','前后空白强度相对变化','前后空白 Δq / Δu'])
heading(612,'同配置跨日汇总')
note(634,['集齐至少两个有效日期后，按波长从 blank_variation.csv 抄录；一天内的多帧属于重复观测。'])
entries(666,['有效日期 / 天数','Tapp_sd（强度相对标准差）','q_sd / u_sd'])
entries(722,['汇总结果目录','偏差、排除原因或补采批号'])
c.showPage()
c.save()
