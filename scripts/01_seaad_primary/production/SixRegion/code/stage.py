from data import *
from make import render,page,ht,picture,tabmd
from html import escape
def report(name,content):
 md=[];h=[]
 for x in content:
  if isinstance(x,str):
   if x.startswith('figures/'):
    md.append('!['+x+']('+x+'.png)');h.append(picture(x));continue
   p=render(x);md.append(p)
   k='h1' if x.startswith('# ') else 'h2' if x.startswith('## ') else 'p'
   h.append('<'+k+'>'+escape(p.lstrip('# '))+'</'+k+'>')
  else:h.append(ht(x));md.append(tabmd(x))
 page(name,''.join(h),md[0][2:]);P(name+'.md').write_text('\n\n'.join(md)+'\n')
def axis(k):return {'CPS_Global_pTau':'pTau','CPS_Global_ABeta':'Aβ','both':'合并'}[k]
def stat_tbl(scope):
 return [['类群','轴','有效 / 总数','衰减','放大','反号','SE 中位','Q1–Q3','P90','越过原界线']]+[[r.cell,axis(r.axis),n(r.valid)+' / '+n(r.total),n(r.atten),n(r.amp),n(r.flip),fmt(r.se50),fmt(r.se25)+'–'+fmt(r.se75),fmt(r.se90),n(r.lost)] for r in summ[summ.scope==scope].itertuples() if r.axis!='both' or r.cell=='all']
def range_tbl():
 t=[['最低支持或计数分组','有效数','SE 中位','P90','只换 SE 后越界','实际越界']]
 for label,k in zip(['最低人数 32','最低人数 34','所有行非零','最稀疏区 >0–10% 零','>10–25% 零','>25–50% 零','>50% 零','最少阳性 <10','10–19','20–29','≥30','中位 UMI ≤10','>10–50','>50–200','>200'],['32','34','zero_none','zero_0_10','zero_10_25','zero_25_50','zero_gt50','lt10','10_19','20_29','ge30','le10','10_50','50_200','gt200']):
  b=bo.loc[k];t.append([label,n(b.valid),fmt(b.se50),fmt(b.se90),n(b.precision_loss)+' ('+pct(b.precision_loss_rate)+')',n(b.lost)])
 return t
fails=rd('failures')
x=['# SEA-AD 六脑区等权交互估计与精度边界','Paper 01 · Stage 1　｜　独立数值校验通过　｜　历史基线与单删模型未重拟合',
'严格 LODO 通过 @strict 项，其中 @selvalid 项可估。将所有可用行的共同斜率改为六区等权平均，@selatten 项衰减，@selamp 项放大，@selflip 项反号。原 @events 项没有一项在这个新对照中衰减。两种比较改变的对象不同，不能宣称原事件已被修复。','## 对照与分母',
'在 @panel 个匹配基因中沿用 @tests 项主检验的筛选结果。使用冻结的 M1 发现、原始 UMI、全库偏置项及供体设计，只拟合区域与病理交互。每项以 AnG 为参照，使用区域斜率的完整协方差矩阵。令 w 为等权向量，平均对数斜率为 wᵀb，SE 为 √(wᵀVw)。置信区间和双侧 Wald P 仅描述候选面板，不构成新一轮发现。','P0 的三区均值有两个版本。core 用所有可用的核心区行，complete 仅用三区完整供体。eq3within 在六区交互模型中只改变权重，不重拟合。P0 未计算非严格通过者的独立三区交互，保留这些空值。逐项表 comparisons.tsv 的 status 为零表示通过，失效拟合未作零值填补。','## 严格通过者分层',stat_tbl('strict'),'## 全部 M1 命中分层',stat_tbl('all'),
'衰减和放大按绝对比值 <@threshold 与 >@upperratio 定义。放大为幅度判据，未检验两个相关估计的差异显著性。越界表示新 P 大于冻结原始界线 @cut。模型适用率和比率分母分别为总数及可估数。分层比例和标准误分位数见 summary.tsv。',
'## 估计对象与交集',
[['既有标准','原事件','可估','六区衰减','六区放大','同次拟合改权重衰减','独立三区相对六区衰减']]+[[label,n(g.n),n(g.valid),n(g.atten),n(g.amp),n(g.reweight),n(g.core_att)] for g,label in zip(pick(ov,cell='all',axis='both').itertuples(),['M3/M1 或 M4/M1','M3/M2 或 M4/M1','三区完整 / 可用'])],
'只改变同一次拟合中的目标区域权重，@selreweight/@selvalid 项衰减，其中原 @events 项占 @oeventreweight 项。独立三区可用行均值相对六区均值则有 @selcore_att 项。上述比较不能相减归因。单项结果和区域协方差见 comparisons.tsv、slopes.tsv 与 regional_cov.tsv。','figures/Fig4',
'## 哪些观测条件使估计变得不精确',
'全命中可估 @allvalid/@hits。下表将 M1 系数固定，仅以六区 SE 重新判断能否达到原始临界值，并列出同时改变效应与 SE 的实际越界数。各组来自同一批关联，横向组别相互重叠。',range_tbl(),
'样本最少的区域为 LEC。最少 @smallNn 个可估关联构成的低人数设计对应 Opc，人数和细胞类不可分离。AnG、HIP、LEC 对方差贡献按各区域协方差行和除以全矩阵元素和计算。非零供体数用于诊断信息稀疏，零计数仍是有效观测。支持度明细见 support.tsv 和 boundary.tsv。'.replace('最少 @smallNn 个','由 @smallNn 个'),
'figures/FigS3',
'## 适用准则',
'先定科学问题。若目标是六个指定区域的平均对数斜率，要求六区均有观测、设计满秩、供体 ≥@minDon、重复取材供体 ≥@minRep、每区供体 ≥@minReg，并核查病理范围、非零供体、梯度和正定信息矩阵。明确六区均值可以掩盖反向局部效应，故同时给出局部区间。',
'判断精度时，设允许识别的最小效应为 δ，原始临界值对应 z，若 SE > δ / z，则该大小的点估计不能通过界线。这里用 |βM1| 作为诊断用 δ。实际规划应事先定义 δ 和允许的区间宽度。中位计数 ≤@lowcount UMI 或任一区零比例 >@sevzero 时优先复核区间和单区影响。它们是事后警示分组，不能自动剔除。',
'仅在研究问题独立允许时，将目标限定为 DFC、MEC、MTG，并用可用行的三区等权估计。单独报告三区完整供体敏感性。若问题必须覆盖六区且支持不足，则报告不可估或宽区间，禁止按显著性改目标。','## 失败定位与独立复核',
[['基因','类群','轴','中位 UMI','最低阳性数','主状态','独立 R']]+[[q.gene,q.cell,axis(q.axis),fmt(q.median_umi,1),n(q.min_nonzero),'参数越界',q.Rstatus] for q in fails.itertuples()],
'主求解器对 @allfailed 项未通过，均为 pTau，均无区域零计数。R 判定 @sing 项为随机截距奇异，另一个 AKR1B1 的 R 解随机截距 SD 约 @sg，保留为边界分歧。严格组未通过的是 GRM3。没有证据可把这批失败归因于低计数。',
'独立 R 工具包 BFGS 冷启动覆盖全部细胞类、双轴和边界项。抽查 @rnum 项，双方可估 @rvalid 项，平均斜率与 SE 最大绝对偏差分别为 @bdev 和 @sdev，均小于 @tol。逐次结果、R 环境和检查见 results/R_check.tsv、logs/R_check.txt、logs/stage1.txt。',
'## 说明性案例','依次取严格组幅度比最小者、放大项中原交互名义 P 最小者、SE 比最大者。三例均为事后选择，区间未作选择校正。']
for i,t in cases.groupby('idx',sort=False):
 h=ad.iloc[i];x.extend(['## '+h.gene+' · '+h.cell+' · '+axis(h.axis),[['估计','斜率','SE','下限','上限']]+[[u.model,*[fmt(b,4) for b in (u.beta,u.se,u.low,u.high)]] for u in t.itertuples()]])
x.extend(['figures/FigS4','上述精度诊断使用已筛选的真实关联，无法测得真实区间覆盖率。已知真值下的覆盖与检出性能见手稿模拟部分。'])
report('Stage1_6region_empirical',x)

