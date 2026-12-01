http: //hkxb. buaa. edu. cn hkxb@buaa. edu. cn 

引用格式：张国渊，黎旭康，赵伟刚，等．低温高速动静结合型机械密封两相流仿真与实验[J]. 航空学报，2023，44(23)：628229. ZHANG G Y. LI X K. ZHAO W G. et al. Theoretical and experimental on two-phase flow mechanism oflow-temperature high-speed hydrodynamic mechanical seal[J]. Acta Aeronautica et Astronautica Sinica, 2023, 44(23): 628229(in Chinese). doi:10.7527/S1000-6893.2022,28229

# 低温高速动静结合型机械密封两相流仿真与实验

张国渊<sup>1，*</sup>，黎旭康<sup>1</sup>，赵伟刚<sup>2</sup>，赵洋洋<sup>1</sup>，王俊倩<sup>1</sup>

1．西安电子科技大学 机电工程学院，西安 7100712．西安航天动力研究所，西安 710100

摘 要：液体火箭发动机高速涡轮泵轴端动静结合型机械密封端面液膜受低温、高速、高压等极端工况影响极易产生气液两相流现象；诱发两相流的机制及相变对密封的影响规律尚不明确，亟需发展相关的仿真模型并开展实验验证工作。以某高速涡轮泵用动静结合型螺旋槽机械密封为研究对象，基于Laminar层流及Mixture多相流模型，开展了低温、高速等极端工况下密封间隙内流体的空化相变特性研究；以泄漏量、开启力与内部气相体积占比等性能参数为表征指标，分析了该类密封在液氮介质环境工况参数对两相流动特性和相态转变的影响规律。结果表明随着密封间隙增加将导致两相流在有限约束范围内的体积增大，较弱的动压效应导致内部压力产生较小变化进而使得空化相变能力减小；气相体积占比随着液膜温度的增加而增大，随着密封介质压力的增加而减小。开展了低温实验研究，并验证了仿真模型的正确性，理论与实验结果将有助于深入理解低温高速动静结合型机械密封两相流机理，对可重复高速涡轮泵的运行可靠性和稳定性提升具有重要的实践价值。

关键词：动静结合型机械密封；两相流；空化相变；密封性能；低温实验

中图分类号：V434<sup>+</sup>. 21；TH117

文献标识码：A

面向深空探测的可重复低温液体火箭发动机关键部件高速涡轮泵，其轴端动静结合型机械密封作为一类核心基础组件是保证其稳定和可靠运行的关键，也是世界各航天大国先进运载器研发的核心技术之一<sup>［1-3］</sup>。处在低温、高速、瞬态启停等典型极端工况下的动静结合型机械密封在运行过程中极易出现两相流现象<sup>［4］</sup>，其来源于高速流体剪切效应和介质在有限空间的搅拌效应等。一旦出现两相流状况，其对密封组件和整机系统都会产生显著的不利影响，主要表现在引起密封动静环间隙及轴向振动的低频振荡<sup>［4］</sup>，进而导致静态开启力和泄漏量突变；同时气相的不文章编号：1000-6893（2023）23-628229-13

可压缩性及其形成的较低刚度特性，可能成为密封-高速涡轮泵转子系统的失稳因素。以高压补燃液氧发动机的高速涡轮泵为例，两相流现象将极大地降低泵效率及密封部件的使用寿命与服役性能，甚至导致整机系统的功能失效。

国外对低温流体密封的研究，以美国国家航空航天局（NASA）开展的 SSME（航天飞机主发动机）和日本LE-5液体火箭发动机用轴端机械密封为主，已形成了数项技术报告，进行相关研究的代表人员为 Palerm、Andrés 等<sup>［2，5］</sup>。这些技术报告已经成为了世界范围内进行相关方面研究的工作基础，目前仍有美国德克萨斯农机学院为核心的单位开展相关研究，但近年来这方面新的液气相变及润滑模型和新的实验技术鲜有公开资料，并且与部件级的试验测试结果也未见报道。

面向低温介质下两相流的研究之所以在国外开展较早，与其快速发展的航天技术需求高度切合，具体为20世纪90年代前后以NASA、德克萨斯农机学院为代表的科研机构在这方面做了较多的研究工作，如Hughes等<sup>［6］</sup>针对航天飞机主发动机用液氧介质的高压氧化剂涡轮泵密封的性能进行了分析；Andrés团队针对液氮模拟介质开展了两相临界点附近或者低温冷却区域的流体密封理论和试验研究<sup>［7］</sup>。这些研究的基本理论是基于先前针对石化炼油设备中密封端面液膜汽化现象而构建的气液介质混合二维两相模型，并对相变引起的密封动态系数进行了求解。但结合其适用对象和工况，已有的这些密封相关的研究主要瞄准环状密封或者浮环密封对象而展开；对于单级或多级机械密封，特别是高速增强动压效应下的动静结合型机械密封的液气相变尚未有深入研究报道，这与涡轮泵及航天整机复杂的系统结构高度相关，对此问题的研究亟需结合部件及系统自身实际出发。

国内在低温工况的两相流方面开展了一些理论和试验研究，在前期的国家自然科学基金支持下，分别开展了系列的低黏度介质水和低黏度低温液氮介质下的试验，对试验中出现的两相流现象进行了详细的说明和总结<sup>［4，8］</sup>；结合试验结果，发展了均匀混合介质下的气液润滑模型和模型下的动态系数进行了求解<sup>［9］</sup>。然而混合介质模型主要针对完全流体润滑的非接触机械密封而提出，并不能真正反映低温介质在起动阶段混合摩擦状态下由于接触摩擦和液膜黏性剪切所引起的相变问题，也尚未回答高速稳定阶段相变动态变化中对密封振动的非稳态效应问题。

为此，本文采用有限元分析方法，附加考虑多种附加影响（可能诱发沸腾或闪蒸相变）耦合，以某涡轮泵轴端动静结合型机械密封为对象，开展相关的理论和实验研究，该研究方法也是目前国内外在两相流机理研究方面所采取的先进性方法，其结果具有一定的可靠性。比如，陈汇龙等<sup>［10］</sup>建立了考虑空化热效应的计算流体动力学模型，并与常用的仅考虑端面液膜粘温效应的模型进行对比，分析了空化热效应对密封性能的影响。丁雪兴等<sup>［11］</sup>基于两相流 Mixture模型，研究了气液两相介质柱面螺旋槽流体动压密封稳态性能。曹恒超等<sup>［12］</sup>基于质量守恒定律，利用赫兹方程推导质量源项并建立非接触式液膜密封相变模型。郝木明等<sup>［13］</sup>建立螺旋槽液膜密封端面三 维 模 型 ，在 引 入 质 量 守 恒 JFO（Jakobsson-Floberg-Olsson）空化边界条件下利用商用软件平台对其流场进行数值模拟；同时李振涛等<sup>［14］</sup>基于自主设计的可视化试验装置及液膜温度和液膜厚度测量方法，对下游泵送螺旋槽密封空化特征及性能参数进行试验研究。Brunetière<sup>［15］</sup>基于气液两相流理论建立了一个可求解气体、液体和空化流动的修正Reynolds方程，并指出槽深的增加会导致流体流动状态从层流向湍流转变，流体惯性效应更加显著<sup>［16］</sup>。王衍等构建仿真模型得到了高速下的干气机械密封流场特性<sup>［17］</sup>，并对导流织构在高速干气密封中的应用进行了研究。Li等<sup>［18］</sup>发现液膜初始破裂位置和液膜重生位置的空化程度呈现出不同的变化趋势。

总结已有的这些对机械密封及其两相流机理的研究，一般均采用先进的计算平台，模拟仿真复杂工况下的不同密封的流场，特别是两相流特性，以此获得其产生的机理。基于此研究思路，本文拟基于商用软件平台发展针对具体动静结合型机械密封的仿真模型并通过构建实验系统完成对模型的验证，并讨论不同工况因素对密封间隙液膜的两相流形成影响规律，研究结果将为明晰其产生的机理和指导后续的工程设计具有重要的实践价值。

## 1　模型构建及实验系统

## 1. 1　两相流流体模型

当液膜密封发生空化现象时，密封间隙内流体发生相态转变导致流场分布发生变化，此时普通形式的质量守恒方程和动量守恒方程难以描述该流场流动规律。考虑 Laminar层流及气液Mixture多相流的空化质量守恒方程、动量守恒方程及气体输运方程表达式为<sup>［19</sup>

$$
\left\{ \begin{array}{l} \frac {\partial \rho_ {\mathrm{m}}}{\partial t} + \frac {\partial}{\partial x _ {i}} \left(\rho_ {\mathrm{m}} v _ {\mathrm{mi}}\right) = 0 \\ \frac {\partial}{\partial t} \left(\rho_ {\mathrm{m}} v _ {\mathrm{mi}}\right) + v _ {\mathrm{mi}} \frac {\partial \left(\rho_ {\mathrm{m}} v _ {\mathrm{mj}}\right)}{\partial x _ {j}} = - \frac {\partial p}{\partial x _ {i}} + \\ \mu_ {\mathrm{m}} \frac {\partial}{\partial x _ {j}} \left(\frac {\partial v _ {\mathrm{mj}}}{\partial x _ {i}} + \frac {\partial v _ {\mathrm{mi}}}{\partial x _ {j}}\right) \\ \frac {\partial}{\partial t} \left(\alpha \rho_ {\mathrm{v}}\right) + \frac {\partial}{\partial x _ {i}} \left(\alpha \rho_ {\mathrm{v}} v _ {\mathrm{v}}\right) = R _ {\mathrm{e}} - R _ {\mathrm{c}} \end{array} \right.\tag{1}
$$

式中 $: \rho _ { \mathrm { r } }$ 为混合物密度 $\mathbf { ; } { \mathcal { X } } _ { i }$ 和 $\boldsymbol { \mathcal { X } } _ { j }$ 为任一方向； $\mathcal { V } _ { \mathrm { m } i }$ 和$\mathcal { V } _ { \mathrm { m } j }$ 为任一方向i和j上的质量平均速度 $; \mu _ { \mathrm { m } }$ 为混合物动力黏度； $; \alpha$ 为空化率； $; \rho _ { \mathrm { v } }$ 为介质气相密度； $R _ { e }$ 和 $R _ { \mathrm { c } }$ 分别气泡产生和溃灭源项。

气液两相混合物密度为

$$
\rho_ {\mathrm{m}} = \alpha \rho_ {\mathrm{v}} + (1 - \alpha) \rho_ {1}\tag{2}
$$

式中 $: \rho _ { 1 }$ 为介质液相密度。

气液两相混合物动力黏度为

$$
\mu_ {\mathrm{m}} = \alpha \mu_ {\mathrm{v}} + (1 - \alpha) \mu_ {1}\tag{3}
$$

式中 $: \mu _ { \mathrm { v } \setminus \mu _ { 1 } }$ 分别为气相和液相动力黏度。

密封端面间液膜压力引起的开启力为

$$
F _ {\mathrm{o}} = \int_ {0} ^ {2 \pi} \int_ {R _ {\mathrm{i}}} ^ {R _ {0}} p r \mathrm{d} r \mathrm{d} \theta\tag{4}
$$

式中： $F _ { \mathrm { o } }$ 为开启力； $; \boldsymbol { \mathscr { P } }$ 为液膜端面压力 $; r$ 为极半径； $R _ { \mathrm { o } }$ 和R 分别为密封环外和内半径。

泄漏量包括参与润滑的流体和通过间隙的侧泄流体总量，前者是机械密封形成流体膜所需的参与润滑必需流量（泄漏量） $) Q _ { 1 }$ ，可表示为

$$
Q _ {1} = \int_ {R _ {\mathrm{i}}} ^ {R _ {\mathrm{o}}} \left(- \frac {h ^ {3}}{1 2 \mu r} \cdot \frac {\partial p}{\partial \theta} + \frac {r h}{2}\right) \mathrm{d} r\tag{5}
$$

式中： $: h$ 为液膜厚度 $; \mu$ 为流体动力黏度。

后者为在机械密封间隙内受内外压差而导致的流体侧泄泄漏量 $Q _ { 2 }$ ，可表示为

$$
Q _ {2} = \pi (R _ {\mathrm{i}} + R _ {\mathrm{o}}) \rho \int_ {0} ^ {h} v _ {\mathrm{r}} \mathrm{d} z\tag{6}
$$

式中： $: \rho$ 为流体介质密度； $\bullet \boldsymbol { v } _ { \mathrm { r } }$ 为任一半径 r处流体线速度。

综合式（5）与式（6），将密封总泄漏量定义为$Q { = } Q _ { 1 } { + } Q _ { 2 }$ 。

密封间隙内流体气液两相质量传递的质量源项是表征相变过程的关系，其可由分子动力学理论获得<sup>［12］</sup>：

$$
\psi = \frac {1 2 \sigma \phi \tilde {T}}{(2 \Delta \tilde {P} - \sigma \tilde {T}) d} \left[ \sqrt {\frac {M}{2 \pi R}} \frac {| P _ {\mathrm{sat}} (T _ {\mathrm{f}}) - P |}{\sqrt {T _ {\mathrm{f}}}} \right]\tag{7}
$$

式中： $: \psi$ 为质量源项，代表每立方米空间内每秒产生的气相物质质量；σ为修正系数； $: \phi$ 为混合物气相质量分数；d为相变界面处直径；M为分子质量；R为气体常数； $P _ { \mathrm { s a t } }$ 为饱和压力； $P$ 和 $\Delta \tilde { P }$ 分别<sub>为流体膜压力及其梯度平均值；</sub>T<sub>和</sub> T <sub>分别为液</sub>膜温度与平均值； $T _ { \mathrm { f } }$ 为相变界面附近液相温度。

气相体积占比定义为

$$
B = \frac {\psi}{m} \times 100 \%\tag{8}
$$

式中：B为气相体积占比；m为液膜每秒时间内包含的全部物质质量。

为获知流体对象的流动状态，利用文献［20提出的密封间隙流体雷诺数计算公式进行估算：

$$
R e = \frac {\rho \Omega R _ {\mathrm{e}} h _ {\min}}{\mu}\tag{9}
$$

式中： $R e$ 为雷诺数； $\varOmega$ 为转速； $R _ { \mathrm { e } }$ 为密封端面等效半径； $; h _ { \mathrm { m i n } }$ 为最小密封间隙。液氮在常压下状态下的物性参数和工况参数：密度为 $8 0 7 . 0 1 ~ \mathrm { k g / m ^ { 3 } }$ ；动力黏度为 $1 6 1 . 9 7 \times 1 0 ^ { - 6 } \ \mathrm { P a } { \cdot } \mathrm { s } ;$ ；最大转速 Ω为$2 0 \ 0 0 0 \ \mathrm { r \cdot m i n ^ { - 1 } }$ ；等效半径为0. 05 m；最小密封间隙为 $5 \mu \mathrm { m }$ ；故最大的雷诺数计算值约为2 608. 81，因此后续仿真模型可设置为层流模型。

## 1. 2　流固耦合模型

以某涡轮泵用动静结合型螺旋槽机械密封（内人字槽外螺旋槽结构）为研究对象，如图 1所示为机械密封动环结构图，其中，A-A为剖切放大示意图，红色区域为动环坝区，蓝色区域为螺旋槽槽区，黄色区域为人字槽槽区；表1给出了该机械密封主要的结构和工况参数。

选择周向对称性局部单槽机械密封单元为周期模型，如图 2所示。以此可对应地添加周期模型条件，其中黄色区域代表内径入口处，为压力入口边界条件；绿色区域代表外径处，为压力出口边界条件；红色区域代表与动环接触液膜部分，为旋转区域；其所对应的‘背面’为与静环接触的静止区域。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/5745b76b6c59e27f7df4618b55fdb231bc87dccdbff764a09c764b13ea62ff8f.jpg)



图 1　机械密封动环结构图



Fig. 1 Structural drawing of mechanical seal’s rotor



表1　主要结构和工况参数



Table 1 Main structure and work parameters


<table><tr><td>结构或工况参数</td><td>数值</td></tr><tr><td>密封环外径<eq>R_o</eq>/mm</td><td>55.5</td></tr><tr><td>密封环内径<eq>R_i</eq>/mm</td><td>45.5</td></tr><tr><td>密封坝外径<eq>R_{do}</eq>/mm</td><td>51</td></tr><tr><td>密封坝内径<eq>R_{di}</eq>/mm</td><td>49</td></tr><tr><td>人字槽中心半径<eq>R_{hg}</eq>/mm</td><td>47.4</td></tr><tr><td>槽数/个</td><td>30</td></tr><tr><td>槽深<eq>H_g</eq>/μm</td><td>5</td></tr><tr><td>液膜温度<eq>T</eq>/°C</td><td>液氮,<eq>-165\sim183</eq></td></tr><tr><td>进口压力<eq>P_{in}</eq>/MPa</td><td>0~1.5</td></tr><tr><td>转速<eq>\Omega/(r·min^{-1})</eq></td><td>0~20 000</td></tr></table>

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/69c35250f63e2c6043a63bbca4a1e16a43fdacd54cfcd08fc0270da9962dce2e.jpg)



图 2　单槽机械密封单元



Fig. 2 Single groove unit of mechanical seal


## 1. 3　模型假设及边界条件

流体相变机理研究有 2个类别，第 1类为温度变化直接引起流体相变（沸腾机制）；第 2类为压力变化对介质参数产生影响进而引起相变（闪蒸机制）。在构建模型过程引入不同饱和压力对应下流体（密封间隙内液膜）属性变化特征，以此探讨上述第 2类介质相变规律；同时也通过改变液膜温度讨论第1类介质相变特性。结合实际工况，在构建模型过程中提出如下假设：

）不考虑密封动静环端面粗糙度因素并且运行过程动静环之间不产生倾斜。

）考虑到密封微米级间隙和动静环毫米级结构的尺度差异以及沿动静环散热的均匀性，假设密封间隙液膜温度相等且介质的物性参数不

随温度变化。

3）相变产生的气相存在且不会对动静环的旋转产生影响。

4）密封间隙内液膜为Laminar层流流动。

基于上述假设，将完成整个模型的构建，并采用商用软件平台流体仿真求解器对密封流体液膜由于空化而引起的相变现象进行求解，具体的设置步骤和条件为

1）密封间隙液膜流态采用层流模型，采用压力基求解器，选择 SIMPLE 算法与相场耦合求解。

2）密封介质液相即主相为液氮，气相为氮气。

3）周期模型边界示意图如图3所示，边界Ⅰ和Ⅱ为周期性边界条件，1部分为外侧螺旋槽区域，2部分为内侧人字槽区域。

4）为保证网格划分的质量，采取在轴向方向上对液膜放大 100倍，并且在划分与边界设置过程中对网格进行周期性网格设置与边界设置，在计算过程中将模型在轴向进行压缩，进而将其恢复至微米级液膜，保证计算的准确性。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/0435d1fba8c5d8c7edd79de75c4df911919078c09e1475e4126d28113bfe871f.jpg)



图 3　周期模型边界示意图



Fig. 3 Schematic diagram of periodic model boundary


鉴于网格划分可能造成的计算结果误差，分析了网格数量对开启力的影响结果，计算条件为转速 $3 \ 0 0 0 \ \mathrm { r \cdot m i n ^ { - 1 } }$ 、进口压力1. 0 MPa、液膜温度$- 1 8 0 ~ \mathrm { ^ { \circ } C }$ ，结果如图 4所示。当网格数大于 35万（353 210）时，密封开启力受网格数量变化的影响较小；结合实际计算速度和效率，计算网格数确定约为 45 万（450 751）。

本文两相流机理的研究集中于密封介质为具有较低温度与较低粘度的液氮介质，其主要特征为此类低温介质呈现出了极易挥发和不稳定性，因此需要重点关注温度对介质饱和或者空化而产生相变的压力，图 5给出了文献提供的流体热力学和输运性质数据库中所得到的液氮不同饱和温度下对应的压力-温度特性曲线［21］，这将作为关键边界条件施加在仿真模型中。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/60be69e130fa8f286b663efdb43b9824f506f01267c04fff2e1e14711b557993.jpg)



图 4　网格数量对开启力的影响



Fig. 4 Effect of grid number on opening force


![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/dd947f571f4788174102f91ba76d8f302b4b6f71b121f960811f78372e9b3fe1.jpg)



图 5　液氮压力-温度特性曲线



Fig. 5 Liquid nitrogen pressure-temperature curve


## 1. 4　实验系统及数据采集

图6给出了构建的高速动静结合型机械密封低温实验系统<sup>［8］</sup>，该系统由涡轮吹风系统、柔性连接系统、支撑工艺轴承、被测密封系统和数据采集系统组成。涡轮吹风系统由涡轮吹风驱动装置、传动轴和轴承等组成；被测密封系统由被试密封单元、压力源、密封腔、缓冲罐等组成。

数据采集系统实现对被测参数的实时测量与数据保存，采用计算机实时快速采集，能准确捕捉测量值的变化，采样频率 。主要参数包括工况和性能参数；工况参数有介质进口及出口处的压力与温度、转速、开启力加载单元电流；性能参数包括实时的气相和液相流量（两相流测试装置获得）、端面液膜温度（静环背面距离端面1 mm处位置）、摩擦力矩等。低温实验获得了不同介质入口压力、不同开启力下的泄漏量值、液膜温度值以及端面摩擦力矩等。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/c59656f86d12a438c20d12bbb1af956d806e15eb267ca8d30ff061b8af3136b1.jpg)



图 6　低温实验系统



Fig. 6 Low temperature experiment system


实验用动静结合型机械密封动环及转子等金属材料为9Cr18，静环端面为石墨材料，通过焊接方式镶嵌在静环金属基座上。实验准备阶段，动静环单元均完成了低温预浸极冷处理，保证材料组织的稳定性；实验前完成了整个实验系统的预冷处理，当预冷系统能够维持进口温度稳定在设定温度值超过2 h，开始运转试验，完成相关的性能测试。本文将在后续分析中对比理论计算与实验测量的泄漏量、开启力以及液膜温升等结果。

## 2　结果与讨论

## 2. 1　算例与模型验证

算例1 采用上述研究方法对文献［22］中的算例进行计算。对象为双列螺旋槽液膜密封，对比结果如图 7 所示，其中图 7（a）为液膜温度134 ℃时饱和压力对应的液膜内部压力分布对比结果，图 7（b）为液膜温度分别为 134 ℃和 144 ℃时液膜空化相变区域对比结果。本文模型与文献算例所对应的最大压力出现位置相同，数值相对误差不超过5%，空化区域分布基本相同，表明所构建的模型和方法是正确的。

算例2 与文献［23］所提供的算例进行对比


(a)液膜内部压力


![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/7e0487dea5a3a7120c19423f08ed087c2c03dee6d54f49eac71a323c99b5ff94.jpg)



(a)液膜内部压力


![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/e74ad016d45b858a053d653850cdeb2ea8705d958b8c5af5ead9f8e7949a40c1.jpg)



(b)液膜空化相变区域



图 7　与文献［22］液膜内部压力与空化相变区域对比结果



Fig. 7 Comparison on liquid film pressure and cavita⁃ tion phase transition region with Ref.［22］


分析。对象结构为蝙蝠翼翅状液膜密封槽，温度为环境温度26. 8 ℃，其对比结果如图8所示。对应的液膜内部压力分布特征相似，数值相对误差小于5%，空化相变发生区域分布一致；进一步表明计算方法的合理性。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/d8834c2d0ce407f532053108c209d6bbc0bc5c8a57d0fe374ea2592cda935faf.jpg)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/ee8757d9f43a1fda7a5bd38ef8cd0b0094dde09cf48eca23e47ca577c18688fa.jpg)



图 8　与文献［23］液膜内部压力与空化相变区域对比结果



Fig. 8 Comparison on liquid film pressure and cavita⁃ tion phase transition region with Ref.［23］


## 2. 2　转速对密封性能的影响规律

## 2. 2. 1　转速与开启力

图9是在液氮介质温度为-180 ℃、进口压力为 1. 0 MPa、出口压力为 0. 1 MPa条件下转速对开启力的影响结果。开启力随转速的提升而升高，随液膜厚度的增大具有减小的趋势；这是由于密封间隙内流体的动压效应减弱引起的。特别地，在典型额定转速 $2 0 \ 0 0 0 \ \mathrm { r \cdot m i n ^ { - 1 } }$ 条件下，开启力在随着液膜厚度的增大变化不大（液膜厚度大于3 μm），基本趋于平稳。在液膜厚度为1 μm时，开启力最大，这是因为较小密封间隙对转速造成的收敛区域动压效应更为敏感，进而使得开启力增大。在低于 $2 0 \ 0 0 0 \ \mathrm { r \cdot m i n ^ { - 1 } }$ 条件下，开启力受密封间隙的变化影响相对平缓，这是由于较低转速时，液膜所产生的动压效应相对较弱，同时流体在密封间隙内流体静压效应产生的影响较为均匀，且在液膜厚度的变化过程中较不敏感。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/78006d6525e1c2b7d5a338f57b6a6d5678c6f8167ffad51f0e6048d66fcb36fa.jpg)



图 9　转速对开启力的影响



Fig. 9 Effect of rotating speed on opening force


图9中也展示了开启力的仿真与实验值的对比情况，两者之间的相对误差小于 10%，表明所构建的模型和计算方法的可行性。

## 2. 2. 2　转速与泄漏量

图 10所示为转速对泄漏量的影响结果。按照式（5）和式（6）定义，泄漏量为液相泄漏量，即只考虑了液相为主相时的泄漏量。泄漏量随液膜厚度的增大而增大；相同液膜厚度下，转速对泄漏量具有一定程度的影响。这是因为随着液膜厚度的增加，间隙内流体的动压效应减小，由此形成的压力分布值也较小，导致参与润滑的流量（泄漏量 Q ）较小；但结合式（6），增加液膜厚度，即间隙增大，被密封液氮介质在内外压差作用下静压侧泄占主导，进而造成泄漏量 Q 的增加；综合两部分流量，出现图10所示结果。同时，在同一液膜厚度情况下，较高转速引起的流体动压效应增强，加快间隙内流体流动，进而表现为泄漏量也有一定程度的增加。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/d2a0f1697e5fd18a3cf072b5366620ab70c31db737ff793b5dc444fff0fb6d1a.jpg)



图 10　转速对泄漏量的影响



Fig. 10 Effect of rotating speed on leakage


对比图10中的仿真和实验结果，可见实验测试得到的泄漏量在较低速度下（低于16 000 r·min<sup>-1</sup>）与仿真结果有较大误差，且仿真结果明显低于实验值；其原因在于处在较低转速下，密封端面只能形成更小的液膜厚度，导致实际实验过程中可能存在局部的摩擦<sup>［8］</sup>，这将导致密封端面可能出现倾斜或者严重磨损等情况，因此实测的泄漏量偏大。

## 2. 3　进口压力对密封性能的影响规律

## 2. 3. 1　进口压力与开启力

图 11 是在液氮供液温度-180 ℃与转速

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/b9552e6ce49dbbd6c100e57bbae2aed1011d3b8705659d73ee644b175ad162fd.jpg)



图 11　进口压力对开启力的影响



Fig. 11 Effect of inlet pressure on opening force


16 000 r·min<sup>-1</sup> 条件下，进口压力对开启力的影响结果。开启力随进口压力的增加而增加，但液膜厚度对开启力的影响规律较为复杂。随着液膜厚度的增加，开启力先快速降低（液膜厚度1~3 μm），随后趋于稳定（液膜厚度 3~7 μm），这是由于越小的间隙越有利于流体收敛区域动压效应的提升。一般来说，进口压力的增大使得密封间隙内液膜内部与出口外界压力差变大，进而使得开启力有所增大。本文算例中，在液膜厚度较小时（1~3 μm），1. 0、1. 5 MPa 进口压力下开启力存在相矛盾的较小变化，这可能是由于采用的气液相变模型引起的计算偏差造成的，两相中气相体积占比在上述两种进口压力下较为接近，这也可以在后续的气相体积占比结果中得到体现。

图 11中开启力随着不同进口压力变化的仿真和实验测试结果对比表明，其相对误差均小于10%；被测试密封在实际工作中，处在较小的工作间隙范围内（1~3 μm）。

## 2. 3. 2　进口压力与泄漏量

图12所示为进口压力对泄漏量的影响结果。泄漏量总体上呈现随液膜厚度与进口压力的增大而增大，进口压力和液膜厚度的压力都会较为显著地影响密封的泄漏量，这是由于端面泄漏量主要是由于侧泄所引起的。

仿真和实验结果的对比表明，泄漏量的测试结果与计算理论值存在较大的差别（最大相对误差约 35%），主要是由于实际中泄漏可能存在更复杂的密封运动状态或者流动状态造成静压泄漏等，如密封副可能存在倾斜及密封环在起动阶段出现较为严重的端面磨损及轴向振动等因素；同时仿真计算过程只考虑了液相的泄漏量构成，而气相对泄漏量产生的影响尚无考虑，因此后续的研究应继续开展实验测试以验证仿真模型，同时也需要发展更先进的考虑两相流特征的泄漏量求解模型。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/9f3b2a95173b09e8f9267a64be1892e62fc7ac5a8381e05d7b07c8f395999416.jpg)



图 12　进口压力对泄漏量的影响



Fig. 12 Effect of inlet pressure on leakage


## 2. 4　液膜温度对密封性能的影响规律

## 2. 4. 1　液膜温度与开启力

图13所示为液膜温度对开启力的影响结果。开启力随着液膜厚度的增大在密封小间隙时下降较多，随着液膜厚度再增加趋于稳定。密封开启力随液膜温度的升高而增大，主要原因可能是由于密封过程中形成的两相流特性所造成的。图5中液膜温度越高，其液相饱和压力也越大；据此，随着液膜温度的增加，密封间隙流体更易出现两相流的状态，即-165 ℃时，气相体积占比最大。故此机械密封的内部液膜在液膜温度更高时更容易转化为间隙内气体润滑的类干气密封，受气液混合流体可压缩性等影响，其开启力会有较明显的增大。同时，当液膜厚度为5~6 μm，与螺旋槽深度（5 μm）相近时，开启力在较大的密封间隙范围（3~7 μm）呈现出较优值，表明实践中设计机械密封的间隙与开槽的槽深一致更佳。实验结果与仿真计算值具有很好的一致性，相对误差低于5%。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/8f75a4bbef28178755e1ed8643a88c717b8e6c5131a5d6ead5d711011460a739.jpg)



图 13　液膜温度对开启力的影响



Fig. 13 Effect of liquid film temperature on opening force


## 2. 4. 2　液膜温度与泄漏量

图14所示为液膜温度对泄漏量的影响结果。泄漏量总体上呈现随液膜厚度的增大而增大，基本呈线性关系。由于本文中泄漏量具体为液相泄漏量，故而在-165 ℃的较高液膜温度下，泄漏量变化较小；这是由于该温度下液氮的气相体积占比较高，从而导致泄漏量减小。并且在液膜厚度增大的过程中，泄漏量在液膜温度-170~-180 ℃时变化规律基本一样，说明此时液膜温度对泄漏量的影响较小。结合图5所示的饱和温度和压力关系，液膜温度越高，其对压力的影响也更为显著；偏向更低温度时（如低于-180 ℃），压力变化基本趋于平稳；本文计算结果与此具有一致性。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/a41da96fa19617622a7c3c3402ef392c2d3a723604f72803830e8001f01387b1.jpg)



图 14　液膜温度对泄漏量的影响



Fig. 14 Effect of liquid film temperature on leakage


泄漏量的实验测试结果与仿真值具有较大的相对误差（约 25%），仿真值偏小，可能原因在于仿真计算过程中未考虑密封实际运行中的偏

斜或者端面磨损情况。

## 2. 5　工况参数对相变的影响规律

## 2. 5. 1　转速与相变

图 15所示为转速对气相体积占比的影响结果。转速相同的条件下，气相体积占比随液膜厚度的增大而减小。一般来说，随着液膜厚度增大开启力减小，同时间隙内液膜的压力分布也有所降低，降低的压力会导致汽化现象易于发生，进而气相体积占比应该是增加的。本文计算中，液膜厚度（3~7 μm）变化引起的压力下降的数值变化处在较小的范围，8 000 r·min<sup>-1</sup>时最大压力变化范围 1. 5~2. 0 MPa，20 000 r·min<sup>-1</sup> 时最大压力变化范围为 3. 2~6. 6 MPa；液膜厚度变化导致的气相体积占比增加的程度也相对较小。同时，液膜厚度增大会导致更多的进口液相介质进入密封间隙，端面的高转速也将加快这些液相流体在间隙内部的循环，进一步减弱了由于液膜压力下降可能引起的气相形成；综合效应后出现图15所示的结果。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/5a0d6365a79840aa3cdf9106ee6eba0d6411b322ac08c975aea2386e9f550c57.jpg)



图 15　转速对气相体积占比的影响



Fig. 15 Effect of rotating speed on proportion of gas phase volume


在相同的液膜厚度条件下，由于转速的增加增强了密封内部流体的动压效应，也增加了流体之间的剪切摩擦效应，因此更容易出现气相。

图 16所示为液膜厚度为 3 μm 时，转速对液膜压力及相变的影响。液膜压力集中处在人字槽与外螺旋槽的相邻处，且压力随着转速的增大而增大，主要集中在内径人字槽区域局部；其余区域的压力减小程度随转速的变化较小。气相体积占比的变化主要集中在两个区域：区域一为外径处（即与外界环境相同压力的出口处），此处液膜与外界环境压力相近，在介质的空化临界压力值之下，介质在此处较容易发生相变（闪蒸机制）；且本区域的相变区域受转速的变化影响较小。区域二位于人字槽边缘处，此处压力随着转速的增加相变区域略有增大，且主要集中在背风局部区域，人字槽处相反有相变区域增大的趋势；主要原因在于气相体积占比随转速的提升产生更多的热量而增大；以液膜厚度4 μm为例，转速 从 8 000 r·min<sup>-1</sup> 升 至 20 000 r·min<sup>-1</sup> 过 程 中 ，气相体积占比增加约10%。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/f18b45f0af43f704e461efc6098d8be72104f4b773b13160b1b8bd0083a1e1aa.jpg)



图 16　转速对液膜压力及相变的影响



Fig. 16 Effect of rotating speed on fluid pressure and phase transition


## 2. 5. 2　进口压力与相变

图 17所示为进口压力对气相体积占比的影响结果。随着进口压力的增加，气相体积占比会明显减少。这主要是由于较小的进口压力可以使得密封内部液膜总的压力差减小，液氮介质易于空化，并且较小的入口压力使得介质循环减慢，进而使得气相体积占比增大。

图18显示了在相同转速与液膜温度情况下，液膜厚度为4 μm时，进口压力对液膜压力及相变的影响。进口压力的增大使得液膜内部局部压力增大，进而使得内部压力增大的同时抑制了相变的发生；液膜厚度 4 μm时，结合图 17与图 18，气相体积占比从进口压力 0. 5 MPa时的 45% 降低到了 2. 0 MPa时的 20%。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/f5a9113ce600a778bbb2f499d48bd88d5d653c2cdae94dc64eecd688e39c4514.jpg)



图 17　进口压力对气相体积占比的影响



Fig. 17 Effect of inlet pressure on proportion of gas phase volume


![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/3866192ac9e45a3e8a5481c6d08b71227cb1aba1a8133bb43702216bd1d7de1f.jpg)



图 18　进口压力对液膜压力及相变的影响



Fig. 18 Effect of inlet pressure on fluid pressure and phase transition


## 2. 5. 3　液膜温度与相变

图 19给出了液膜温度对气相体积占比的影响结果。液膜温度越高气相体积占比越高；这是由于较高的液膜温度（-165 ℃）下液氮介质在工作环境下的空化能力增强。同时，在相同的介质液膜温度下，如在液膜温度为-165 ℃时，空化造成的气相体积占比随液膜厚度的增加变化较小，说明在液膜温度升高到一定范围时，介质的空化效应可能只与温度对应的饱和压力有关，当液膜温度低于-165 ℃时，空化能力与液膜厚度相关更为密切，这时气相体积占比随液膜厚度的增大而减小，说明液相会随液膜厚度的增大而占据主导地位。

图 20显示了液膜厚度为 4 μm 时，液膜温度对液膜压力及相变的影响结果。液膜空化面积的变化，与空化变化过程相对应，具体为：气相体积占比随着液膜温度的增大而增大，在时，气相体积占比最大。液膜厚度为 4 μm 时，结合图 19 与图 20，气相体积占比从液膜温度-180 ℃时的 34% 增长到了-165 ℃时的 95%；在液膜温度升高较多时，液膜的气相体积占比较大程度上由液膜温度主导（沸腾机制）。

![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/d5fd6e5c834900e2b8329f231a68a7bd25e7249044c7e3e1daba013951bfd7f5.jpg)



图 19　液膜温度对气相体积占比的影响



Fig. 19 Effect of film temperature on proportion of gas phase volume


![image](https://cdn-mineru.openxlab.org.cn/result/2026-11-30/06b54b39-59d3-4067-adbf-ab433fd1bf41/cbd4af5d3c3c3ed3d06539f596fe89a65b1eb8e6c5219fd56986bc8b0cc95e99.jpg)



图 20　液膜温度对液膜压力及相变的影响



Fig. 20 Effect of film temperature on fluid pressure and phase transition


## 3　结 论

1）分析了不同液膜厚度下转速、进口压力、液膜温度等对机械密封性能（开启力与泄漏量）的影响规律。高转速下液膜内部的动压效应使得液膜的开启力增大，但随着液膜厚度的增大使得静压效应占据主导后开启力趋于平稳，泄漏量在转速的影响下变化较小，气相体积占比随液膜厚度而逐渐减小。间隙和转速是低温介质（液氮）在密封运转过程中产生空化的主要因素，同时相变对机械密封的性能具有较大的影响。

2）液膜厚度和进口压力是液膜开启力的主要影响因素，随进口压力的增大而增大；泄漏量随进口压力与液膜厚度的增大而增大，两者皆对其有较大影响；随着进口压力的增大，静压效应的增强也随之减弱，气相体积占比减小。

3）液膜温度主要改变的是液膜空化所对应的饱和压力，低温介质受温度的影响较大，较高液膜温度使得液膜的开启力增大，泄漏量减小，气相体积占比增大；特别地，泄漏量与相变程度受液膜温度的影响最大，具体表现在液膜温度的升高，增大了内部介质的气相体积占比，进而使得泄漏量减少；气相体积占比的增大可使得开启力变大。

4）仿真和实验的对比结果表明本文发展的低温高速动静结合型机械密封两相流计算模型和方法具有较好的准确性，特别是开启力结果相对误差小于10%。

## 参 考 文 献



［1］ MUSTAFI S， DELEE C， FRANCIS J， et al. Cryo⁃ genic propulsion for the Titan Orbiter Polar Surveyor （TOPS） mission［J］. Cryogenics，2016，74：81-87. 





［2］ PALERM S， BONHOMME C， GUELOU Y， et al. The future of cryogenic propulsion［J］. Acta Astronau⁃ tica，2015，112：166-173. 





［3］ 李东，李平岐. 长征五号火箭技术突破与中国运载火箭未来发展［J］. 航空学报，2022，43（10）：527269.LI D， LI P Q. Technological breakthroughs of LM-5 andfuture developments of China´s launch vehicle［J］. ActaAeronautica et Astronautica Sinica， 2022， 43（10）：527269（in Chinese）.





［4］ 张国渊，党佳琦，赵伟刚，等. 高速水润滑机械密封的两相流热振动现象［J］. 航空学报，2019，40（3）：422532.ZHANG G Y， DANG J Q， ZHAO W G， et al. Two-phase flow thermal vibration phenomenon of high-speedwater-lubricated mechanical seal［J］. Acta Aeronautica etAstronautica Sinica，2019，40（3）：422532（in Chinese）.





［5］ ANDRÉS L S. Rotordynamic force coefficients of bubbly mixture annular pressure seals［J］. Journal of Engineering for Gas Turbines and Power，2012，134（2）：022503. 





［6］ HUGHES W F， CHAO N H. Phase change in liquid face seals II—Isothermal and adiabatic bounds with real 





fluids［J］. Journal of Lubrication Technology. 1980，102 （3）：350-357. 





［7］ ARAUZ G L， SAN ANDRE´S L. Analysis of two-phase flow in cryogenic damper seals—Part I： theoretical model ［J］. Journal of Tribology Transactions of the ASME， 1998，120（2）：221-227. 





［8］ ZHANG G Y， ZHAO Y Y， ZHAO W G， et al. An ex⁃ perimental study on the cryogenic face seal at different in⁃ let pressures［J］. Proceedings of the Institution of Me⁃ chanical Engineers， Part J： Journal of Engineering Tri⁃ bology，2020，234（9）：1470-1481. 





［9］ 陈国忠. 气液混合两相流的动静压密封性能分析［D］. 西安：西安电子科技大学，2018.CHEN G Z. A coupling static-dynamic mechanical sealmodel with considering the gas-liquid phase flow condi⁃tions［D］. Xi´an： Xidian University，2018（in Chinese）.





［10］ 陈汇龙，王彬，任坤腾，等. 空化热效应对上游泵送机械密封润滑性能的影响［J］. 化工学报，2016，67（10）：4334-4343.CHEN H L， WANG B， REN K T， et al. Influence ofcavitation thermal effect on lubrication properties of up⁃stream pumping mechanical seal［J］. CIESC Journal，2016，67（10）：4334-4343（in Chinese）.





［11］ 丁雪兴，刘红，王世鹏，等. 柱面螺旋槽气液两相流体动压密封稳态性能研究［J］. 润滑与密封，2022，47（2）：22-29.DING X X， LIU H， WANG S P， et al. Study on steadystate performance of gas-liquid two-phase fluid dynamicpressure seal in spiral groove of cylinder［J］. LubricationEngineering，2022，47（2）：22-29（in Chinese）.





［12］ 曹恒超，郝木明，李振涛，等. 相变对螺旋槽液膜密封性能的影响［J］. 化工学报，2017，68（8）：3190-3201.CAO H C， HAO M M， LI Z T， et al. Effect of phasechange on performance of spiral groove liquid film seals［J］. CIESC Journal， 2017， 68（8）： 3190-3201 （inChinese）.





［13］ 郝木明，庄媛，章大海，等. 考虑空化效应的螺旋槽液膜密封特性数值研究［J］. 中国石油大学学报（自然科学版），2015，39（3）：132-137.HAO M M， ZHUANG Y， ZHANG D H， et al. Numeri⁃cal study on sealing performance of spiral groove liquidfilm seal considering effects of cavitation ［J］. Journal ofChina University of Petroleum （Edition of Natural Sci⁃ence），2015，39（3）：132-137（in Chinese）.





［14］ 李振涛，王赟磊，郝木明，等. 下游泵送螺旋槽密封空化试 验 及 性 能 分 析［J］. 摩 擦 学 学 报 ，2017，37（6）：743-755.LI Z T， WANG Y L， HAO M M， et al. Cavitation ex⁃periment and performance analysis of downstream pump⁃





ing spiral groove seals［J］. Tribology，2017，37（6）：743 755（in Chinese）. 





［15］ BRUNETIÈRE N. A general model for liquid and gas lu brication， including cavitation［J］. Journal of Tribology， 2018，140（2）：021702. 





［16］ SONG Z X， GUO F， LIU Y， et al. Inertia effect on the load capacity of large water-lubricated thrust bearing［J］. Tribology Transactions，2018，61（1）：111-121. 





［17］ 王衍，胡琼，肖业祥，等. 超高速干气密封扰流效应及抑扰机制［J］. 航空学报，2019，40（10）：123072.WANG Y， HU Q， XIAO Y X， et al. Turbulence effectand suppression mechanism of dry gas seal at ultra-highspeeds［J］. Acta Aeronautica et Astronautica Sinica，2019，40（10）：123072（in Chinese）.





［18］ LI Z， LIU F， YUE J， et al. Effects of operating condi⁃ tions on cavitation induction of spiral groove liquid film seal （SG-LFS）［J］. Industrial Lubrication and Tribol⁃ ogy，2020，72（10）：1267-1275. 





［19］ 陈懋章 . 粘性流体动力学基础［M］. 北京：高等教育出版社，2002.CHEN M Z. Fundamentals of viscous fluid dynamics［M］.





Beijing： Higher Education Press，2002（in Chinese）. 





［20］ ZHANG G Y， YAN X T， ZHANG Y， et al. Study on the water-lubricated high-speed non-contact mechanical face seal supported by a disc spring［J］. Journal of the Bra⁃ zilian Society of Mechanical Sciences and Engineering， 2018，40（7）：351. 





［21］ NIST Standard Reference Database 23： Fluid Thermody⁃ namic and Transport Properties Database （REFPROP）： Version 9.0： NIST REFPROP 9.0［S］. 2010. 





［22］ 曹恒超，郝木明，杨文静，等. 双列螺旋槽液膜密封相变现象及性能［J］. 化工学报，2018，69（5）：2110-2119.CAO H C， HAO M M， YANG W J， et al. Phase changephenomenon and properties of double spiral groove liquidfilm seals［J］. CIESC Journal，2018，69（5）：2110-2119（in Chinese）.





［23］ 汪艳红 . 基于蝙蝠翼翅的液膜密封槽型设计及性能研究［D］. 东营：中国石油大学（华东），2019：35-48.WANG Y H. Groove design and performance study ofliquid film seal groove based on bat wings［D］. Dongy⁃ing： China University of Petroleum （Huadong），2019：35-48（in Chinese）.



（责任编辑：李世秋）

# Theoretical and experimental on two-phase flow mechanism of low-temperature high-speed hydrodynamic mechanical seal

ZHANG Guoyuan<sup>1，</sup>*， LI Xukang<sup>1</sup>， ZHAO Weigang<sup>2</sup>， ZHAO Yangyang<sup>1</sup>， WANG Junqian 

1. School of Mechano-electronic Engineering， Xidian University， Xi’an 710071， China 

2. Xi’an Aerospace Propulsion Institute， Xi’an 710100， China 

Abstract： The non-contact mechanical seal of high-speed turbopump in the liquid rocket engine operating under harsh conditions such as low-temperature， high-speed， and high-pressure， is easy to produce gas-liquid two-phase flow. The mechanism of inducing two-phase flow and the effect of phase transition on seal performance are still un⁃ clear， so it is urgent to develop relevant theoretical models and perform experimental test. Based on Laminar flow and Mixture multiphase flow models， this research， taking a non-contact hydrodynamic spiral groove mechanical seal of high-speed turbopump as the object， studies the cavitation phase transition characteristics of fluid in the seal gap un⁃ der low temperature high-speed harsh conditions. The main seal performance parameters， such as leakage， opening force and proportion of internal gas phase volume， are obtained， and the influence of the working parameters on the two-phase flow characteristics and the phase transition process with the low temperature liquid nitrogen as the sealed fluid is analyzed. The results show that with the increase of the film thickness， the volume of the fluid in the sealing gap increases， and the dynamic pressure effect decreases，which leads to a small change in the internal pressure， and therefore， reduces the cavitation phase transition possibility. With the increase of the film temperature， the propor⁃ tion of internal gas phase volume increases， and decreases with the increase of inlet pressure. A series of low temperature experimental tests are carried out， and the correctness of the theoretical models is verified. The study will help to understand the two-phase flow mechanism of low-temperature high-speed non-contact mechanical seal， which has important engineering value for improving the operational reliability and stability of reusable high-speed turbopump. 

Keywords： hydrodynamic mechanical seal； two phase flow； cavitation phase transition； seal performance； lowtemperature experiment 