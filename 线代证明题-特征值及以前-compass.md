# 线性代数证明题／难题库：特征值与特征向量及以前部分

> 命题方：**智学空间（DeepTutor）**，挂载知识库「线性代数期末」（22 篇文档，含教材 §1–§5、山大部分块矩阵 PPT、2024–2025 线性代数真题等）
> 编排／温故／独立判真／沉淀：**compass**（技能依据见 `kb/线代期末-特征值及以前-课程依据.md`）
> 生成日期：2026-12-25

## 一、范围与依据

- **MOOC 依据**：山东大学《线性代数》中国大学 MOOC（SDU-55001，第 25 次开课；秦静、金辉、杨海宁、王妍；教材刘建亚、吴臻《大学数学——线性代数》第四版）。
  用户所给单元链接定位于「相似对角形第八讲——相似对角化习题课」，视频分段含「已知特征值特征向量求 a」「a 的特征值与特征向量」「a 逆的特征值与特征向量」「公式的灵活运用」等。
- **范围界定**（「特征值与特征向量及以前部分」）：行列式、矩阵、n 维向量、线性方程组、相似对角形中特征值与特征向量的定义／求法／性质；**不含**二次型及实对称矩阵正交相似对角化之后的内容。
- **配额**：行列式 1、矩阵 2、n 维向量 2、线性方程组 2、特征值与特征向量 3，共 10 题，全部为证明题或结构推导难题，均附完整参考证明、考点出处、可复算的验算要点。

## 二、compass 验收与判真记录

| 环节 | 结果 |
|---|---|
| 立北（目标与验收） | 范围到特征值/特征向量、10 题证明/难题、附严谨证明、经独立复核、不与已有向量组题重复 |
| 温故（0 模型调用） | 命中 `强校好题-向量组真题素材.md`、`线代期末模拟题-向量组-v1/v2.md` 等 5 份已有素材；避开 α₁+α₂,…,αₛ+α₁ 奇偶性与 β 表出等价证明等旧题 |
| 命题（智学空间） | 挂载「线性代数期末」知识库，LlamaIndex 检索 6 次，Python/sympy 实跑核对；生成 10 题，约 44.2k tokens |
| 独立判真（compass 本地 sympy） | **45 项依题干复算，45 项通过，0 项证伪**（含范德蒙德恒等式 n=2..5、伴随矩阵秩三分、题 3 反例、AB/BA 特征多项式、秩 1 矩阵谱与可对角化等）；判真脚本 `_compass_verify_dt.py` |
| 扬弃 | 智学空间输出全部收录，无剔除；同步模型广场 Doubao-Seed-2.0-mini 试出题因出现自我纠错、题干被改写等缺陷**整批剔除**（不混入最终版）；DeepSeek-V4-Pro 与 Qwen3.8-Flash 因输出截断／超时未采用 |

### 诚实边界

- 题目、证明与「验算要点」均由智学空间生成；compass 的本地复算只覆盖每题的关键数值／符号结论，抽象证明的每一步逻辑以双次交叉核阅为准，不宣称形式化证明验证。
- 考点出处中的教材章节号出自智学空间知识库内文档，与山大 MOOC 章节划分略有差异（如 MOOC 1.6 分块矩阵、教材 §5.1 特征值），以 MOOC 大纲为范围准绳。
- 题 1(2) 证明中「这个 $c_i$ 与 $b$ 的取值无关」系指 $Mc=e_{n-1}$ 这一固定右端，表述略松；结论与推导本身经 sympy 独立复算无误。

---

# 一、行列式

## 题 1（范德蒙德行列式 + 克莱姆法则的结构性应用）

设 $x_1,x_2,\dots,x_n$ 为互不相同的数，令 $V=\bigl(x_j^{\,i-1}\bigr)_{1\le i,j\le n}$（第 $i$ 行第 $j$ 列为 $x_j^{\,i-1}$），记 $D_n=\det V$。

(1) 证明
$$D_n=\prod_{1\le i<j\le n}(x_j-x_i);$$
(2) 对 $k=0,1,\dots,n-1$ 证明恒等式
$$\sum_{i=1}^{n}\frac{x_i^{\,k}}{\prod_{j\ne i}(x_i-x_j)}=\begin{cases}1,&k=n-1,\\[2mm]0,&0\le k\le n-2;\end{cases}$$
(3) 由此证明：对任意 $b=(b_0,b_1,\dots,b_{n-1})^{\mathrm T}$，方程组
$$\sum_{i=1}^{n}c_i\,x_i^{\,k}=b_k\qquad(k=0,1,\dots,n-1)$$
存在唯一解，并写出 $b=e_{n-1}=(0,\dots,0,1)^{\mathrm T}$ 时的解。

### 参考证明

**(1)** 对 $n$ 归纳。$n=1$ 时 $D_1=1$（空积），$n=2$ 时 $D_2=x_2-x_1$，均成立。设结论对 $n-1$ 成立，考察 $n$ 阶情形。对 $i=n,n-1,\dots,2$ 依次作行变换
$$r_i\longleftarrow r_i-x_1r_{i-1}$$
（自下而上，故第 $i-1$ 行在变换时仍是原来的行）。倍加变换不改变行列式，且对 $i\ge2,\ j\ge2$，
$$a_{ij}=x_j^{\,i-1}-x_1x_j^{\,i-2}=x_j^{\,i-2}(x_j-x_1),$$
而第 $1$ 列变为 $(1,0,\dots,0)^{\mathrm T}$。按第 $1$ 列展开（按列展开定理）得
$$D_n=\det\bigl(x_j^{\,i-2}(x_j-x_1)\bigr)_{2\le i,j\le n}
=\Bigl[\prod_{j=2}^{n}(x_j-x_1)\Bigr]\cdot\det\bigl(x_j^{\,i-2}\bigr)_{2\le i,j\le n},$$
其中第二步用了「某列的公因子可提到行列式外」（逐列提取 $x_j-x_1$）。余下因子正是关于 $x_2,\dots,x_n$ 的 $n-1$ 阶范德蒙德行列式，由归纳假设等于 $\prod_{2\le i<j}(x_j-x_i)$。于是
$$D_n=\prod_{2\le j\le n}(x_j-x_1)\prod_{2\le i<j\le n}(x_j-x_i)=\prod_{1\le i<j\le n}(x_j-x_i).\qquad\blacksquare$$

**(2)** 令 $M=\bigl(x_i^{\,k}\bigr)_{0\le k\le n-1,\ 1\le i\le n}$，即 $M=V^{\mathrm T}$，故 $\det M=D_n\ne0$（因 $x_i$ 互异）。方程组即 $Mc=b$。

先取 $b=e_{n-1}$，由克莱姆法则，唯一解为 $c_i=\dfrac{\det M_i}{\det M}$，其中 $M_i$ 是把 $M$ 的第 $i$ 列换成 $e_{n-1}$ 所得矩阵。$M_i$ 的第 $i$ 列只有第 $n$ 行（对应 $k=n-1$）元素为 $1$，按该列展开：
$$\det M_i=(-1)^{n+i}\cdot\det\bigl(x_j^{\,k}\bigr)_{\substack{0\le k\le n-2\\ j\ne i}}=(-1)^{n+i}\prod_{\substack{j<l\\ j,l\ne i}}(x_l-x_j),$$
最后一步对该 $n-1$ 阶范德蒙德行列式用 (1)（其列按 $j$ 递增排列）。

另一方面，按 $i$ 的位置拆分 $\prod_{j<l}(x_l-x_j)$：
$$\prod_{j<l}(x_l-x_j)=\Bigl[\prod_{\substack{j<l,\ j,l\ne i}}(x_l-x_j)\Bigr]\cdot\prod_{j<i}(x_i-x_j)\cdot\prod_{l>i}(x_l-x_i),$$
且 $\prod_{j<i}(x_i-x_j)=(-1)^{i-1}\prod_{j<i}(x_j-x_i)$，故
$$\prod_{j<i}(x_i-x_j)\prod_{l>i}(x_l-x_i)=(-1)^{i-1}\prod_{j\ne i}(x_j-x_i).$$
合并得
$$c_i=\frac{(-1)^{n+i}\prod_{j<l,\,j,l\ne i}(x_l-x_j)}{(-1)^{i-1}\prod_{j\ne i}(x_j-x_i)\prod_{j<l,\,j,l\ne i}(x_l-x_j)}
=\frac{(-1)^{n+1}}{\prod_{j\ne i}(x_j-x_i)}
=\frac{1}{\prod_{j\ne i}(x_i-x_j)},$$
最后一步因为 $\dfrac{(-1)^{n+1}}{\prod_{j\ne i}(x_j-x_i)}=\dfrac{(-1)^{n+1}(-1)^{n-1}}{\prod_{j\ne i}(x_i-x_j)}=\dfrac{1}{\prod_{j\ne i}(x_i-x_j)}$。

这个 $c_i$ 与 $b$ 的取值无关。既然 $c$ 是 $Mc=e_{n-1}$ 的解，它就同时满足全部 $n$ 个方程，即对一切 $0\le k\le n-1$，
$$\sum_{i=1}^{n}\frac{x_i^{\,k}}{\prod_{j\ne i}(x_i-x_j)}=(Mc)_k=\delta_{k,n-1}.\qquad\blacksquare$$

**(3)** 由 (1) $\det M=D_n=\prod_{i<j}(x_j-x_i)\ne0$，故 $M$ 可逆，任给 $b$ 方程组有唯一解 $c=M^{-1}b$；当 $b=e_{n-1}$ 时由 (2) 得
$$c_i=\frac{1}{\prod_{j\ne i}(x_i-x_j)}.\qquad\blacksquare$$

**推论（插值唯一性）**：给定互异的 $x_1,\dots,x_n$ 与任意 $y_1,\dots,y_n$，存在唯一的次数 $\le n-1$ 的多项式 $f$ 使 $f(x_i)=y_i$（把 $f=\sum_{k=0}^{n-1}a_kx^k$ 的系数看作未知量，条件即系数矩阵为 $V$ 的 $n$ 元方程组）。

### 考点出处
- 行列式按行（列）展开定理、代数余子式（教材 §1.3，定理 1.3-1 / 式 1.5）；倍加变换不改变行列式、某行（列）公因子可提出（行列式性质，MOOC 1.3 行列式）。
- 范德蒙德行列式及 Laplace 定理（教材 §1.7 一节的相关例题）。
- 克莱姆法则（教材 1.1.3 Cramer 法则；PPT 1.3 行列式「δ3 克莱姆法则」）。

### 验算要点
取 $n=4,\ x=(3,1,4,2)$：
```python
import sympy as sp
xs=[3,1,4,2]; n=4; V=sp.Matrix(n,n,lambda i,j: sp.Integer(xs[j])**i)
print(V.det(), sp.prod([xs[j]-xs[i] for i in range(n) for j in range(i+1,n)]))  # -12 -12
for k in range(n):
    print(k, sp.nsimplify(sum(sp.Rational(xs[i])**k/sp.prod([xs[i]-xs[j] for j in range(n) if j!=i]) for i in range(n))))
```
实跑输出：$\det V=-12=\prod(x_j-x_i)$；$k=0,1,2$ 的和均为 $0$，$k=3$ 的和为 $1$。另取 $x=(0,1,2)$ 得 $\det V=2$，和依次 $0,0,1$。注意当 $x$ 非单调递增时 $\prod(x_j-x_i)$ 可为负，符号与 $\det V$ 一致，这正是 (2) 中 $(-1)^{n+1}$ 的来源。

---

# 二、矩阵

## 题 2（伴随矩阵：基本恒等式、秩的三分、行列式）

设 $A=(a_{ij})\in M_n(\mathbb{F})$，$n\ge2$，$A_{ij}$ 为 $a_{ij}$ 的代数余子式，$A^*=(A_{ji})$（注意转置位置）。证明：

(1) $AA^*=A^*A=|A|I_n$；

(2) 
$$r(A^*)=\begin{cases}n,&r(A)=n,\\ 1,&r(A)=n-1,\\ 0,&r(A)\le n-2;\end{cases}$$
(3) $|A^*|=|A|^{\,n-1}$。

### 参考证明

**(1)** $AA^*$ 的 $(i,j)$ 元为 $\sum_{k=1}^{n}a_{ik}A_{jk}$。
- 当 $i=j$ 时，它就是 $|A|$ 按第 $i$ 行展开的结果（按行展开定理）；
- 当 $i\ne j$ 时，它等于把 $|A|$ 的第 $j$ 行换成第 $i$ 行后所得行列式按第 $j$ 行的展开值，而该行列式有两行相同，故为 $0$（两行相同的行列式为零）。

所以 $AA^*=|A|I_n$。同理由「按列展开」得 $A^*A=|A|I_n$。$\blacksquare$

**(2)** 分三种情形。

*情形一 $r(A)=n$*：$|A|\ne0$，由 (1) 得 $A^*=|A|A^{-1}$，可逆，$r(A^*)=n$。

*情形二 $r(A)=n-1$*：此时 $|A|=0$，由 (1) 得 $AA^*=O$。设 $A^*$ 的列向量为 $\gamma_1,\dots,\gamma_n$，则 $A\gamma_k=0$，即 $\gamma_k\in\ker A$，故 $\operatorname{Im}A^*\subseteq\ker A$，从而
$$r(A^*)=\dim\operatorname{Im}A^*\le\dim\ker A=n-r(A)=1 .$$
另一方面 $r(A)=n-1$ 说明 $A$ 存在非零的 $n-1$ 阶子式，即某个 $A_{ij}\ne0$，故 $A^*\ne O$，$r(A^*)\ge1$。于是 $r(A^*)=1$。

*情形三 $r(A)\le n-2$*：$A$ 的所有 $n-1$ 阶子式全为 $0$，故全部 $A_{ij}=0$，$A^*=O$，$r(A^*)=0$。$\blacksquare$

**(3)** 若 $|A|\ne0$：由 (1) 及行列式的乘法性与数乘性质（$|cB|=c^n|B|$），
$$|A^*|=\bigl||A|A^{-1}\bigr|=|A|^{n}\cdot|A|^{-1}=|A|^{\,n-1}.$$

若 $|A|=0$：令 $A(t)=A+tI_n$。$p(t)=|A(t)|$ 是首一 $n$ 次多项式，只有有限个根；记其根集为 $Z$（有限集）。对 $t\notin Z$，$A(t)$ 可逆，由已证情形
$$|A(t)^*|=|A(t)|^{\,n-1}.$$
注意 $A(t)^*$ 的每个元素是 $A(t)$ 的某个 $n-1$ 阶子式，因而都是 $t$ 的多项式，于是 $q(t):=|A(t)^*|$ 是关于 $t$ 的多项式；$p(t)^{n-1}$ 也是多项式。两多项式在无穷多个点 $t\notin Z$ 上相等，故恒等。取 $t=0$ 得 $|A^*|=|A|^{n-1}=0$。$\blacksquare$

### 考点出处
- 伴随矩阵的定义、$AA^*=A^*A=|A|I_n$、$A^{-1}=\dfrac{1}{|A|}A^*$（教材 §2.6 伴随矩阵；PPT 1.5 初等矩阵与逆矩阵「逆矩阵公式」）。
- 按行（列）展开定理、两行相同的行列式为零（教材 §1.3）。
- 矩阵的秩与齐次方程组解空间维数 $n-r(A)$（教材「矩阵的秩」「线性方程组解的结构」）。

### 验算要点
```python
import sympy as sp
A=sp.Matrix([[1,2,3],[0,1,4],[5,6,0]])      # det A = 1
print(A.det(), A.adjugate().det(), A.det()**2)
B=sp.Matrix([[1,2,3],[2,4,6],[1,1,1]])       # rank 2 的奇异阵
print(B.rank(), B.adjugate().rank(), B.adjugate())
print(sp.zeros(3,3).adjugate().rank())
```
实跑输出：$\det A=1$，$\det A^*=1=|A|^{2}$；$r(B)=2$，$r(B^*)=1$（且 $B^*=\begin{pmatrix}-2&1&0\\4&-2&0\\-2&1&0\end{pmatrix}$）；$r(O^*)=0$。三种情形全部对上。

---

## 题 3（分块行列式：$|AD-CB|$ 与交换条件不可去）

(1) 设 $A,B,C,D\in M_n(\mathbb{C})$ 且 $AC=CA$。证明
$$\begin{vmatrix}A&B\\C&D\end{vmatrix}=\bigl|AD-CB\bigr|.$$
(2) 说明条件 $AC=CA$ 不能去掉：给出具体反例。

### 参考证明

**(1) 第一步：$A$ 可逆时。** 记 $\mathbf M=\begin{pmatrix}A&B\\C&D\end{pmatrix}$。左乘分块初等矩阵 $\begin{pmatrix}I&O\\-CA^{-1}&I\end{pmatrix}$（第三类分块初等矩阵，行列式为 $1$）：
$$\begin{pmatrix}I&O\\-CA^{-1}&I\end{pmatrix}\begin{pmatrix}A&B\\C&D\end{pmatrix}
=\begin{pmatrix}A&B\\O&D-CA^{-1}B\end{pmatrix}.$$
右端是分块上三角阵，其行列式等于对角块行列式之积（分块三角阵的行列式由对角块决定），故
$$|\mathbf M|=|A|\cdot|D-CA^{-1}B|=\bigl|A(D-CA^{-1}B)\bigr|=\bigl|AD-ACA^{-1}B\bigr| .$$
末步用了数乘：$|A|\cdot|X|=|AX|$。再由 $AC=CA$ 得 $ACA^{-1}=C$（两边右乘 $A^{-1}$），于是 $|\mathbf M|=|AD-CB|$。

**第二步：一般情形（$A$ 奇异）。** 令 $A(t)=A+tI$，$t\in\mathbb{C}$。由 $AC=CA$ 得
$$A(t)C=AC+tC=CA+tC=C(A+tI)=CA(t),$$
即交换条件对一切 $t$ 保持。$p(t)=|A(t)|$ 是首一 $n$ 次多项式，其零点集 $Z$ 有限。对 $t\notin Z$，$A(t)$ 可逆，由第一步
$$f(t):=\begin{vmatrix}A(t)&B\\C&D\end{vmatrix}=\bigl|A(t)D-CB\bigr|=:g(t).$$
由行列式的 Leibniz 展开，$f(t)$ 与 $g(t)$ 都是 $t$ 的多项式（$f$ 的每一项含 $t$ 的某次幂；$g$ 的展开同理）。两个多项式在无穷多点 $t\notin Z$ 上取值相同，故恒等。取 $t=0$ 即得结论。$\blacksquare$

> 关键点：$A$ 不可逆时不能用 $-CA^{-1}$，必须用「多项式恒等 + 无穷多点取等」把可逆情形的结论延拓过去。

**(2) 反例**。取
$$A=\begin{pmatrix}1&0\\2&-1\end{pmatrix},\quad B=\begin{pmatrix}-1&-1\\1&-1\end{pmatrix},\quad C=\begin{pmatrix}0&-1\\-1&2\end{pmatrix},\quad D=\begin{pmatrix}2&-1\\0&-1\end{pmatrix}.$$
此处 $AC-CA=\begin{pmatrix}2&-2\\-2&-2\end{pmatrix}\ne O$。直接计算：左端 $= -10$，而 $|AD-CB|=2$（此时 $|AD-BC|=-4$ 也不等于左端）。故交换条件确实不可省。$\blacksquare$

### 考点出处
- 分块矩阵的乘法与分块初等矩阵，第三类分块初等矩阵行列式为 $1$；分块上（下）三角阵的行列式等于对角块行列式之积（MOOC 1.6 分块矩阵；教材分块矩阵一节）。
- 行列式的乘法性质 $|XY|=|X||Y|$、数乘性质 $|cX|=c^n|X|$（行列式性质）。
- 多项式恒等延拓的技巧（与题 2(3) 同一手法）。

### 验算要点
```python
import sympy as sp
C=sp.Matrix([[1,2],[0,1]]); A=C+sp.eye(2)          # A 是 C 的多项式，故 AC=CA
B=sp.Matrix([[1,-1],[2,0]]); D=sp.Matrix([[0,1],[1,3]])
M=sp.Matrix.vstack(sp.Matrix.hstack(A,B), sp.Matrix.hstack(C,D))
print((A*C-C*A).tolist(), M.det(), (A*D-C*B).det(), (A*D-B*C).det())
```
实跑输出：$AC-CA=O$；$|\mathbf M|=-18$，$|AD-CB|=-18$，而 $|AD-BC|=2$ ——可见右端必须是 $AD-CB$（不是 $AD-BC$）。换 $D=\begin{pmatrix}2&0\\-1&5\end{pmatrix}$ 再验：$|\mathbf M|=14=|AD-CB|$。**构造示例的坑**：$\operatorname{diag}(2,3)$ 与一般 $C$ 并不交换（对角阵只与对角阵交换），稳妥做法是取 $A$ 为 $C$ 的多项式。

---

# 三、$n$ 维向量

## 题 4（过渡矩阵：线性关系与秩的不变性、坐标变换）

设 $V$ 是数域 $\mathbb{F}$ 上的 $n$ 维线性空间，$\alpha_1,\dots,\alpha_n$ 是 $V$ 的一组基；设 $\beta_j=\sum_{i=1}^{n}c_{ij}\alpha_i\ (j=1,\dots,s)$，记 $C=(c_{ij})_{n\times s}$。证明：

(1) 对任意 $t=(t_1,\dots,t_s)^{\mathrm T}\in\mathbb{F}^s$，
$$\sum_{j=1}^{s}t_j\beta_j=0\iff Ct=0;$$
(2) $r(\beta_1,\dots,\beta_s)=r(C)$（左边的秩是向量组的秩，右边是矩阵的秩）；

(3) 当 $s=n$ 时，$\beta_1,\dots,\beta_n$ 也是 $V$ 的基 $\iff\det C\ne0$；此时若 $\xi\in V$ 在基 $\alpha$ 与基 $\beta$ 下的坐标分别为 $x,y$，则 $x=Cy$，$y=C^{-1}x$。

### 参考证明

**(1)** 直接把 $\beta_j$ 的表达式代入并按 $\alpha_i$ 归并：
$$\sum_{j=1}^{s}t_j\beta_j=\sum_{j=1}^{s}t_j\sum_{i=1}^{n}c_{ij}\alpha_i=\sum_{i=1}^{n}\Bigl(\sum_{j=1}^{s}c_{ij}t_j\Bigr)\alpha_i=\sum_{i=1}^{n}(Ct)_i\,\alpha_i .$$
因 $\alpha_1,\dots,\alpha_n$ 线性无关，向量 $\sum_i u_i\alpha_i=0$ 当且仅当所有 $u_i=0$（即表示系数唯一），故上式为零向量 $\iff Ct=0$。$\blacksquare$

**(2)** 设 $J\subseteq\{1,\dots,s\}$。由 (1)，把 $t$ 限制为「支撑在 $J$ 上」（即 $t_j=0\ (j\notin J)$）可得
$$\sum_{j\in J}t_j\beta_j=0\iff C t=0\iff \sum_{j\in J}t_j C_{*j}=0,$$
其中 $C_{*j}$ 为 $C$ 的第 $j$ 列。因此
$$\{\beta_j:j\in J\}\ \text{线性无关}\iff\{C_{*j}:j\in J\}\ \text{线性无关}.$$
于是「$\{\beta_j\}$ 的极大线性无关组」与「$\{C_{*j}\}$ 的极大线性无关组」在同一批下标上取得，而向量组的秩（极大无关组所含向量个数）等于列向量组的秩 $=r(C)$，故 $r(\beta_1,\dots,\beta_s)=r(C)$。$\blacksquare$

**(3)** 由 (2) 取 $s=n$：$\beta_1,\dots,\beta_n$ 线性无关 $\iff r(C)=n\iff\det C\ne0$；而 $n$ 维空间中 $n$ 个向量线性无关即为基。

坐标变换：设 $\xi=\sum_{i=1}^{n}x_i\alpha_i=\sum_{j=1}^{n}y_j\beta_j$，把 $\beta_j=\sum_i c_{ij}\alpha_i$ 代入得
$$\xi=\sum_{j=1}^{n}y_j\sum_{i=1}^{n}c_{ij}\alpha_i=\sum_{i=1}^{n}\Bigl(\sum_{j=1}^{n}c_{ij}y_j\Bigr)\alpha_i=\sum_{i=1}^{n}(Cy)_i\,\alpha_i .$$
由基下坐标的唯一性，$x_i=(Cy)_i$，即 $x=Cy$；由 (3) 前半 $\det C\ne0$，故 $y=C^{-1}x$。$\blacksquare$

### 考点出处
- 线性表示、线性相关与线性无关、极大线性无关组、向量组的秩、等价向量组（「向量组五个基本问题」一章：如何生成 / 是否冗余 / 如何精简 / 如何度量 / 如何比较）。
- 基与坐标、坐标变换公式、过渡矩阵可逆（教材 §6.2 基、坐标及其变换）。
- 矩阵的秩 = 列向量组的秩（教材 §1.4 初等变换与矩阵的秩）。

### 验算要点
```python
import sympy as sp
I3=sp.eye(3)
for C in [sp.Matrix([[1,2,0],[0,1,1],[2,5,1]]), sp.Matrix([[1,2,0],[0,1,1],[2,5,3]])]:
    betas=[sum((C[i,j]*I3[:,i] for i in range(3)), sp.zeros(3,1)) for j in range(3)]
    print(C.det(), C.rank(), sp.Matrix.hstack(*betas).rank())
```
实跑输出：第一组 $\det C=0,\ r(C)=2,\ r(\beta)=2$；第二组 $\det C=2,\ r(C)=3,\ r(\beta)=3$。(2) 在 $s<n$ 的情形同样成立（把 $\beta$ 组看作 $n\times s$ 矩阵的列），这比「$\det C$ 判别法」更本质：秩由 $C$ 完全决定。

---

## 题 5（Gram 矩阵半正定性与施密特正交化）

设 $\alpha_1,\dots,\alpha_r\in\mathbb{R}^n$，$G=\bigl(\alpha_i^{\mathrm T}\alpha_j\bigr)_{r\times r}$ 为其 Gram 矩阵。证明：

(1) 若 $\alpha_1,\dots,\alpha_r$ 线性相关，则 $|G|=0$；

(2) 若 $\alpha_1,\dots,\alpha_r$ 线性无关，则 $|G|>0$；

(3) 合起来：$|G|\ge0$，且 $|G|=0\iff\alpha_1,\dots,\alpha_r$ 线性相关；特别取 $r=2$ 得 Cauchy–Schwarz 不等式。

### 参考证明

**(1)** 设存在不全为零的 $c=(c_1,\dots,c_r)^{\mathrm T}$ 使 $\sum_j c_j\alpha_j=0$。则对每个 $i$，
$$(Gc)_i=\sum_{j=1}^{r}(\alpha_i^{\mathrm T}\alpha_j)c_j=\alpha_i^{\mathrm T}\Bigl(\sum_{j=1}^{r}c_j\alpha_j\Bigr)=0,$$
即 $Gc=0$ 有非零解，故 $G$ 奇异，$|G|=0$。$\blacksquare$

**(2)** 用施密特正交化。因 $\alpha_1,\dots,\alpha_r$ 线性无关，逐个构造：
$$\gamma_j=\alpha_j-\sum_{i=1}^{j-1}\frac{(\alpha_j,\varepsilon_i)}{(\varepsilon_i,\varepsilon_i)}\varepsilon_i,\qquad \varepsilon_j=\frac{\gamma_j}{\|\gamma_j\|}\quad(j=1,\dots,r),$$
其中 $(\cdot,\cdot)$ 为通常内积。由归纳法可得 $\varepsilon_1,\dots,\varepsilon_r$ 两两正交且均为单位向量（$\varepsilon_i^{\mathrm T}\varepsilon_k=\delta_{ik}$），并且 $\gamma_j\ne0$——否则 $\alpha_j\in\operatorname{span}\{\alpha_1,\dots,\alpha_{j-1}\}$，与线性无关矛盾。

把上面的构造反解出来：对每个 $j$，
$$\alpha_j=\gamma_j+\sum_{i<j}(\alpha_j,\varepsilon_i)\varepsilon_i=\sum_{i\le j}r_{ij}\varepsilon_i,\qquad
r_{ij}=(\alpha_j,\varepsilon_i)\ (i<j),\quad r_{jj}=\|\gamma_j\|>0 .$$
记 $A=(\alpha_1,\dots,\alpha_r)\in\mathbb{R}^{n\times r}$，$E=(\varepsilon_1,\dots,\varepsilon_r)$，$R=(r_{ij})$（上三角，对角元 $>0$），则上式即 $A=ER$，且 $E^{\mathrm T}E=I_r$。于是
$$G=A^{\mathrm T}A=R^{\mathrm T}E^{\mathrm T}ER=R^{\mathrm T}R .$$
由行列式的乘法性与上三角阵行列式等于对角元之积，
$$|G|=|R^{\mathrm T}|\cdot|R|=|R|^2=\Bigl(\prod_{j=1}^{r}r_{jj}\Bigr)^2>0 .\qquad\blacksquare$$

**(3)** 由 (1)(2) 立即得两向等价。(3) 的 $\Rightarrow$：若 $|G|=0$ 而向量组线性无关，则由 (2) $|G|>0$，矛盾。

$r=2$ 时 $G=\begin{pmatrix}\|\alpha\|^2&\alpha^{\mathrm T}\beta\\ \alpha^{\mathrm T}\beta&\|\beta\|^2\end{pmatrix}$，$|G|=\|\alpha\|^2\|\beta\|^2-(\alpha^{\mathrm T}\beta)^2\ge0$，即 Cauchy–Schwarz 不等式；取等号当且仅当 $\alpha,\beta$ 线性相关。$\blacksquare$

### 考点出处
- 内积、正交向量组、施密特（Gram–Schmidt）正交化（「$n$ 维向量」一章的正交性部分）。
- 行列式的乘法性质与上三角行列式（行列式性质）。
- 向量组线性相关的定义与齐次方程组有非零解的判定。

### 验算要点
```python
import sympy as sp
u=sp.Matrix([1,2,2]); v=sp.Matrix([2,1,0])
G=sp.Matrix([[u.dot(u),u.dot(v)],[v.dot(u),v.dot(v)]])
print(G.det(), u.cross(v).dot(u.cross(v)))            # 29 29  （= 平行四边形面积^2）
u2=sp.Matrix([1,1,1]); v2=sp.Matrix([2,2,2])
print(sp.Matrix([[u2.dot(u2),u2.dot(v2)],[v2.dot(u2),v2.dot(v2)]]).det())   # 0
A=sp.Matrix([[1,2,0],[0,1,1],[2,1,3]]); print((A.T*A).det(), A.det()**2)    # 36 36
```
实跑输出：$|G|=29=|\alpha\times\beta|^2$（与几何体积平方一致）；相关时 $|G|=0$；三维情形 $|G|=\det(A^{\mathrm T}A)=(\det A)^2=36$，与证明中 $|G|=|R|^2$ 的「平方」结构吻合。

---

# 四、线性方程组

## 题 6（$A^{\mathrm T}A$ 的秩与正规方程的相容性）

设 $A\in\mathbb{R}^{m\times n}$，$b\in\mathbb{R}^{m}$。证明：

(1) $\ker(A^{\mathrm T}A)=\ker A$，从而 $r(A^{\mathrm T}A)=r(A)$；

(2) 正规方程 $A^{\mathrm T}Ax=A^{\mathrm T}b$ 对任意 $b$ 都有解，即 $\operatorname{Im}(A^{\mathrm T}A)=\operatorname{Im}(A^{\mathrm T})$；

(3) 对任意 $\lambda>0$，$A^{\mathrm T}A+\lambda I_n$ 可逆。

### 参考证明

**(1)** 「$\supseteq$」：若 $Ax=0$，则 $A^{\mathrm T}Ax=A^{\mathrm T}0=0$。
「$\subseteq$」：若 $A^{\mathrm T}Ax=0$，则
$$0=x^{\mathrm T}A^{\mathrm T}Ax=(Ax)^{\mathrm T}(Ax)=\|Ax\|^2=\sum_{i=1}^{m}(Ax)_i^2 ,$$
实数的平方和为 $0$ 当且仅当每项为 $0$，故 $Ax=0$。

于是两零空间相同。由齐次方程组解空间维数定理，$\dim\ker(A^{\mathrm T}A)=n-r(A^{\mathrm T}A)$，$\dim\ker A=n-r(A)$，故 $r(A^{\mathrm T}A)=r(A)$。$\blacksquare$

**(2)** 对任意 $x$ 有 $A^{\mathrm T}Ax=A^{\mathrm T}(Ax)$，故 $\operatorname{Im}(A^{\mathrm T}A)\subseteq\operatorname{Im}(A^{\mathrm T})$。另一方面
$$\dim\operatorname{Im}(A^{\mathrm T}A)=r(A^{\mathrm T}A)=r(A)=r(A^{\mathrm T})=\dim\operatorname{Im}(A^{\mathrm T}),$$
其中第三个等号用了「行秩 = 列秩」。同维的子空间若一个包含另一个则相等，故 $\operatorname{Im}(A^{\mathrm T}A)=\operatorname{Im}(A^{\mathrm T})$。而 $A^{\mathrm T}b\in\operatorname{Im}(A^{\mathrm T})$，故存在 $x$ 使 $A^{\mathrm T}Ax=A^{\mathrm T}b$。$\blacksquare$

**(3)** 设 $(A^{\mathrm T}A+\lambda I)x=0$（$\lambda>0$）。与 $x^{\mathrm T}$ 作内积：
$$0=x^{\mathrm T}A^{\mathrm T}Ax+\lambda x^{\mathrm T}x=\|Ax\|^2+\lambda\|x\|^2 .$$
两项均 $\ge0$ 而和为 $0$，故 $\|x\|^2=0$，$x=0$。即齐次方程只有零解，系数矩阵可逆。$\blacksquare$

### 考点出处
- 齐次线性方程组解空间（基础解系）维数 $n-r(A)$；非齐次方程组 $Ax=b$ 有解 $\iff r(A)=r(A,b)$，且解集 = 特解 + 基础解系（教材「线性方程组解的结构」）。
- 矩阵的秩：行秩 = 列秩，$r(A^{\mathrm T})=r(A)$（教材 §1.4 初等变换与矩阵的秩）。
- 内积与正交性（$\|Ax\|^2=x^{\mathrm T}A^{\mathrm T}Ax$）。

### 验算要点
```python
import sympy as sp
A=sp.Matrix([[1,2],[2,4],[3,1]]); b=sp.Matrix([1,0,5])
print(A.rank(), (A.T*A).rank())                    # 2 2
print(sp.linsolve((A.T*A, A.T*b)))                 # {(49/25, -22/25)}
print((A.T*A+3*sp.eye(2)).det())                   # 239 ≠ 0
```
实跑输出：$r(A)=r(A^{\mathrm T}A)=2$；正规方程唯一解 $(49/25,-22/25)$；$\det(A^{\mathrm T}A+3I)=239\ne0$。注意 (2) 只保证 «有解»，$A^{\mathrm T}A$ 奇异时解不唯一（此时须用最小范数解或约束条件挑解）。

---

## 题 7（相容性的对偶判据：$Ax=b$ 有解 $\iff$ $b$ 与 $\ker A^{\mathrm T}$ 正交）

设 $A\in\mathbb{R}^{m\times n}$，$b\in\mathbb{R}^{m}$，$\ker A^{\mathrm T}=\{y\in\mathbb{R}^m: A^{\mathrm T}y=0\}$。证明
$$Ax=b\ \text{有解}\iff \text{对一切}\ y\in\ker A^{\mathrm T}\ \text{有}\ y^{\mathrm T}b=0 .$$

### 参考证明

**(必要性)** 设 $Ax=b$。对 $y\in\ker A^{\mathrm T}$，
$$y^{\mathrm T}b=y^{\mathrm T}Ax=(A^{\mathrm T}y)^{\mathrm T}x=0^{\mathrm T}x=0 .$$

**(充分性)** 设 $b$ 与 $\ker A^{\mathrm T}$ 中每个向量正交，记 $U=\operatorname{Im}A\subseteq\mathbb{R}^m$。分两步。

*第一步：$\ker A^{\mathrm T}=U^{\perp}$。*
- 「$\subseteq$」：若 $y\in\ker A^{\mathrm T}$，则对一切 $x$，$y^{\mathrm T}(Ax)=(A^{\mathrm T}y)^{\mathrm T}x=0$，故 $y\perp U$。
- 维数相等：由解空间维数定理 $\dim\ker A^{\mathrm T}=m-r(A^{\mathrm T})=m-r(A)$；又 $U^{\perp}$ 恰是以 $U$ 的一组基为行向量组的齐次方程组的解空间，由同一定理 $\dim U^{\perp}=m-\dim U=m-r(A)$。相等维数 + 包含关系 $\Longrightarrow$ 相等。

*第二步：$U^{\perp\perp}=U$。* $U\subseteq U^{\perp\perp}$ 显然；又 $\dim U^{\perp\perp}=m-\dim U^{\perp}=m-(m-r(A))=r(A)=\dim U$，故相等。

由第一、二步，$b\perp\ker A^{\mathrm T}=U^{\perp}$ 即 $b\in U^{\perp\perp}=U=\operatorname{Im}A$，故存在 $x$ 使 $Ax=b$。$\blacksquare$

> 这一步也可以写成纯秩形式：$b\in\operatorname{Im}A\iff r(A)=r(A,b)$，但「正交于 $\ker A^{\mathrm T}$」是无需初等变换的等价刻画，常用于理论推导。

### 考点出处
- 非齐次方程组有解判定 $r(A)=r(A,b)$；齐次方程组解空间维数 $n-r(A)$（教材「线性方程组」章）。
- 行秩 = 列秩、$r(A^{\mathrm T})=r(A)$（教材 §1.4）。
- 正交补与「解空间 = 系数行向量张成空间的正交补」（「$n$ 维向量」正交性部分）。

### 验算要点
```python
import sympy as sp
A=sp.Matrix([[1,1],[1,1]]); y=sp.Matrix([1,-1])     # ker A^T = span{(1,-1)}
for b in [sp.Matrix([1,2]), sp.Matrix([1,1])]:
    print(A.row_join(b).rank()-A.rank(), (y.T*b)[0])
```
实跑输出：$b=(1,2)^{\mathrm T}$ 时 $r(A,b)-r(A)=1$（无解）且 $y^{\mathrm T}b=-1\ne0$；$b=(1,1)^{\mathrm T}$ 时 $r(A,b)-r(A)=0$（有解）且 $y^{\mathrm T}b=0$。判据的两个方向同时得到验证。

---

# 五、特征值与特征向量

## 题 8（迹与行列式的特征值刻画，逆、伴随、转置的谱）

设 $A\in M_n(\mathbb{C})$，$f_A(\lambda)=|\lambda I-A|$，特征值按代数重数记为 $\lambda_1,\dots,\lambda_n$。证明：

(1) $\displaystyle\sum_{i=1}^{n}\lambda_i=\operatorname{tr}A$，$\displaystyle\prod_{i=1}^{n}\lambda_i=|A|$；且 $A$ 可逆 $\iff$ $0$ 不是 $A$ 的特征值；

(2) 若 $|A|\ne0$，则对 $\mu\ne0$
$$\det(\mu I-A^{-1})=\frac{(-1)^{n}\mu^{n}}{|A|}\,f_A\!\left(\frac{1}{\mu}\right),$$
从而 $A^{-1}$ 的特征值（按重数）恰为 $\lambda_1^{-1},\dots,\lambda_n^{-1}$；

(3) 若 $|A|\ne0$，则 $A^*$ 的特征值恰为 $|A|/\lambda_1,\dots,|A|/\lambda_n$，且 $A$ 与 $A^*$ 有共同的特征向量；

(4) $f_{A^{\mathrm T}}=f_A$。

### 参考证明

**(1)** 用 Leibniz 公式展开行列式：
$$f_A(\lambda)=\sum_{\sigma\in S_n}\operatorname{sgn}\sigma\prod_{i=1}^{n}\bigl(\lambda\delta_{i,\sigma(i)}-a_{i,\sigma(i)}\bigr).$$
若 $\sigma\ne\mathrm{id}$，则至少有两个 $i$ 使 $\sigma(i)\ne i$，从而乘积中非对角因子（不含 $\lambda$）至少两个，$\lambda$ 的次数 $\le n-2$。于是次数 $\ge n-1$ 的项只由 $\sigma=\mathrm{id}$ 贡献：
$$f_A(\lambda)=\prod_{i=1}^{n}(\lambda-a_{ii})+\bigl(\text{次数}\le n-2\ \text{的多项式}\bigr)
=\lambda^{n}-(\operatorname{tr}A)\lambda^{n-1}+\cdots .$$
另一方面由代数基本定理，$f_A$ 在 $\mathbb{C}$ 上分解为 $f_A(\lambda)=\prod_{i=1}^{n}(\lambda-\lambda_i)$，按 Vieta 公式其 $\lambda^{n-1}$ 系数为 $-\sum_i\lambda_i$，常数项为 $(-1)^n\prod_i\lambda_i$。比较系数得
$$\sum_{i=1}^{n}\lambda_i=\operatorname{tr}A,\qquad \prod_{i=1}^{n}\lambda_i=f_A(0)=|-A|=\frac{1}{(-1)^n}\cdot(-1)^n|A|=|A| .$$
最后一句：$A$ 可逆 $\iff|A|\ne0\iff\prod_i\lambda_i\ne0\iff$ 无零特征值。$\blacksquare$

**(2)** 因为 $|A|\ne0$ 时 $0$ 不是特征值。对 $\mu\ne0$，
$$\mu I-A^{-1}=A^{-1}(\mu A-I)=A^{-1}\cdot\mu\Bigl(A-\frac{1}{\mu}I\Bigr),$$
取行列式并用 $|A^{-1}|=|A|^{-1}$、$|cX|=c^n|X|$：
$$\det(\mu I-A^{-1})=|A|^{-1}\mu^{n}\Bigl|A-\frac{1}{\mu}I\Bigr|
=|A|^{-1}\mu^{n}(-1)^{n}\Bigl|\frac{1}{\mu}I-A\Bigr|
=\frac{(-1)^{n}\mu^{n}}{|A|}f_A\!\left(\frac{1}{\mu}\right).$$
右端是 $\mu$ 的多项式（通分后），故该等式对一切 $\mu$ 成立。于是 $\det(\mu I-A^{-1})=0\iff f_A(1/\mu)=0\iff 1/\mu\in\{\lambda_i\}\iff\mu\in\{\lambda_i^{-1}\}$；而两端同次且首项系数为 $\prod\lambda_i^{-1}$，按重数一致。$\blacksquare$

**(3)** 设 $A\xi=\lambda\xi$（$\xi\ne0$，$\lambda\ne0$）。由 (1) 题 2(1) 的 $A^*=|A|A^{-1}$，
$$A^*\xi=|A|A^{-1}\xi=\frac{|A|}{\lambda}\xi,$$
故 $|A|/\lambda$ 是 $A^*$ 的特征值、$\xi$ 是相应特征向量（特征向量公共）。由 (2) 已证 $A^{-1}$ 的谱为 $\{\lambda_i^{-1}\}$，数乘 $|A|$ 不改变特征向量、使特征值乘 $|A|$，故 $A^*$ 的谱恰为 $\{|A|/\lambda_i\}$。$\blacksquare$

**(4)** 由 $(\lambda I-A)^{\mathrm T}=\lambda I-A^{\mathrm T}$ 与「转置不改变行列式」，
$$f_{A^{\mathrm T}}(\lambda)=\det\bigl((\lambda I-A)^{\mathrm T}\bigr)=\det(\lambda I-A)=f_A(\lambda).\qquad\blacksquare$$

### 考点出处
- 特征多项式 $|\lambda I-A|$、特征值与特征向量的定义与求法，特征值的性质（教材 §5.1；MOOC 6.2 特征值和特征向量）。
- 相似矩阵有相同的特征多项式（教材 §5.2 定理 1）——(4) 也可由 $A^{\mathrm T}$ 与 $A$ 未必相似但特征多项式相同来对照记忆。
- 伴随矩阵 $A^*=|A|A^{-1}$（教材 §2.6）、转置不改变行列式（行列式性质）。

### 验算要点
```python
import sympy as sp
A=sp.Matrix([[2,1,1],[1,2,1],[1,1,2]])
print(A.eigenvals(), A.trace(), A.det())            # {4:1, 1:2}  6  4
print(A.inv().eigenvals())                          # {1/4:1, 1:2}
print(A.adjugate().det(), A.det()**2)               # 16 16
print(sp.expand(A.charpoly().as_expr()), sp.expand(A.T.charpoly().as_expr()))
```
实跑输出：特征值 $4,1,1$，迹 $6=4+1+1$，行列式 $4=4\cdot1\cdot1$；$A^{-1}$ 的特征值 $1/4,1,1$；$A^*$ 的特征值 $4/4,4/1,4/1=1,4,4$，且 $|A^*|=16=|A|^{2}$；$A$ 与 $A^{\mathrm T}$ 的特征多项式同为 $\lambda^3-6\lambda^2+9\lambda-4$。

---

## 题 9（$AB$ 与 $BA$ 的特征多项式相同）

设 $A,B\in M_n(\mathbb{C})$。证明
$$\det(\lambda I-AB)=\det(\lambda I-BA).$$
并给出推论。（可先证矩形版本：$A\in\mathbb{C}^{m\times n},\ B\in\mathbb{C}^{n\times m}$ 时 $\lambda^{n}\det(\lambda I_m-AB)=\lambda^{m}\det(\lambda I_n-BA)$。）

### 参考证明

设 $\lambda\ne0$，考虑 $(m+n)$ 阶分块矩阵 $\mathbf M=\begin{pmatrix}\lambda I_m&A\\ B&I_n\end{pmatrix}$，用两种方式作分块消元，两种乘子都是第三类分块初等矩阵（行列式为 $1$），故不改变行列式。

*方式一*：左乘 $\begin{pmatrix}I_m&-A\\ O&I_n\end{pmatrix}$（第 $1$ 块行减去 $A$ 倍第 $2$ 块行）：
$$\begin{pmatrix}I_m&-A\\O&I_n\end{pmatrix}\mathbf M=\begin{pmatrix}\lambda I_m-AB&O\\ B&I_n\end{pmatrix}
\Longrightarrow\quad |\mathbf M|=\det(\lambda I_m-AB)\cdot|I_n|=\det(\lambda I_m-AB).$$

*方式二*：左乘 $\begin{pmatrix}I_m&O\\ -\frac{1}{\lambda}B&I_n\end{pmatrix}$（第 $2$ 块行减去 $\frac{1}{\lambda}B$ 倍第 $1$ 块行）：
$$\begin{pmatrix}I_m&O\\-\frac{1}{\lambda}B&I_n\end{pmatrix}\mathbf M=\begin{pmatrix}\lambda I_m&A\\ O&I_n-\frac{1}{\lambda}BA\end{pmatrix}
\Longrightarrow\quad |\mathbf M|=\det(\lambda I_m)\cdot\det\Bigl(I_n-\frac{1}{\lambda}BA\Bigr)=\lambda^{m}\det\Bigl(I_n-\tfrac{1}{\lambda}BA\Bigr).$$

两式相等：
$$\det(\lambda I_m-AB)=\lambda^{m}\det\Bigl(I_n-\tfrac{1}{\lambda}BA\Bigr).$$
又 $\lambda^{n}\det\bigl(I_n-\tfrac1\lambda BA\bigr)=\det(\lambda I_n-BA)$（因 $\lambda I_n-BA=\lambda\bigl(I_n-\tfrac1\lambda BA\bigr)$，用 $|cX|=c^{n}|X|$），代入得
$$\lambda^{n}\det(\lambda I_m-AB)=\lambda^{m}\det(\lambda I_n-BA)\qquad(\lambda\ne0).$$
两端都是 $\lambda$ 的多项式，在无穷多点相等故恒等。当 $m=n$ 时约去 $\lambda^{n}$ 得 $\det(\lambda I-AB)=\det(\lambda I-BA)$（$\lambda\ne0$），再由多项式恒等延拓到 $\lambda=0$。$\blacksquare$

**推论**
1. $AB$ 与 $BA$ 有相同的特征值（按重数）、相同的迹、相同的行列式：取 $\lambda^{n-1}$ 与 $\lambda^0$ 的系数比较，得 $\operatorname{tr}(AB)=\operatorname{tr}(BA)$、$|AB|=|BA|$。
2. 矩形版本说明「$AB$ 与 $BA$ 的非零特征值（按重数）相同」，只是零特征值个数相差 $|m-n|$。

### 考点出处
- 分块矩阵乘法、第三类分块初等矩阵行列式为 $1$、分块三角阵行列式由对角块决定（MOOC 1.6 分块矩阵）。
- 特征多项式与特征值的性质；相似矩阵特征多项式相同（教材 §5.2 定理 1）作为对照——注意 $AB$ 与 $BA$ 一般并不相似，但特征多项式仍相同，这正是本题的价值。
- 行列式的数乘性质、多项式恒等延拓。

### 验算要点
```python
import sympy as sp
la=sp.symbols('lambda')
A=sp.Matrix([[1,2],[3,4]]); B=sp.Matrix([[0,1],[1,0]])
print(sp.expand((la*sp.eye(2)-A*B).det()), sp.expand((la*sp.eye(2)-B*A).det()))
print((A*B).trace(),(B*A).trace(),(A*B).det(),(B*A).det())
Ar=sp.Matrix([[1,2,3],[0,1,1]]); Br=sp.Matrix([[1,0],[2,1],[0,1]])
print(sp.expand(la**3*(la*sp.eye(2)-Ar*Br).det()-la**2*(la*sp.eye(3)-Br*Ar).det()))
```
实跑输出：两者特征多项式同为 $\lambda^2-5\lambda+2$；$\operatorname{tr}$ 同为 $5$、$\det$ 同为 $2$；矩形版本（$m=2,n=3$）差式为 $0$，即 $\lambda^3\det(\lambda I_2-AB)=\lambda^2\det(\lambda I_3-BA)=\lambda^5-7\lambda^4$。

---

## 题 10（秩 $1$ 矩阵的结构、谱与可对角化判别）

设 $A\in M_n(\mathbb{C})$，$n\ge2$。证明：

(1) $r(A)=1\iff$ 存在非零列向量 $\alpha\in\mathbb{C}^{n}$ 与非零列向量 $\beta\in\mathbb{C}^{n}$ 使 $A=\alpha\beta^{\mathrm T}$；

(2) 若 $A=\alpha\beta^{\mathrm T}$ 且 $r(A)=1$，记 $\mu=\beta^{\mathrm T}\alpha$，则 $A$ 的特征值恰为 $\mu,0,\dots,0$（$0$ 的代数重数为 $n-1$），且 $\mu=\operatorname{tr}A$；

(3) 在上述记号下，$A$ 可对角化 $\iff\mu\ne0$；当 $\mu\ne0$ 时 $A$ 相似于 $\operatorname{diag}(\mu,0,\dots,0)$；当 $\mu=0$ 时 $A^2=O$ 且 $A$ 不可对角化。

### 参考证明

**(1)** 「$\Leftarrow$」：$A=\alpha\beta^{\mathrm T}$ 的第 $j$ 列为 $\beta_j\alpha$，故 $\operatorname{Im}A\subseteq\langle\alpha\rangle$，$r(A)\le1$；又 $\beta\ne0$，取 $\beta_j\ne0$，则第 $j$ 列 $\beta_j\alpha\ne0$，故 $A\ne O$，$r(A)\ge1$。故 $r(A)=1$。

「$\Rightarrow$」：$r(A)=1$ 说明 $\dim\operatorname{Im}A=1$，取 $\alpha\ne0$ 张成列空间，则每个列向量 $A_{*j}=c_j\alpha$。令 $\beta=(c_1,\dots,c_n)^{\mathrm T}$，则 $A=(c_1\alpha,\dots,c_n\alpha)=\alpha\beta^{\mathrm T}$。若 $\beta=0$ 则 $A=O$，与 $r(A)=1$ 矛盾，故 $\beta\ne0$。$\blacksquare$

**(2)** 先看 $\mu\ne0$ 的情形。
- $A\alpha=\alpha\beta^{\mathrm T}\alpha=\mu\alpha$，$\alpha\ne0$，故 $\mu$ 是特征值，$\alpha$ 为特征向量；
- 由秩–零化度（解空间维数定理），$\dim\ker A=n-r(A)=n-1$，取 $\ker A$ 的一组基 $\xi_1,\dots,\xi_{n-1}$，它们都是属于特征值 $0$ 的特征向量；
- $\alpha\notin\ker A$（因 $A\alpha=\mu\alpha\ne0$），故 $\ker A\cap\langle\alpha\rangle=\{0\}$，于是
$$\mathbb{C}^{n}=\ker A\oplus\langle\alpha\rangle,\qquad \dim=n-1+1=n,$$
即 $\xi_1,\dots,\xi_{n-1},\alpha$ 构成 $\mathbb{C}^n$ 的一组基且全为特征向量。因此
$$f_A(\lambda)=\lambda^{n-1}(\lambda-\mu).$$

再看 $\mu=0$ 的情形：此时
$$A^2=\alpha\beta^{\mathrm T}\alpha\beta^{\mathrm T}=\mu\,\alpha\beta^{\mathrm T}=O .$$
若 $\lambda$ 为特征值、$\xi\ne0$ 为相应特征向量，则 $0=A^2\xi=\lambda^2\xi$，故 $\lambda=0$。又 $A\ne O$ 故 $\dim\ker A=n-1\ge1$，$0$ 确为特征值。于是 $f_A(\lambda)=\lambda^{n}=$ $\lambda^{n-1}(\lambda-\mu)$，与上式统一。

最后 $\operatorname{tr}A=\operatorname{tr}(\alpha\beta^{\mathrm T})=\beta^{\mathrm T}\alpha=\mu$（用 $\operatorname{tr}(XY)=\operatorname{tr}(YX)$，或直接由 (1) 与题 8(1) 的迹公式核对：$\mu+0+\cdots+0=\operatorname{tr}A$）。$\blacksquare$

**(3)** 若 $\mu\ne0$，由 (2) 中的基 $\xi_1,\dots,\xi_{n-1},\alpha$ 取 $P=(\xi_1,\dots,\xi_{n-1},\alpha)$，则 $P$ 可逆且
$$P^{-1}AP=\operatorname{diag}(0,\dots,0,\mu),$$
故 $A$ 可对角化。

若 $\mu=0$：设 $A$ 可对角化，即存在可逆 $P$ 使 $P^{-1}AP=\Lambda$ 为对角阵。由 (2) $\Lambda$ 的对角元（$A$ 的全部特征值）都是 $0$，故 $\Lambda=O$，从而 $A=P\Lambda P^{-1}=O$，与 $r(A)=1$ 矛盾。故 $A$ 不可对角化。$\blacksquare$

### 考点出处
- 特征值与特征向量的定义、由 $|\lambda I-A|=0$ 求特征值、把特征值代回 $(\lambda I-A)x=0$ 求特征向量（教材 §5.1；MOOC 6.2）。
- 矩阵与对角矩阵相似的条件（教材 §5.2 相似矩阵）；「$A$ 可对角化 $\iff$ 有 $n$ 个线性无关的特征向量」。
- 齐次方程组基础解系维数 $n-r(A)$（线性方程组章）；$\operatorname{tr}(XY)=\operatorname{tr}(YX)$、$r(AB)\le\min\{r(A),r(B)\}$。

### 验算要点
```python
import sympy as sp
al=sp.Matrix([1,2,3])
for be in [sp.Matrix([1,1,1]), sp.Matrix([1,1,-1])]:
    M=al*be.T; print((be.T*al)[0], M.rank(), M.eigenvals(), sp.simplify(M*M).tolist(), M.is_diagonalizable())
M=al*sp.Matrix([1,1,1]).T; P,J=M.diagonalize()
print(P.tolist(), J.tolist(), sp.simplify(P.inv()*M*P)==J)
```
实跑输出：$\beta=(1,1,1)^{\mathrm T}$ 时 $\mu=6$，$r=1$，特征值 $\{6:1,\ 0:2\}$，$A^2=6A\ne O$，可对角化，且
$$P=\begin{pmatrix}-1&-1&1\\ 1&0&2\\ 0&1&3\end{pmatrix},\qquad P^{-1}MP=\operatorname{diag}(0,0,6);$$
$\beta=(1,1,-1)^{\mathrm T}$ 时 $\mu=0$，$A^2=O$，特征值 $\{0:3\}$，`is_diagonalizable()` 返回 `False`。

---

## 附：本组题的结构与自检

| 编号 | 模块 | 题型内核 | 主要工具 |
|---|---|---|---|
| 1 | 行列式 | 范德蒙德 + 克莱姆的结构性应用 | 按列展开、提公因子、Cramer |
| 2 | 矩阵 | 伴随矩阵的秩与行列式 | $AA^*=|A|I$、$\operatorname{Im}A^*\subseteq\ker A$、摄动延拓 |
| 3 | 矩阵 | 分块行列式 $|AD-CB|$ | 分块初等矩阵、多项式恒等 |
| 4 | 向量 | 过渡矩阵与秩的不变性 | 基下表示唯一、极大无关组 |
| 5 | 向量 | Gram 矩阵与施密特正交化 | 内积、$G=R^{\mathrm T}R$ |
| 6 | 方程组 | $r(A^{\mathrm T}A)=r(A)$、正规方程 | 解空间维数、$\|Ax\|^2$ |
| 7 | 方程组 | 相容性的对偶判据 | 正交补、行秩=列秩 |
| 8 | 特征值 | 迹/行列式、逆与伴随与转置的谱 | Leibniz 展开、Vieta |
| 9 | 特征值 | $AB$ 与 $BA$ 特征多项式相同 | 分块消元（两种方式算同一行列式）|
| 10 | 特征值 | 秩 1 矩阵的谱与可对角化 | $\ker A\oplus\langle\alpha\rangle$、$A^2=O$ |

三处最容易踩的坑，也是我刻意设进去的「难点」：题 3 中 $A$ 奇异时不能写 $A^{-1}$（必须走多项式延拓，而且右端是 $AD-CB$ 不是 $AD-BC$，我的反例显示 $|\mathbf M|=-10$ 而 $|AD-CB|=2$）；题 8 中 $|A|=0$ 时 $A^*$ 的谱公式要单独处理（用题 2 的秩三分结论）；题 10 中 $\mu=0$ 时「$A^2=O$ 但 $A\ne O$」正是不可对角化的判据，不能靠「特征值全为 0」直接下结论。

---

## 附：compass 判真复核结论

- 本地独立复算共 **45 项全部通过**：题 1 符号范德蒙德行列式与插值恒等式（n=2,3,4,5）、题 2 伴随矩阵恒等式与秩三分、题 3 交换条件反例（$AC-CA\ne O$、分块行列式 $-10$ vs $|AD-CB|=2$）与正例、题 4 过渡矩阵秩不变性、题 5 Gram 行列式、题 6 正规方程与正定性、题 7 相容性对偶判据、题 8 迹／行列式／逆与伴随的谱、题 9 $AB$ 与 $BA$ 特征多项式（含矩形版）、题 10 秩 1 矩阵谱与 $A^2=O$ 不可对角化。
- 使用建议（保留命题方原注）：先做 2、6、8（判定与恒等式类，易在步骤完整性丢分），再做 1、3、9（长推导），最后 4、5、7、10（结构理解型）。
- 沉淀位置：`interop/kb/线代证明题-特征值及以前-compass.md`、`interop/kb/线代期末-特征值及以前-课程依据.md`；判真脚本与原始派单记录见 `interop/compass/generation/` 与 `interop/deeptutor/inbox/`。
