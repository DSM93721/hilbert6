# 记忆–耗散猜想的自检：两处必须修正

把 \(|K(t,s)|\lesssim\exp(-\int\lambda(f)ds)\) 在近平衡（\(\lambda\ge\lambda_0\)）情形还原成已知结果时，暴露出两处错误。这是真正的自检结果，不是重复。

## 修正 1：(REC) 的归一化是 \(\mathcal O(\rho)\)，不是 \(\mathcal O(\rho^2\varepsilon^\theta)\)

碰撞计数测度 \(\Xi_\varepsilon\) 的一阶矩密度是碰撞率
\[
m_1(u)=\mathbb E\mathcal C(u)\sim\alpha\rho.
\]
二阶阶乘矩密度（对角外）\(m_2(u,v)=\mathbb E[\mathcal C(u)\mathcal C(v)]\)。于是连接项就是碰撞率的协方差：
\[
m_2(u,v)-m_1(u)m_1(v)=\operatorname{Cov}\big(\mathcal C(u),\mathcal C(v)\big).
\]
而 \(\mathcal C\) 是 \(\sim\rho^2\) 个粒子对的求和泛函，其方差是**低一阶**：
\[
\operatorname{Var}\mathcal C(u)
=\underbrace{(\text{同一对})}_{O(\rho)}
+\underbrace{(\text{共享一粒子})}_{O(\rho)}
+\underbrace{(\text{四粒子连接/recollision})}_{O(\rho^2\varepsilon^\theta)},
\]
故
\[
\operatorname{Cov}(\mathcal C(u),\mathcal C(v))=\mathcal O(\rho)
\quad(\text{对 }u,v\text{ 一致}).
\]

因此正确的 (REC) 是
\[
\sup_{u,v}\frac{|m_2(u,v)-m_1(u)m_1(v)|}{\rho_\varepsilon}\le C,
\tag{REC'}
\]
即碰撞计数过程是**渐近 Poisson/Gauss** 的（二阶累积量 \(O(\rho)\)）。此前写 \(O(\rho^2\varepsilon^\theta)\) 多乘了一个 \(\rho\)，是归一化错误。用它做紧性：
\[
\frac{\operatorname{Var}M_{[s,s+\delta]}}{\rho^2}
\le\frac{EM}{\rho^2}+\frac{\iint_{[s,s+\delta]^2}\operatorname{Cov}(\mathcal C,\mathcal C)}{\rho^2}
=O\!\Big(\frac\delta\rho+\frac{\rho\delta^2}{\rho^2}\Big)
=O\!\Big(\frac{\delta+\delta^2}{\rho}\Big)\to0.
\]
这才是我们真正需要的界。

## 修正 2：近平衡谱隙只覆盖动力学模式，流体力学模式代数衰减

近麦克斯韦时线性化算子 \(\mathcal L_M\) 的谱隙 \(\lambda_0\) 只在**五守恒量之外**成立。守恒量（密度/速度/温度）对应流体力学模式，其两时刻关联由扩散方程控制，衰减为
\[
\gamma_{\mathrm{hyd}}(\tau)\sim \tau^{-d/2}.
\]
所以
\[
|K(t,s)|\le C e^{-\lambda_0(t-s)}
\]
对流体力学模式**不成立**。正确形式是
\[
K(t,s)=K_{\mathrm{kin}}(t,s)+K_{\mathrm{hyd}}(t,s),\qquad
|K_{\mathrm{kin}}|\lesssim e^{-\lambda_0(t-s)},\quad
|K_{\mathrm{hyd}}|\lesssim (1+t-s)^{-d/2}.
\]

**推论（2D 长时尾）**：\(d=2\) 时 \(K_{\mathrm{hyd}}\sim(1+\tau)^{-1}\) 不可积，故全局方差
\[
\operatorname{Var}M_{[0,T]}\sim\rho\,T\log T
\]
有对数修正——这与经典的 2D 长时尾一致。因此在 2D，不能指望 \(\int_0^\infty\gamma(\tau)d\tau<\infty\)，只能要**局部（短窗）**\(O(\rho)\) 与每个窗口的协方差一致有界。

## 修正后的猜想

记忆–耗散猜想应改成**局部、时变有效率**形式：
\[
\operatorname{Cov}\big(\mathcal C(t),\mathcal C(s)\big)
\le C\rho\,
\Big[e^{-\lambda_0(t-s)}
+(1+t-s)^{-d/2}
\Big]
\quad(\text{平衡/近平衡}),
\]
一般非平衡时把常值 \(\lambda_0\) 与 \(d/2\) 换成沿轨线 \(f(r)\) 的时变有效率。紧性只需短窗版本：\(\operatorname{Cov}(\mathcal C,\mathcal C)\le C\rho\) 一致，就足以给 \(\operatorname{Var}M_{[s,s+\delta]}/\rho^2=o(1)\)。

## 结论

自检否证了两处：\(\rho^2\varepsilon^\theta\) 的归一化错（应为 \(O(\rho)\)），以及“谱隙⇒全局指数衰减”（应叠加流体力学代数尾，2D 不可积）。修正后的目标是 (REC')：碰撞计数过程二阶累积量 \(O(\rho)\) 一致，近平衡已由平衡长时协方差 (2012.03813) 给出，一般非平衡长时仍是开放步。
