# The Fricke fixed point and quasimodularity of the first-drop Lambert series

The derivative of the actual parity Lambert series at the level-31 Fricke fixed point gives an exact test for the first drop. A symmetrized difference is zero everywhere if the benchmark holds, and is strictly increasing over the entire imaginary axis after any drop. Its slope at the fixed point determines every individual parity. At the cusp zero the same series also distinguishes the benchmark from every finite-depth quasimodular alternative.

For a monic irreducible integer polynomial $P$ of a nontorsion unit, let $P^{[n]}$ raise its roots to the $n$th power, with multiplicity, and let $G_n$ be the minimum of $2^{\deg P}$ times the sum of the absolute coefficients of $P^{[n]}$. Define

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad
 S=\{m\ge1:c_m=1\},\qquad
 L(z)=\frac54+\sum_{m\in S}m\frac{q^m}{1-q^m},\quad q=e^{2\pi iz}.
~~~

A first drop means a strict improvement on the degree-ten Lehmer polynomial at a dyadic width at least 64. The score calculation gives $c_1=1$ and $S\subseteq\{m:31\nmid m\}$. Without a drop equality holds. After a drop, if $M$ is the first missing positive integer prime to 31, then $S\subset[1,bM)$ with $b=(17/6)^{1/6}<6/5$. The support is finite in this case. [Parity of the minimum](a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization) · [Transition interval](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

## The Fricke difference at every height

Write $a=2\pi/\sqrt{31}$ and $\mathcal L(s)=L(is/\sqrt{31})$ for $s>0$. The Fricke involution interchanges $s$ and $1/s$. Put

~~~math
          F(s)=s\mathcal L(s)-s^{-1}\mathcal L(1/s),\qquad
          h(v)=\frac v{e^v-1},\qquad T=\{m\ge1:31\nmid m,\ c_m=0\}.
~~~

For all $s>0$ the difference has the following expansion.

~~~math
                F(s)=\frac1a\sum_{m\in T}
                       \bigl(h(am/s)-h(ams)\bigr).                      \tag{1}
~~~

Indeed the full benchmark $E=(31E_2(31z)-E_2(z))/24$ has the same constant and includes every index prime to 31. The transformation law of $E_2$ gives $E(i/(\sqrt{31}s))=s^2 E(is/\sqrt{31})$. Subtract the summands missing from $L$ and write them in terms of $h$ to obtain (1). The series and its first derivative converge normally on compact intervals of positive $s$, by exponential decay. [Fricke normalization](a-fricke-transformation-error-for-the-logarithms-of-the-graeffe-minima.md#the-modular-form-and-the-sign-of-the-error) · [Zagier on the transformation of the weight-two Eisenstein series](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20)

The derivative $h'(v)$ is strictly negative for $v>0$, since $1-e^{-v}<v$. Thus, if even one index is missing, each summand in (1) has positive derivative at every $s>0$. In particular $F(1/s)=-F(s)$, and $F(s)$ has the strict sign of $s-1$. On $s\ge1$ the difference $s^2\mathcal L(s)-\mathcal L(1/s)=sF(s)$ is also strictly increasing. At the benchmark both differences vanish identically. In the finite case the two ends of the Lambert sum give

~~~math
                F(s)=\tfrac54s-|S|/a+O_S(1/s)
                \qquad(s\longrightarrow\infty).
~~~

Thus equality at any single height $s\ne1$ characterizes the benchmark.

## The slope recovers every missing coefficient

Set $q_0=e^{-a}$ and define

~~~math
 w_m=-m h'(am)
     =m q_0^m\frac{am-1+q_0^m}{(1-q_0^m)^2}.
~~~

Differentiation of (1) at $s=1$ gives

~~~math
 \tfrac12 F'(1)=\mathcal L(1)+\mathcal L'(1)=\sum_{m\in T}w_m,
 \qquad
 \tfrac54-\tfrac12F'(1)=\sum_{m\in S}w_m .                             \tag{2}
~~~

For the full benchmark the constant contributes $5/4$ to $\mathcal L(1)+\mathcal L'(1)$ while the Lambert terms contribute $-w_m$. Fricke reciprocity therefore gives $\sum_{31\nmid m}w_m=5/4$ and proves the second identity. In particular a vanishing slope at the fixed point characterizes the benchmark.

For every $m\ge5$ the weight $w_m$ exceeds the sum of **all** subsequent weights, including multiples of 31. Indeed $a>\ln3>1$, $q_0<1/3$, and

~~~math
 \frac{w_{m+1}}{w_m}
 <q_0\left(1+\frac1m\right)\left(1+\frac a{am-1}\right)
 \le q_0\frac{m+1}{m-1}\le\tfrac32 q_0<\tfrac12.                     \tag{3}
~~~

The first inequality uses $q_0^{m+1}<q_0^m$ and $(1-q_0^m)^2<(1-q_0^{m+1})^2$. A geometric series gives the tail bound. If the first missing $M$ is at least five, it gives $w_M\le F'(1)/2\le w_M/(1-3q_0/2)$. In particular $F'(1)\asymp M^2e^{-aM}$, with absolute implied constants.

To recover $S$ directly from (2), start with the active sum on the right of its second identity and subtract $w_1$ since $c_1=1$. At $m=2,3,4$, reached in order, the first missing parity would imply $S\subset[1,bm)\subset[1,m+1)$, so the entire remaining active sum would be zero. A positive remainder therefore forces that bit to be one. After this prefix, determine $c_m$ by whether the remaining active sum is at least $w_m$, and subtract $w_m$ exactly when it is. Inequality (3) proves each decision. This reconstruction uses an exact real value of the slope. A finite-precision value alone cannot detect arbitrarily late drops.

## The cusp expansion excludes every finite depth after a drop

More generally, $L$ belongs to the space of finite sums of weakly holomorphic quasimodular forms of finite depth and integral weights on congruence subgroups if and only if there is no drop. In the benchmark case $L=E$ already has weight two and depth zero.

Suppose $S$ is finite, and write $t=2\pi y$ and $A_i=\sum_{m\in S}m^i$. At the cusp zero the convergent Laurent expansion for $0<|t|<2\pi/\max S$ is

~~~math
              L(iy)=\frac{|S|}{t}+\frac54-\frac{A_1}{2}
                   +\sum_{k\ge1}\frac{B_{2k}A_{2k}}{(2k)!}t^{2k-1}.
                                                                         \tag{4}
~~~

Every positive odd power occurs. Indeed $A_{2k}\ge1$, and the even Bernoulli numbers are nonzero by their formula in terms of $\zeta(2k)$.

For comparison, at a rational cusp a finite-depth quasimodular form with at most poles in its coefficient expansions has only finitely many algebraic powers in its radial asymptotic expansion once exponential terms of growth are absent. To see this at zero, let $\widehat f$ denote its almost-holomorphic modular completion of weight $k$. Transform it by $z\mapsto-1/z$. The resulting completion has the form $\sum_{r=0}^d g_r(w)(w-\bar w)^{-r}$, where each $g_r$ has a Fourier series at infinity in the parameter of that cusp and only finitely many negative terms. Inverting again and taking the holomorphic part gives

~~~math
                     f(iy)=\sum_{r=0}^d(-iy)^{r-k}g_r(i/y).
~~~

Indeed the transformed factor $z\bar z/(z-\bar z)=z^2/(z-\bar z)-z$ contributes $(-z)^r$ to the holomorphic part. The constant Fourier terms of the $g_r$ yield a finite Laurent polynomial in $y$. Their positive terms are $O(y^{-C}e^{-c/y})$ for some $c>0$ and $C$. Each negative mode gives a Laurent polynomial times a growing exponential. For a finite sum of weights and levels take a common cusp width and combine equal exponential rates. If the total is $O(1/y)$, the Laurent polynomial multiplying the largest growing exponential must vanish. Removing the finitely many such modes leaves a finite Laurent polynomial plus an exponentially small error. The same argument allows finite-order characters by passage to a common finite-index subgroup. [Kaneko and Zagier on quasimodular forms and their almost-holomorphic completions, §1](https://people.mpim-bonn.mpg.de/zagier/files/progmath/129/165/fulltext.pdf#page=2)

Expansion (4) grows only as $1/y$, but it has a nonzero coefficient past every proposed last algebraic power. It therefore excludes all these quasimodular possibilities after a drop. An independent proof of finite-depth quasimodularity for the actual $L$, or equality in (1) away from the fixed point, would establish the sharp benchmark.
