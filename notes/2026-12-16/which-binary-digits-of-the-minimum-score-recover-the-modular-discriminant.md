# Which binary digits of the minimum score recover the modular discriminant?

For the minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[n]}$ have the $n$th powers of its roots, with multiplicity, and let $L$ sum absolute values of coefficients. Write
~~~math
 C_n(P)=2^{\deg P}L(P^{[n]}),\qquad G_n=\min_P C_n(P),\qquad
 \mu=\inf_P M(P).
~~~
Let $P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ be the degree-ten benchmark, $T_n=C_n(P_0)$ and $\lambda=M(P_0)$. At **every integer width** $n\ge4096$,
~~~math
                  G_n=T_n\quad\Longleftrightarrow\quad 2^{21}\nmid G_n.       \tag{1}
~~~
The earlier parity test recovered equality only at indices prime to 31. Formula (1) also deals with the multiples of 31. Its proof below uses the roots of the single benchmark polynomial at two. [Level-31 parity test and the bounded-degree comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

Index these ordinary widths by $n=m+4095$, so that $m=1$ is the first width covered by (1). For an integer $B\ge0$, form the series directly from the scores,
~~~math
 b_B(m)=\mathbf1_{v_2(G_{m+4095})\le B},\qquad
 F_B(q)=q\prod_{m\ge1}(1-q^m)^{24b_B(m)},\qquad
 \Delta(q)=q\prod_{m\ge1}(1-q^m)^{24}.
~~~
Here $\Delta$ is the normalized cusp form of weight twelve on the full modular group, with $q=e^{2\pi i z}$. Then $F_{20}=\Delta$ precisely when the benchmark is optimal. If a unit has smaller measure, $F_{20}$ is a polynomial. In that case let $M$ be the first index with $G_{M+4095}<T_{M+4095}$. Over the integers the first term of $F_{20}-\Delta$ is $24q^{M+1}$. Over $\mathbb F_2$ its first term is $q^{8M+1}$. Both follow by dividing the two products and expanding the first missing factor. In characteristic two its inverse is $(1-q^{8M})^{-3}$. The arithmetic alternatives follow from (1) and the score bounds
~~~math
                    2^d M(P)^n\le C_n(P)\le4^d M(P)^n.
~~~
One smaller unit eventually beats the benchmark at every width. Conversely a strict winner at a width covered by (1) has smaller measure by the degree comparison below. [Discriminant transformation and product](https://dlmf.nist.gov/27.14.vi) · [Score comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

In particular modularity of $F_{20}$ at any finite level would suffice. To see this, suppose a finite-product branch were a modular form of integral weight $k$ for a finite-index subgroup, with trivial or finite-order character. Pass to the kernel of the character. The subgroup contains the matrices with rows $(1,0),(c,1)$ for every positive multiple $c$ of some integer. At $z=iy$ as $y\to\infty$, the transformed value would equal $(ciy+1)^k F_{20}(e^{-2\pi y})\to0$. Its nome tends to $e^{2\pi i/c}$. A nonzero polynomial in the nome cannot vanish at all these distinct roots of unity.

## The benchmark on multiples of 31

The reduction of $P_0$ at two is the product of two distinct irreducible quintics with roots of order 31. Thus if $31\nmid n$, $P_0^{[n]}(1)$ and $L(P_0^{[n]})$ are odd. If $n=31t$, write $\gamma=\alpha^{31}$ for each benchmark root $\alpha$. The simple residual roots lift in a finite unramified extension of $\mathbb Q_2$, and all $\gamma$ belong to $1+2\mathcal O$ there. The roots come in five reciprocal pairs. For each pair write $\delta_t=\gamma^t+\gamma^{-t}-2$. Its factor in $P_0^{[31t]}$ is $(X-1)^2-\delta_t X$. [Residual factorization](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

For odd $t$ we have $\delta_t\equiv\delta_1\pmod{32}$. Indeed their difference is $(\gamma^t-\gamma)(1-\gamma^{-t-1})$. Of $t-1,t+1$, both are even and one is divisible by four. For $\gamma\in1+2\mathcal O$, squaring gives $v_2(\gamma^a-1)\ge1+v_2(a)$ for $a\ne0$. The case $t=1$ is immediate.

For even $t=2v$ write $\delta_v=4z_i$ in each pair, using $\delta_v=(\gamma^v-1)^2/\gamma^v$. Then $\delta_{2v}=16(z_i^2+z_i)$. The sum $\sum_i z_i$ is rational and 2-adically integral, by the trace formula for the sum of the five pairs. Modulo two,
~~~math
                \sum_i(z_i^2+z_i)\equiv(\sum_i z_i)^2+\sum_i z_i=0.
~~~
Terms involving two or more $\delta_{2v}$ vanish modulo 32. Multiplying the five quadratic factors now gives just two possibilities,
~~~math
  P_0^{[31t]}\equiv
    \begin{cases}
       P_0^{[31]} & t\ \text{odd},\\
       (X-1)^{10} & t\ \text{even}
    \end{cases}
    \pmod {32}.
~~~
The descending coefficients of the first polynomial through its center are $(1,-154,93,-280,-94,-156)$, and the others follow by reciprocity. For an exact check, set $s_i=[z^i](-zP'_0(z)/P_0(z))$. Newton's formula $j c_j=-\sum_{h=1}^j s_{31h}c_{j-h}$, starting with $c_0=1$, gives this row. In particular $P_0^{[31]}(-1)=1024$. More generally $V=P_0^{[31t]}(-1)$ always has $v_2(V)=10$. For odd $t$ each $(1+\gamma^t)/(1+\gamma)$ is a 2-adic unit by the finite alternating sum. For even $t$ each $1+\gamma^t$ is two modulo four.

Write $c_0,\ldots,c_5$ for the descending half of $P_0^{[31t]}$. When $31t\ge4096$, $c_1<0$ since the trace is at least $\lambda^{31t}+\lambda^{-31t}-8>0$. Starting with the alternating evaluation $V$, passing to the actual coefficient length subtracts twice a subset sum of
~~~math
             w_1=2c_2,\qquad w_2=-2c_3,\qquad w_3=2c_4,\qquad w_4=-c_5.
~~~
The two polynomial residues give $w_1\equiv2\pmod4$, $w_2\equiv48\pmod{64}$ and $w_3\equiv w_4\equiv4\pmod8$. They also give $1-c_1+c_2-c_3\equiv16\pmod{32}$, so $w_3+w_4=V-2(1-c_1+c_2-c_3)\equiv32\pmod{64}$. A sum divisible by 64 must omit $w_1$ and must take both or neither of $w_3,w_4$. Neither 32, 48 nor their sum vanishes modulo 64. Thus only the empty subset sum can be divisible by 64. The length has valuation at most six for a nonempty subset and exactly ten for the empty subset. In particular $v_2(T_n)\le20$ for every $n\ge4096$.

The bound 20 is attained by benchmark scores at arbitrarily large widths. On an unbounded sequence of multiples of 31 all four unit-circle conjugate pairs return simultaneously to the open right half-plane, by recurrence of a rotation on a compact torus. Each reciprocal quadratic then has alternating coefficient signs, as does their product with the positive real reciprocal pair. The length equals $V$ at these widths.

Finally, a strict winner at $n\ge4096$ has degree at least 20 by the bounded-degree comparison. Such a winner has measure strictly below the degree-ten benchmark and is stable under every power, by the half-degree norm argument. The certified low-measure census through degree 55 excludes it there, so its score is divisible by $2^{56}$. This proves (1). [Census, power stability and ordinary-width comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

## How close to the discriminant suffices at an unknown degree

Allow any precision $B$. Measure the error all the way to the unit circle by
~~~math
       E_B=\sup_{t>0}t\log\frac{F_B(e^{-t})}{\Delta(e^{-t})}.
~~~
The logarithm of the quotient has nonnegative Taylor coefficients and vanishes at zero. Its value at $e^{-t}$ is therefore also the maximum absolute value of that logarithm on the circle of radius $e^{-t}$. The two alternatives are
~~~math
 \begin{aligned}
  \mu\ \text{unattained}:&\qquad E_B=4\pi^2\quad\text{for every finite }B,\\
  \mu\ \text{attained}:&\qquad E_B=O(1/B)\quad(B\longrightarrow\infty).
 \end{aligned}                                                        \tag{2}
~~~
The implied constant may depend on an attaining polynomial. In particular **any independently proved strict inequality $E_B<4\pi^2$ at one finite $B$ forces attainment in degree at most $B$**, hence a positive gap. The degree bound follows because infinitely many retained indices have winning degree at most $v_2(G_{m+4095})\le B$. Their measures tend to $\mu$, and bounded degree and bounded measure give a finite list of integral polynomials. At $B=20$ the two possible errors are exactly zero and $4\pi^2$ by (1).

Here are the counting details of (2). Put $K(u)=-\log(1-e^{-u})$ for $u>0$. It is decreasing and $\int_0^\infty K(u)\,du=\sum_{j\ge1}j^{-2}=\pi^2/6$. Hence $24t\sum_{m\ge1}K(mt)\le4\pi^2$, with equality in the limit $t\downarrow0$. The logarithmic error uses just the omitted indices. If only finitely many are retained, their contribution after multiplication by $t$ tends to zero. For unattained $\mu$ the least winning degrees tend to infinity, by the same finite-list argument and $G_n^{1/n}\to\mu$. Thus every fixed $B$ retains only finitely many indices.

Suppose instead that $P_*$ of degree $D$ attains $\mu$. All winners have degree at most $2D$ by comparison with $C_n(P_*)\le4^D\mu^n$. Their measures are uniformly bounded by the score inequalities. They therefore belong to one finite family. For each member $P$ take the companion matrix $A\in\mathrm{GL}_d(\mathbb Z)$. Every coefficient of $P^{[n]}$ is, up to sign, a trace of an exterior power of $A^n$. Its length is one of the finitely many signed sums of these coefficients. Include the prefactor $2^d$ in each signed sum.

Choose an integer $h$ with $A^h\equiv I\pmod4$ simultaneously for the finite family. On each progression $n=r+hj$ the matrix $A^r\exp(j\log A^h)$ interpolates $A^n$ by convergent 2-adic power series on $\mathbb Z_2$. The factor four ensures convergence on a disk of radius greater than one. Consequently each signed sum on this progression extends to an analytic function $f(j)$. Discard identically zero functions on the progression since the actual score is positive. Every remaining function has finitely many zeros in $\mathbb Z_2$. Near a zero $a$ of multiplicity $k$ it is $(j-a)^k$ times a function of constant nonzero absolute value. Off such neighborhoods its valuation is bounded by compactness. These are the usual interpolation and isolated-zero arguments for unit recurrence sequences. [Bacik, Ouaknine, Purser and Worrell, §2.3](https://arxiv.org/abs/2504.14413)

It follows that there are constants $C,K_0>0$ for the finite family such that, for every $B\ge1$ and $X\ge1$, the number $A_B(X)$ of omitted indices $m\le X$ satisfies
~~~math
                 A_B(X)\le C(1+2^{-B/K_0}X).
~~~
Indeed $v_2(f(j))>B$ requires membership in one of a bounded number of residue classes of modulus at least a constant times $2^{B/K_0}$, with $K_0$ at least the largest zero multiplicity. Each such class contributes at most one plus its interval length divided by its modulus. Increasing $C$ covers small $B$. The argument allows the winning polynomial and signs to change at every width.

The benchmark gives $v_2(G_{m+4095})\le\log_2 G_{m+4095}\le20+(m+4095)\log_2\lambda$. Thus an omission requires $m\gg B$ for large $B$. The preceding estimate now gives $A_B(X)\ll X/B$ for all $X$. By partial summation against the positive decreasing kernel $K(mt)$, the omitted sum is $O(1/B)$ times the full integral bound, uniformly in $t$. This proves (2).

Coefficientwise convergence $F_B\to\Delta$ on each fixed prefix holds in both cases. A proof of a strict bound below $4\pi^2$ for the actual scores at any fixed precision remains open. This criterion asks for attainment, a stronger conclusion than a positive infimum on its own.

## A precision and an explicit margin from an attaining degree

There is also an elementary quantitative converse. If some degree-$D$ unit attains $\mu$, then
~~~math
                       E_{4D}\le 4\pi^2-\frac{1}{10000h4^s}.             \tag{3}
~~~
Here $h=2|\mathrm{GL}_{2D}(\mathbb Z/4\mathbb Z)|$. One may take $s$ to be the sum of the degrees of all monic integral unit polynomials of degrees $1$ through $2D$ with coefficient magnitudes at most $2^{2D+1}$. This gives constants from $D$ alone. The proof uses simultaneous returns of a torus rotation.

At widths $n\ge4096$ every winner has measure below two by comparison with $2^{20}\lambda^n$, and, under the hypothesis, degree at most $2D$. Its coefficients have magnitude at most $2^{2D+1}$. The companion of every polynomial in the indicated finite list satisfies $A^h\equiv I\pmod4$, by embedding smaller matrices as a diagonal block in dimension $2D$. At widths $n=hj$ where the arguments of every root raised to $n$ lie strictly between $-\pi/2$ and $\pi/2$, each real linear factor and each conjugate quadratic has alternating coefficients. Thus for each winning polynomial of degree $d$,
~~~math
 L(P^{[n]})=|\det(I+A^n)|,\qquad v_2(C_n(P))=2d\le4D .
~~~
The valuation follows from $(I+A^n)/2\equiv I\pmod2$.

Write $J=4^s$ and partition the torus of all root arguments into $J$ half-open boxes of side $\pi/2$. Take the $L+1$ vectors of angles for the powers $0,h,\ldots,Lh$. Cauchy–Schwarz gives at least $((L+1)^2/J-(L+1))/2$ unordered pairs in common boxes. Their positive differences give return lags $1\le j\le L$ with all arguments in the required open range. Each lag occurs at most $L+1$ times. There are at least $L/(4J)$ return lags when $L\ge2J$.

Put $W=hJ$. For $X\ge65536W$, use $L=\lfloor(X+4095)/h\rfloor$ and discard widths less than 4096. This supplies at least $X/(8W)$ retained indices $m\le X$. For $0<t\le1/(65536W)$ they contribute at least $3K(1)/W$ to $24t\sum_{m:b_{4D}(m)=1}K(mt)$. For larger $t$ the full decreasing Riemann sum already falls short of $4\pi^2$ by at least
~~~math
 24\left(\int_0^t K(u)\,du-tK(t)\right)
 =24\int_0^t\frac{u}{e^u-1}\,du
 \ge\frac{24}{e-1}\min(t,1).
~~~
Both savings exceed $1/(10000W)$, proving (3). Together, (2) and (3) show exactly what a uniform modular estimate at one finite precision would buy. A strict saving at precision $B$ would put an attaining polynomial in degree at most $B$. Attainment in degree $D$ would in turn guarantee a specified saving at precision $4D$.

Equivalently, let $B_*$ be the least precision with $E_B<4\pi^2$, setting it to infinity if there is none. If $D$ is the least attaining degree, then $D\le B_*\le4D$. If the infimum is unattained, $B_*=\infty$.
