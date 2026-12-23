# Separated neutral roots and the observed binary excess

A small sum of squared log radii forces a separated set of conjugates **on** the unit circle. The other conjugates may be placed arbitrarily. Pairs involving the separated roots force extra mass in a short angular interval near zero. This gives a strict gain in the Abel lower bound as a function of the measured excess of ordinary binary sums.

## The gain at a given observation

Use the notation of the [binary count at a long width](../2026-12-22/recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-result-in-a-prime-cycle). Let $P$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$ with conjugates $`z_i`$. Put

~~~math
 \begin{gathered}
       H=\ln M(P),\qquad Q=\sum_i(\ln|z_i|)^2,\qquad
       A=\max(1,dQ),\qquad Z=(9/(4H))^{1/3},\qquad L=\ln Z,

       \\ s_j=\sum_i (z_i/\max(1,|z_i|)^2)^j,\qquad
       E(N)=\frac1d\sum_{1\le j\le N}|s_j|^2/j,\qquad
       F(r)=\frac1d\sum_{j\ge1}|s_j|^2 r^j/j,

       \\ \gamma=4^{-1/3},\qquad K=\lfloor d/(\gamma Z)\rfloor,\qquad
       \mathcal A=\frac Kd F(2^{-1/K}),\qquad
       f(v)=-\frac v\gamma\ln(1-2^{-\gamma/v}).
 \end{gathered}
~~~

Take $H\to0$, $n=\lceil d Z^4 L^2\rceil$. At a complex root of $P$, or at a root modulo any prime of bit length at least $n$, take sums of independently chosen subsets of its first $n$ powers starting at one. Use either the log of the number of sums or minus the log of the probability of equality for two independent uniform words as $`W_n`$. Suppose

~~~math
          \frac{2(W_n-nH)}{dZL}\longrightarrow b
                       \quad\text{with } b\text{ finite},\qquad
          A\le A_0
~~~

for a fixed $`A_0\ge1`$. If $\mathcal A$ has finite lower limit then $b\ge1$. With $v=\max(b/4,1/\sqrt b)$ we have

~~~math
  \boxed{\displaystyle
              \liminf\mathcal A\ \ge\ f(v)+\frac{c_b}{A_0}}        \tag{1}
~~~

for $`c_b>0`$ independent of $`A_0`$. For instance the threshold at $b=1$ increases from $f(1)=1.64932\ldots$ by at least $`c_1/A_0`$. This strengthens the [reverse constraint (2)](../2026-12-22/recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-constraint-in-the-reverse-direction). It allows the same choices of observations, without a degree record hypothesis.

Here is the angular version with an error bound. Define

~~~math
   R=d Z^3 L^2,\qquad v_*=\max\left(\frac{E(d)}{ZL},
                            \frac{E(R)}{4ZL}\right),\qquad
                         K_*=\left\lfloor\frac{d}{v_* Z}\right\rfloor .
~~~

Uniformly for $`v_*`$ in any fixed compact subinterval of $(0,\infty)$, there are positive $c,C$ depending only on that interval such that, for small enough $H$,

~~~math
 \boxed{\begin{aligned}
  A\le cL/\ln L\quad &\Longrightarrow\quad
              E(K_*)\ge cZ/A,

  \\ \mathcal A &\ge f(v_*)+c/A-C(\ln L)/L.
 \end{aligned}}                                                       \tag{2}
~~~

In particular the Abel improvement dominates the error for $A=o(L/\ln L)$. The earlier [squared gap estimate (3)](../2026-12-22/the-squared-gaps-of-the-radial-tree.md#two-restrictions-on-the-conjugates) excludes bounded $A$ in the equality cases of the first angular scale. Below we use only neutral roots for the separation estimate and work at the scale determined by the two measured angular sums.

## Packing the neutral roots

There are absolute constants $`a_0,c_0>0`$ such that if $`A\le a_0 L`$, at least $`c_0 d/A`$ neutral roots can be selected with mutual angular distances at least $A/d$ in turns. In particular any union of arcs of total length at most $`c_0/4`$ and number at most $`c_0 d/(4A)`$ misses at least $`c_0 d/(2A)`$ neutral roots. This follows from the selection by counting at most one plus the length times $d/A$ per arc.

We first suppose that the conjugate squares are distinct. We recall the capacity argument in enough detail to specify which cuts are allowed. Write $`P_j(T)=\prod_i(1-z_i^j T)`$. The germ

~~~math
               D(X)=\sqrt{P_2(1/X)P_4(1/X)},\qquad D(\infty)=1,
~~~

has integer coefficients in $1/X$ by [Dimitrov, Proposition 2.2](https://arxiv.org/pdf/1912.12545#page=4). Indeed $`P_2\equiv P_4`$ modulo four by applying the identity $`e_k(z^2)=e_k(z)^2+2C_k(e(z))`$ twice for the elementary symmetric functions, with $`C_k`$ integral by symmetry. Thus $`D=P_2\sqrt{1+4B_0}`$ in the variable $1/X$ with $`B_0`$ an integral series of zero constant term. The coefficients $4^j\binom{1/2}{j}$ are integers. The squares form a single simple orbit, disjoint from the fourth powers by the different maximal moduli. Hence $D$ is nonrational.

At sufficiently small $H$ the polynomial is reciprocal by the [reciprocity argument](../2026-12-21/a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md). For each exterior $`z_i`$ and each $j=2,4$ use a straight cut along its ray from $`1/\bar z_i^j`$ to $`z_i^j`$. Write $`b_l=j\ln|z_i|>0`$ for the corresponding label $l$. For the two powers of each neutral root use the segment from zero to the corresponding endpoint. Include zero even if there are no neutral roots. Each connected component of this compact set contains an even number of endpoints counted with multiplicity. Thus the germ is analytic on the unbounded complementary component by constancy of a loop's winding number on each cut. The pole of the radicand at zero has even order.

By [Bertrandias's criterion as stated in Dimitrov, Corollary 5](https://arxiv.org/pdf/1912.12545#page=15), this union of segments has logarithmic capacity at least one. Indeed the complement is connected for radial segments, and a smaller capacity would imply rationality. Equivalently there is a probability $`\rho_0`$ on the cuts with $`\iint\ln|x-y|\,d\rho_0(x)d\rho_0(y)\ge0`$. One can also use the [integer Hankel determinant proof of this energy assertion](../2026-12-22/the-squared-gaps-of-the-radial-tree.md#the-integral-square-root-and-its-cuts).

Take $`a=C_0 A/d`$ with a sufficiently large absolute constant $`C_0`$. For $x$ on the cuts put $`u(x)=\ln^+|x|`$ and write

~~~math
     D_0(x,y)=|x-y|e^{-u(x)-u(y)},\qquad s=2a+u(x)+u(y),\qquad
      J=\int u\,d\rho_0,\qquad m_0=\rho_0\{|x|\le e^{-a}\}.
~~~

The [two energy inequalities (6) and (7)](../2026-12-22/the-squared-gaps-of-the-radial-tree.md#short-cuts-for-the-reciprocal-pairs) apply to exactly these cuts. They give

~~~math
      \frac12\iint\ln(1+s^2/D_0(x,y)^2)\,d\rho_0(x)d\rho_0(y)
                       \le3J+a,\qquad a m_0^2\le 2J.                 \tag{3}
~~~

The first uses the nonpositive integral of the log kernel after folding and damping the arguments by $e^{-a-u(x)}$. The second restricts the nonnegative Green kernel of the disk to the smaller disk of radius $e^{-a}$.

Take a maximal set of $m$ neutral arguments separated by $A/d$. All neutral roots lie within $A/d$ of this set. Their doubled and quadrupled directions can therefore be assigned to $2m$ groups of angular diameter at most $8A/d$ turns. Assign the mass of $`\rho_0`$ outside $`|x|\le e^{-a}`$ to these groups on the neutral segments or to the individual paired segments with labels $l$, resolving overlaps in any measurable way. Let $`p_i`$ be the masses on the neutral groups and $`q_l`$ those on the paired segments.

Two points in the same neutral group have $`D_0(x,y)\le a+16\pi A/d\ll a`$. On a single paired segment the log radii differ by at most $`\min(2b_l,s)`$ and this also bounds $`D_0(x,y)`$. Thus (3) implies

~~~math
 \begin{aligned}
     B&=\sum_i p_i^2+\sum_l (1+\ln^+(a/b_l))q_l^2\ll J+a ,

     \\ J&\le\sum_l b_l q_l\le(20QB)^{1/2}.
 \end{aligned}                                                       \tag{4}
~~~

Since $`Q\le a/C_0`$, we get $B\ll a$ and $`J\ll a/\sqrt{C_0}`$. Fix $`C_0`$ large enough that $`m_0\le1/2`$. Consequently

~~~math
       1/4\le (1-m_0)^2\le B
                \left(2m+\sum_l(1+\ln^+(a/b_l))^{-1}\right).
~~~

Here $`\sum_l b_l=6H`$, so at most $6d\sqrt H$ labels have $`b_l>\sqrt H/d`$. Each remaining label contributes $O(1/L)$. Hence $m+d/L\gg d/A$, proving the assertion for $`A\le a_0 L`$ with $`a_0`$ sufficiently small.

Finally take $q$ the largest power of two for which $`P(X)=P_0(X^q)`$. The roots of $`P_0`$ have distinct squares since otherwise $`P_0`$ would be even by irreducibility. Its degree is $d/q$, its log measure is $H$ and its sum of squared log radii is $qQ$. Thus $A$ is unchanged. Taking all $q$ preimages of each selected neutral root gives the desired selection at the original degree, since $A/(d/q)$ tends to zero by the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) for $`P_0`$.

## Localizing the angular differences

Let $\mu$ be the probability obtained by averaging the Poisson probabilities at the folded roots, using atoms for neutral roots. Thus $`|\widehat\mu(j)|=|s_j|/d`$. For any positive submeasure $\xi$ put

~~~math
 \begin{aligned}
    V_\xi(M)&=\sum_{j\in\mathbb Z}(1-|j|/M)_+|\widehat\xi(j)|^2,

    \\ E_\xi(N)&=d\sum_{1\le j\le N}|\widehat\xi(j)|^2/j .
 \end{aligned}
~~~

In particular $`E_\mu=E`$. For integer $M$, $`V_\xi(M)`$ is the integral of the Fejér kernel $`J_M(x-y)`$ against two copies of $\xi$. The [triangular estimates (5)](../2026-12-22/a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#recovering-local-mass-from-a-long-sum) apply unchanged for nonunit mass. For $N\ge M$,

~~~math
 \begin{aligned}
    V_\xi(N)&\le (1+N/M)V_\xi(M),
    \\ E_\xi(N)-E_\xi(M)&\le
                 (d/M)V_\xi(M)(\ln(N/M)+O(1)),
    \\ V_\xi(M)&\le \xi(\mathbb R/\mathbb Z)^2+ (M/(2d))E_\xi(M).
 \end{aligned}                                                       \tag{5}
~~~

For the first use $`J_{kM}\le kJ_M`$ at integer multiples and monotonicity. Integrating the triangular sums divided by the square of their widths gives the second with the stated leading coefficient. These arguments use only positivity of the measure and its squared Fourier magnitudes.

Assume $`v_*`$ stays in the specified compact interval and $`E(K_*)\le C_2 Z`$ with $`C_2`$ fixed. The constants in the next estimates can depend on $`C_2`$ and the interval. Put $`M=K_*`$ and take $N=d$ or $R$ according as the first or the second quantity realizes the maximum defining $`v_*`$. Set $`j_0=1`$ or $4$ respectively. Then

~~~math
   E(N)=j_0 v_* Z L,\qquad \ln(N/M)= j_0 L+O(\ln L),\qquad
                      d/M=v_* Z(1+O(1/M)).
~~~

Here $M$ grows faster than any fixed power of $Z$ by the degree bound. Write $`\rho=\mu*\widetilde\mu`$ where the tilde denotes reflection, and $`a_j=|\widehat\mu(j)|^2`$. For $k=\lceil L\rceil$ we have $`V_\mu(M)=O(1)`$ and $E(kM)\ll Z\ln L$ by (5). Applying (5) from $kM$ to $N$ gives

~~~math
       \frac1k V_\mu(kM)\ge 1-O((\ln L)/L).
~~~

Every arc of length $1/M$ has $\rho$-mass $O(1/M)$. Indeed $\rho$ and $`J_M`$ both have nonnegative Fourier coefficients, so the integral against $\rho$ of every translate of $`J_M`$ is at most $`V_\mu(M)`$. The kernel is $\gg M$ within $1/(2M)$ of its center.

Put $\epsilon=L^{-1/2}$ and let $`\|x\|`$ denote distance to the nearest integer. Outside $`\|x\|\le\epsilon/M`$ the integral against $\rho$ of $`J_{kM}/k`$ is $O(1/(k\epsilon)^2)$ by summing the bound $`1/(4k^2 M\|x\|^2)`$ on arcs of length $1/M$ from each edge of the excluded interval. Inside, the kernel divided by $k$ is at most $M$, while $`J_M/M\ge 1-O(1/L)`$. Thus

~~~math
           X=\int_{\|x\|\le\epsilon/M}J_M(x)\,d\rho(x)
                          \ge1-O((\ln L)/L).                          \tag{6}
~~~

## The contribution of separated neutral roots

Assume $`A\le a_0 L`$. For a sufficiently large fixed integer $`R_0`$ write

~~~math
        Y=\int_{\epsilon/M<\|x\|\le R_0/M} J_M(x)\,d\rho(x).
~~~

We claim

~~~math
                  X+Y\ge1+c/A-O((\ln L)/L).                          \tag{7}
~~~

The mixed pairs between the entire root measure and the separated roots will supply this gain when $`V_\mu(M)`$ is close to one.

Take precisely $`\lfloor c_0 d/(2A)\rfloor`$ of the separated neutral roots and let $\xi$ be their contribution to $\mu$, of mass $\theta\asymp1/A$. Every arc of length $w$ carries at most $1/d+w/A$ of $\xi$, and the same holds for $`\mu*\widetilde\xi`$ by averaging. In particular each arc of length $1/M$ carries $O(\theta/M)$, since $M/d\ll 1/Z=o(\theta)$. Using $`J_M(x)\ll M/(1+M^2\|x\|^2)`$ and summing over such arcs shows that every translate of $`J_M`$ has integral $O(\theta)$ against $\xi$. Thus $`V_\xi(M)\ll\theta^2`$.

Let $`D=V_\mu(M)-1`$. By Cauchy–Schwarz on the nonconstant Fourier modes,

~~~math
   \left|\int J_M\,d(\mu*\widetilde\xi)-\theta\right|
         \le \sqrt{D\big(V_\xi(M)-\theta^2\big)}
         \ll \theta\sqrt D .                                          \tag{8}
~~~

If $D$ is below a sufficiently small fixed $\delta>0$, the mixed integral is at least $\theta/2$. The part on $`\|x\|\le\epsilon/M`$ is at most $M/d+2\epsilon/A=o(\theta)$. The part on $`\|x\|>R_0/M`$ is $`O(\theta/R_0)`$ by the arc bound. Thus $Y\ge\theta/4$ for sufficiently large $`R_0`$ since $`\mu*\widetilde\xi\le\rho`$. This proves (7) by (6).

If $D\ge\delta$, the tail integral on $`\|x\|>R_0/M`$ against $\rho$ is $`O(1/R_0)`$ by its own arc bound. Increasing $`R_0`$ once gives $X+Y\ge1+\delta/2$, proving (7) also in this case.

For the first line of (2) assume $`E(K_*)\le Z`$, since the opposite case suffices directly. Then $`V_\mu(M)\ge X+Y`$ and the last inequality of (5) prove that line for $A\le cL/\ln L$ with $c$ small enough.

## A quantitative Abel comparison

For the second line of (2) one can assume $\mathcal A$ is bounded above by one plus the maximum of $f$ on the specified compact interval. This ensures $`E(K_*)=O(Z)`$ by the lower bound on the Abel weights through $`K_*`$. Use (6) and, when $`A\le a_0 L`$, (7).

For $u>0$, set $r=e^{-u/M}$ and let $`P_r`$ denote the Poisson kernel of integral one. Use the [comparison polynomial (8)](../2026-12-22/a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#a-positive-polynomial-below-the-poisson-kernel)

~~~math
        C_u=\frac1M\sum_{|l|\lt M}(1-|l|/M)r^{-l},\qquad
        G=P_r\left(1-\frac{J_M}{MC_u}\right).
~~~

Its Fourier coefficients are nonnegative, vanish at $`|j|\ge M`$ and satisfy

~~~math
                  \widehat G(0)+\frac{P_r(0)}{MC_u}
                                     =1+\frac2{e^u-1}.                \tag{9}
~~~

Indeed subtracting the coefficient of the product gives, for $`0\le j<M`$,

~~~math
     \widehat G(j)=\frac1{MC_u}\sum_{j\lt l\lt M}
        (1-l/M)\left(e^{u(l-j)/M}-e^{-u(l-j)/M}\right).
~~~

The constant identity follows by averaging on the grid of denominator $M$.

Write $`u_0=(M/K)\ln2`$. It remains in a fixed compact interval of positive reals. For every $`u\ge u_0`$ we have

~~~math
        \frac{P_r(x)}{P_r(0)}
             =\left(1+\frac{4r\sin^2(\pi x)}{(1-r)^2}\right)^{-1},
                 \qquad \frac{4r}{(1-r)^2}\le\frac{4M^2}{u^2}.
~~~

The ratio is at least $1-O(1/L)$ on $`\|x\|\le\epsilon/M`$ and at least a fixed $\lambda\in(0,1/2)$ throughout $`\|x\|\le R_0/M`$. Hence when $`A\le a_0 L`$, by (6)–(7),

~~~math
 \begin{aligned}
   \int\frac{P_r(x)}{P_r(0)}J_M(x)\,d\rho(x)
      &\ge (1-\lambda-O(1/L))X+\lambda(X+Y)
      \\ &\ge 1+c_3/A-O((\ln L)/L).
 \end{aligned}                                                       \tag{10}
~~~

When $`A>a_0 L`$ the same lower bound follows from (6) alone by absorbing $`c_3/A`$ into the error.

Put $`w(u)=P_r(0)/(MC_u)`$. Integrate $`P_r-G`$ using (10), and use $`\int G\,d\rho\ge\widehat G(0)`$ by nonnegative Fourier coefficients. By (9),

~~~math
      \sum_{j\ge1}a_j e^{-uj/M}
          \ge \frac1{e^u-1}
               +\frac{w(u)}2\left(\frac{c_3}{A}
                              -O\left(\frac{\ln L}L\right)\right).    \tag{11}
~~~

We have $w(u)\ll e^{-u/3}$ for $`u\ge u_0`$ since $`P_r(0)/M\le1/M+2/u`$ and $`C_u\gg e^{u/3}`$ by taking $M/3\le l\le M/2$. On $`[u_0,u_0+1]`$ we also have $w(u)\gg1$ by $`P_r(0)/M\ge2/u`$ and $`C_u\le e^u`$.

Integrate (11) from $`u_0`$ to infinity. The left side becomes $(M/d)F(2^{-1/K})$. Multiplication by $K/M$ gives

~~~math
      \mathcal A\ge -\frac KM\ln(1-2^{-M/K})
                      +c_4/A-O((\ln L)/L).
~~~

The first term is $`f(v_*)+O(1/M)`$, proving (2).

## Passing to the observed count

For (1) work on a subsequence attaining the finite lower limit of $\mathcal A$. The [binary comparison and its reverse implication](../2026-12-22/recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-constraint-in-the-reverse-direction) give $b\ge1$,

~~~math
      \liminf E(R)/(ZL)\ge b,\qquad
      \liminf E(d)/(ZL)\ge 1/\sqrt b .
~~~

In particular $`\liminf v_*\ge v`$. If the lower limit of $\mathcal A$ already exceeds $f(v)+1$ we are done. Otherwise $\mathcal A\le f(v)+2$ eventually on this subsequence. Hence $`E(K)\ll_b Z`$, $`V_\mu(K)\ll_b1`$, and $`v_*\ll_b1`$ by (5) up to $R$. Thus (2) applies on a compact interval depending only on $b$. Monotonicity of $f$ proves (1).

The boundedness assumption on $dQ$ matters. A Salem polynomial has $Q=2H^2$, so $dQ$ tends to infinity as $H$ tends to zero by the degree bound. Neither the separation argument nor the observed excess inequality gives a uniform lower bound on $H$ in that range.
