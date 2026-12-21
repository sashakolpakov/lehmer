# A radial saving in the powered discriminant bound

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with minimal polynomial $P$. Write $u_i=\ln|\alpha_i|$ for its conjugates and $H=\ln M(P)=\sum_{u_i>0}u_i$. Define

~~~math
 \beta=\frac{1}{2dH}\sum_{i,j:\ u_i u_j>0}\min(|u_i|,|u_j|),
 \qquad I_\beta=\int_0^1\sqrt{v-\beta v^2}\,dv .
~~~

The sum is ordered and includes the diagonal. Each sign has total absolute log radius $H$, so $0<\beta\le1/2$. For reciprocal $P$ with positive log radii $\ell_i$ one has $\beta=\sum_{i,j}\min(\ell_i,\ell_j)/(dH)$.

For the discriminant of the original polynomial, uniformly as $H\to0$,

~~~math
 D:=\ln d-\frac1d\ln|\mathop{\mathrm{disc}} P|
 \ \ge\ \left(\frac{1}{3I_\beta^{2/3}}-o(1)\right)
                  H^{-1/3}\ln(1/H).                                  \tag{1}
~~~

For **all** nontorsion algebraic units, as $d\to\infty$,

~~~math
 H\ \ge\ \left(\frac1{I_\beta^2}-o(1)\right)
                  \left(\frac{\ln\ln d}{\ln d}\right)^3 .             \tag{2}
~~~

The coefficient in (2) increases from $9/4$ at $\beta=0$ to $32/\pi^2$ at $\beta=1/2$. This improves the [weighted determinant estimate](../2026-12-15/a-discriminant-test-at-every-slow-prime-multiplier.md) by a fixed factor whenever $\beta$ stays bounded away from zero. For a Salem number $\beta=1/d$, so this argument gives no fixed improvement there.

## Keeping the radial contribution

First assume that no quotient of distinct conjugates is a root of unity. Give the conjugates of $\alpha$ multiplicity $l\ge1$ and those of $\alpha^p$ multiplicity $b_p$ for finitely many primes $p$, all weights integral and nonnegative. Put

~~~math
 W=l+\sum b_p,\qquad U=l+\sum p b_p,\qquad S=l^2+\sum b_p^2 .
~~~

The distinct nodes $z_i$ of multiplicities $m_i$ give the squared confluent Vandermonde determinant

~~~math
 V=\prod_{i\lt j}|z_i-z_j|^{2m_i m_j}
 \ \ge\ |\mathop{\mathrm{disc}} P|^S\prod_p p^{2d l b_p}.
~~~

Indeed every power has degree $d$ by hypothesis and its order is contained in $\mathbb Z[\alpha]$, so the discriminant gains a squared integral index. Distinct exponents have distinct maximum root moduli, hence their minimal polynomials are coprime. The polynomial of $\alpha^p$ agrees with $P$ modulo $p$ by Frobenius, so its value at $\alpha$ is divisible by $p$ in $\mathbb Z[\alpha]$. Its norm gives the displayed resultant factor. The other resultants have absolute value at least one.

Order the nodes by increasing radius and put $v_i=\ln|z_i|$. The [folding argument for Remak's inequality](../../research/lehmer-mahler-measure/near-linear-prime-times-detect-the-growth-of-power-order-indices.md) gives

~~~math
 \ln V\le dS\ln(dW)+2\sum_{i\lt j}m_i m_j\max(v_i,v_j).
~~~

In fact, after removing the larger radius from each difference, the remaining product before squaring is, up to phase, a polynomial in the adjacent ratios $z_i/z_{i+1}$. Its maximum on the closed polydisk occurs on the torus, where these ratios come from unit-modulus nodes. There the determinant on monomials of degrees $0,\ldots,dW-1$ has normalized Taylor rows of order $a$ with norm at most $(dW)^{a+1/2}$. Its product formula follows by coalescing ordinary Vandermonde nodes after dividing by the differences within each cluster. Hadamard gives the exponent $\sum_i m_i^2=dS$ after squaring.

Both $\sum_i m_i v_i$ and $\sum_i m_i^2 v_i$ vanish, since each power separately has norm of absolute value one. Thus the radial term equals

~~~math
 \begin{aligned}
 2\sum_{i\lt j}m_i m_j\max(v_i,v_j)
 &=\tfrac12\sum_{i,j}m_i m_j|v_i-v_j|
 \\ &=2dHWU-\sum_{i,j:\ v_i v_j>0}m_i m_j\min(|v_i|,|v_j|).
 \end{aligned}
~~~

In particular the last sum includes $i=j$. Retain only nodes from prime powers $\alpha^p,\alpha^q$ and use $\min(p|u_i|,q|u_j|)\ge\min(p,q)\min(|u_i|,|u_j|)$. The two determinant bounds give

~~~math
 (D+\ln W)S\ge 2l\sum_p b_p\ln p-2HWU
                 +2\beta H\sum_{p,q} b_p b_q\min(p,q).                \tag{3}
~~~

## Choosing the weights

Put $T=1/H$, $L=\ln T$, $Y=T^{2/3}L$, $R=\ln Y$ and $C=cT^{1/3}L$ with $c=1/(3I_\beta^{2/3})$. Work first with real weights

~~~math
 l=R/C,\qquad b_p=(R/Y)f(p/Y),
 \qquad F(x)=\int_x^\infty f(t)\,dt ,
~~~

where $f$ is a continuous compactly supported probability density on $[0,\infty)$. To apply (3), multiply by $T^3$, round to the nearest integers and divide the inequality by $T^6$. The new logarithmic term uses the integer $W$ and is $O(L)=o(C)$. After rescaling, each weight changes by $O(T^{-3})$ on $O(Y)$ sites, negligible in the following estimates.

The prime number theorem gives

~~~math
 \begin{aligned}
 W&=1+o(1), &\sum b_p\ln p&=(1+o(1))R,
 \\ U/Y&=\int_0^\infty F+o(1), &
 Y^{-1}\sum b_p b_q\min(p,q)&=\int_0^\infty F^2+o(1),
 \\ S&=l^2+(R/Y)\left(\int_0^\infty f^2+o(1)\right).
 \end{aligned}
~~~

The two integrals of the tails follow by integrating the indicators of $x\le t$ and $x\le\min(t,s)$. These estimates follow first for step functions on fixed intervals and then by uniform approximation. Subtracting $CS$ in (3) yields

~~~math
 (D-C)S\ge \frac{R^2}{C}
   -\int_0^\infty \left[\frac{CR}{Y}(F')^2+2HY(F-\beta F^2)\right]dx
   +o(HY).                                                            \tag{4}
~~~

The integral is at least $`2\sqrt{2CHR}\,I_\beta`$ by the arithmetic-geometric mean inequality and substitution $v=F(x)$. Equality holds for

~~~math
 F(0)=1,\qquad F'=-\sqrt{\frac{2HY^2}{CR}}\sqrt{F-\beta F^2}
~~~

until $F$ reaches zero, and $F=0$ thereafter. The time to zero is finite since $v-\beta v^2\ge v/2$ on $[0,1]$. The prefactor stays between positive absolute constants. Consequently $f=-F'$ has uniformly bounded support, size and Lipschitz constant, by differentiating on the positive interval. This justifies the prime estimates uniformly for these varying weights.

Since $R\sim 2L/3$, the chosen $c$ gives $`R^2/C\sim 2\sqrt{2CHR}\,I_\beta`$. Now $S\ge (1+o(1))(R/C)^2$ and $HY/S=O(C)$, proving (1).

## Retaining the original discriminant over abelian fields

Let $E\subseteq\mathbb Q(\alpha)$ be abelian over $\mathbb Q$, $k=[E:\mathbb Q]$, $`R_E=|\mathop{\mathrm{disc}} E|^{1/k}`$, and let $A$ be the minimal polynomial of $\alpha$ over $E$, of degree $b=d/k$. Put $T=k/H$, and write

~~~math
 D_E(A)=\ln b-\frac{1}{kb}\ln|N_{E/\mathbb Q}\mathop{\mathrm{disc}} A|.
~~~

With no condition on quotients of roots we have, as $T\to\infty$,

~~~math
 \ln R_E\le T^{1/3}\ln T
 \quad\Longrightarrow\quad
 D_E(A)\ge \left(\frac{1}{3I_\beta^{2/3}}-o(1)\right)T^{1/3}\ln T . \tag{5}
~~~

Here $\beta$ still uses all the conjugates over $\mathbb Q$. In particular $E=\mathbb Q$ proves (1) in general.

Use the [removal of pure substitutions](../2026-12-20/the-discriminant-of-the-original-polynomial-at-every-slow-multiplier.md#discriminants-under-arbitrary-powering). At each removal $A(X)=Q(X^e)$ the relative defect stays the same, and the list of log radii over all embeddings loses a factor $e$ in length, each group of $e$ equal entries becoming a single entry of $e$ times the size. Hence the total positive sum $H$ and $\beta$ are unchanged, since the ordered minimum sum and the length both fall by $e$. Continue to use $A,b$ for the reduced polynomial and degree, and put $d'=kb$. The list of length $d'$ is counted with any repetitions from the embeddings of $E$.

For each unramified prime $p$ use the [twisted test polynomial](../2026-12-20/the-discriminant-of-the-original-polynomial-at-every-slow-multiplier.md#a-polynomial-for-every-unramified-prime) $B_p$ of degree $b h_p$, $1\le h_p\le p$. We use three properties proved there.

* $D_E(B_p)\le D_E(A)+1$ and the resultant with $A$ is in $p^{bh_p}\mathcal O_E$. The tests are squarefree and pairwise coprime, also coprime to $A$.
* At an embedding $\tau$ of $E$ the log radii of $B_p$ are $h_p$ copies of $p$ times those of $A$ at $\tau\circ\sigma_p^{-1}$, where $\sigma_p$ is the Frobenius automorphism.
* There are $O(\ln R_E)$ ramified primes by the [discriminant valuation bound](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#enough-unramified-primes).

Assign multiplicities $l$ to $A$ and $m_p$ to $B_p$. Write $w_p=h_pm_p$ and use $W,U$ as before with $w_p$ in place of $b_p$, but take $S=l^2+\sum h_pm_p^2$. Apply the folding argument at each embedding and sum. The linear terms in the log radii now cancel after summing over embeddings, since the constant coefficients are units. The positive log radii with multiplicities sum to $HU$, giving the first radial term $2bWHU$.

For a sign $\epsilon=\pm1$ let $N_{\tau,\epsilon}(t)$ count the log radii $u$ of $\tau A$ with $\epsilon u>t$, and set $N_\epsilon=\sum_\tau N_{\tau,\epsilon}$. For the prime nodes the ordered minimum sum is the integral of squared counts, summed over the two signs. At each $t>0$ the sum over embeddings satisfies

~~~math
 \sum_\tau\left(\sum_p w_p N_{\tau\circ\sigma_p^{-1},\epsilon}(t/p)\right)^2
 \ \ge\ \frac1k\left(\sum_p w_p N_\epsilon(t/p)\right)^2 .
~~~

This uses Cauchy–Schwarz on the whole sum before expanding the square. Integrating and adding the signs gives at least

~~~math
           \frac{2\beta d'H}{k}\sum_{p,q}w_pw_q\min(p,q),
~~~

by the same minimum inequality as in (3). Divide the determinant comparison by $kb$. The discriminant and resultant bounds now give

~~~math
 (D_E(A)+1+\ln W)S\ge
 2l\sum_p w_p\ln p-\frac{2WU}{T}
         +\frac{2\beta}{T}\sum_{p,q}w_pw_q\min(p,q).
~~~

Use the preceding weights with $1/T$ in place of $H$ and $m_p$ the floor of $T^3(R/Y)f(p/Y)/h_p$. Omitting ramified primes costs $o(Y/R)$ sites. After rescaling, rounding changes each $w_p$ by $O(Y/T^3)$, hence their sum by $O(Y^2/T^3)=o(1)$, and changes the sum of squares by $o(R/Y)$. When subtracting $CS$ use $S\le l^2+\sum w_p^2$. The lower bound $S\ge l^2$ remains valid. This proves (4) with $D_E(A)$ and $1/T$ in place of $D,H$ and yields (5).

## Consequences for the radii and ordinary sums

For (2) it suffices to consider sequences with $H\le4(\ln\ln d/\ln d)^3$. Then $H\to0$, and (1) has left side at most $\ln d$ by integrality of its nonzero discriminant. Substitution of $\ln(1/H)\ge(3-o(1))\ln\ln d$ and cubing give (2).

A sequence approaching the coefficient $9/4$ in (2) must have $\beta\to0$. This is equivalent to all but $o(H)$ of the absolute log radii being carried by $o(d)$ conjugates. Indeed sort the two signs separately by decreasing magnitude $t_j$. The contribution to the minimum sum from each list is $\sum_j(2j-1)t_j$. Outside the first $\lceil\sqrt\beta d\rceil$ entries of each list the combined mass is $O(\sqrt\beta H)$. Conversely the contributions from the first $o(d)$ entries of each list are at most $o(d)H$, and the remaining entries contribute at most $2d$ times their mass.

Let $n=\lceil\log_2 p\rceil$, $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and $g$ be the natural logarithm of the number of ordinary subset sums of $1,x,\ldots,x^{n-1}$ divided by $n$. Along any sequence with $g\to0$ take the nontorsion factors $P_i$ with multiplicities $r_i$ from the [simultaneous degree and measure bound](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound) at threshold $150g$. Their total log measure with multiplicities is at most $g$, and at least one vanishes at $x$ modulo $p$. They are unit polynomials for small $g$. As in the [discriminant sum at the original multiplier](../2026-12-20/the-discriminant-of-the-original-polynomial-at-every-slow-multiplier.md#ordinary-sums-at-the-given-prime), (1) gives

~~~math
      g\ge(1-o(1))\sum_i\frac{r_i}{I_{\beta_i}^2}
                             \left(\frac{\ln D_i}{D_i}\right)^3 ,
             \qquad D_i=D(P_i).                                     \tag{6}
~~~

Indeed $D_i\to\infty$ uniformly by (1), and $\ln t/t$ decreases there. Substitution of the lower bound for $D_i$ gives $(\ln D_i/D_i)^3\le (1+o(1))I_{\beta_i}^2\ln M(P_i)$. Equation (5) gives the same inequality with $k_i(\ln D_{E_i}/D_{E_i})^3$ in place of $(\ln D_i/D_i)^3$ for any eligible abelian subfields of degrees $k_i$, using the relative minimal polynomials.

In particular $D_i\le\ln n$, so a sequence with $g\le(9/4+o(1))(\ln\ln n/\ln n)^3$ must have exactly one nontorsion factor, of multiplicity one. It must have $D_i\sim\ln n$, degree $n^{1-o(1)}$ and $\beta_i\to0$. Equation (6) still allows the rate to vanish.
