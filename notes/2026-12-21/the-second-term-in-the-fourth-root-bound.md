# The second term in the fourth root bound

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$ and log Mahler measure $H$. Write $`S_n`$ for the set of binary sums of its first $n$ powers, starting with one. Write $`u_n`$ for minus the log probability that two independent fair binary sums agree. Then $`\ln|S_n|\ge u_n`$. Put

~~~math
 c=12^{-1/3},\qquad c_*=c/2,\qquad z=1/(3c),\qquad
 C_0=\tfrac32\ln z-\tfrac{25}{12}.
~~~

**Theorem.** Uniformly as $R=n/d\to\infty$,

~~~math
 \boxed{\displaystyle
 u_n\ge 24^{-1/4}d R^{1/4}
             (\ln R+\ln\ln R-O(1))^{3/4}.}                           \tag{1}
~~~

As $H\to0$, set $`L_H=\ln(1/H)`$ and $`X=dH^{-1/3}L_H`$. For every $`N\ge(c_*/3)X/H`$,

~~~math
 \boxed{\displaystyle
 \ln |S_N|\ge NH+c_* dH^{-1/3}
              (L_H+\tfrac32\ln L_H-O(1)).}                          \tag{2}
~~~

When $NH/X\to\infty$ the term $-O(1)$ in (2) can be replaced by $`C_0-o(1)`$. Also put $`\Delta=\ln d-d^{-1}\ln|\mathrm{disc}\,P|`$. As $H\to0$ we have $\Delta\to\infty$ and

~~~math
 \boxed{\displaystyle
 H\ge\frac{9}{4\Delta^3}
   \left(\ln\Delta-\tfrac12\ln\ln\Delta
            +\tfrac12\ln(4/3)-\tfrac{25}{36}-o(1)\right)^3.}        \tag{3}
~~~

The same lower bound holds with $\ln d$ in place of $\Delta$. The leading coefficients in [the uniform fourth root estimate](an-explicit-fourth-root-constant-at-every-degree.md) and the [degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) are unchanged. The positive second term in (2) requires controlling widths inside the sum of determinant costs. The error from enlarging all the powered widths by a power of $`L_H`$ could otherwise absorb this entire term. None of these estimates gives a fixed positive lower bound for $H$.

## A determinant estimate with variable width

Use the [volume notation and inequalities (5)–(10)](an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) of the uniform estimate. For a monic integral polynomial $G$ of degree $D$ and unit constant term, $`f_G(n)`$ is the log volume of its first $n$ shifts, $`H_G=\ln M(G)`$, $`E_G(n)=f_G(n)-nH_G`$ and $`V_w(G)=f_G(w-D)`$. First suppose $P$ is not a substitution $`P_0(T^r)`$ with $r>1$. Let $G$ be divisible by $P$ and $`H_G\le h\to0`$. Put

~~~math
 m=h^{-1/3},\qquad L=\ln(1/h),\qquad Z=dmL,\qquad
 \Lambda=nh/Z .
~~~

Fix constants $`\lambda_0>0`$ and $C>0$. Assume $`\lambda_0\le\Lambda\le L^2`$ and $`E_G(n)\le CZ`$. We will show

~~~math
 E_G(n)\ge c_*dm\big(L+\tfrac32\ln L+C_0\big)
                 +(2/9-o(1))DL-\mathcal E,                           \tag{4}
~~~

where $\mathcal E=O(dm)$, improving to $o(dm)$ if $\Lambda\to\infty$. Constants may depend on $`\lambda_0,C`$. At width $`\lfloor\min(1,\lambda_0)Z/h\rfloor`$ the excess is still $O(Z)$ by monotonicity. Hence the cited (5) gives

~~~math
                    D\le R_2(G)\ll dm ,
~~~

where $`R_2`$ sums squared root multiplicities. We can use $\ln d\gg mL$ here. Indeed apply [the first order estimate (4)](an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) to $P$ itself at width $\lceil Z/h\rceil$, then the [Hadamard bound (5)](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width), using $`|\mathrm{disc}\,P|\ge1`$. The upper bound is at most $(d/2)\ln d+O(dL)$.

## The weighted prime sums

Take the following parameters and all primes $Y/L^3\le q\le Y$.

~~~math
 \begin{aligned}
 &Y=m^2 L,\quad a=2z,\quad \mu=z/3,\quad B=L^{10},\quad
          \eta=L^{-2},\quad \ell=\lfloor a Bm\rfloor,
 \\ &f(x)=\frac2z(1-x/z)_+\quad(x\ge0),\qquad b_q=\tfrac23 B f(q/Y),
 \\ &W=\frac{\sum b_q}{Bm^2},\qquad U=\frac{\sum b_q qh}{BmL},
 \qquad J=\frac{\sum b_q^2}{B^2m^2},\qquad
 R_1=\frac{\sum b_q\ln q}{Bm^2 L}.
 \end{aligned}
~~~

The [prime number theorem](../2026-12-20/more-than-linearly-many-multipliers-with-a-matching.md#a-common-supply-of-divisors) with error $O(y/(\ln y)^4)$ and partial summation give, writing $b=\ln L+\ln z$,

~~~math
 \begin{aligned}
 W&=1-\tfrac{3}{2L}(b-3/2)+o(1/L),
 \\ U&=\mu\big(1-\tfrac{3}{2L}(b-5/6)\big)+o(1/L),
 \\ J&=\tfrac{8}{9z}\big(1-\tfrac{3}{2L}(b-11/6)\big)+o(1/L),
 \\ R_1&=2/3+o(1/L).
 \end{aligned}                                                       \tag{5}
~~~

Indeed with $x=q/Y$ expand $1/\ln q$ around $1/(2L/3)$, with relative linear term $-3(\ln L+\ln x)/(2L)$ and uniform relative remainder $O((\ln L)^2/L^2)$. The integrals of $f,xf,f^2$ are $1,\mu,4/(3z)$. With these weights the respective means of $\ln x$ are $\ln z-3/2,\ln z-5/6,\ln z-11/6$. Omitting $`x<L^{-3}`$ changes the normalized sums by $o(1/L)$. For $`R_1`$ the log cancels the prime density. Since $\mu=a/6$ and $8/(9z)=a^2/2$, we get

~~~math
 \frac{aR_1-WU}{a^2+J}
   = c_*\left(1+\frac{(3/2)\ln L+C_0}{L}\right)+o(1/L).              \tag{6}
~~~

## Choosing layers with their actual powered widths

Here are the details needed to use (6) even with degree drops. At each $q$ take $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. Use precisely the [auxiliary polynomials (9)–(10)](an-explicit-fourth-root-constant-at-every-degree.md#auxiliary-polynomials-with-controlled-loss) with the new $\eta$. Write $`G_i`$ for the $`i`$th powered layer of $G$ at $q$, and $`d_i=\deg G_i`$. Put

~~~math
 \begin{array}{c|ccccc}
       & r_q & B_q & K_q & J_q(s) & D_q\\ \hline
 e=1&1&G_1& qh & E_G(qs)&D
 \\ e>1&q/e&(G_i)_1(T^q)&qH_{G_i}&qE_{G_i}(s+q)&q d_i .
 \end{array}
~~~

In the second row the additional first layer is also at $q$. Each $`B_q`$ contains a squarefree marked factor $`U_q`$ of degree $`d r_q`$, and these factors have pairwise disjoint sets of roots. We have $`v_q=\deg B_q\le D_q\le r_qD/\eta`$, and $`V_s(B_q)\le sK_q+J_q(s)`$ for $`s\ge v_q`$. As in the cited construction choose $i=e$ if $`2\le e<1/\eta`$ and otherwise, for $e\ge1/\eta$, choose $i$ uniformly from $\lceil\eta e\rceil,\ldots,e$. Independently round $`b_q/r_q`$ to an adjacent integer $`u_q`$ with that mean, making all choices independently across primes. Omit zero multiplicities in expressions involving division.

Fix a large constant $A\ge1$ and put $`w_*=\lceil A Bdm^2\rceil`$. Some deterministic choice satisfies

~~~math
 \begin{aligned}
 \sum u_q r_q &= Bm^2(W+o(1/L)),
 \\ \sum u_q r_q\ln q &= Bm^2L(R_1+o(1/L)),
 \\ \sum u_q K_q &\le BmL(U+o(1/L)),
 \\ \sum u_q^2\big(J_q(\lceil w_*/u_q\rceil)+D_q\big)
    &\le B^2m^2\big(J E_G(n)+O(D)+\mathcal E\big).
 \end{aligned}                                                       \tag{7}
~~~

Here and below $\mathcal E$ denotes an error of the size in (4), allowed to depend on fixed $A$. The implied leading bound on the last line divided by $B^2m^2 Z$ is independent of $A$ as $h\to0$.

To prove this, nesting and the layer sum identities give
$`\mathbb E D_q\le (1+O(\eta))r_qD`$ and $`\mathbb E K_q\le(1+O(\eta))r_q qh`$. The summands on the first three lines are bounded respectively by $O(B+Y)$, $O((B+Y)L)$ and $O((B+Y)Yh/\eta)$. After normalization by the displayed scales these are all $O(L^{-7})$. The normalized expectations are bounded, so the variances are $O(L^{-7})$ by independence. Chebyshev at tolerance $1/(L\ln L)$ gives the first three lines outside an event of probability $o(1/L)$. Also $`\mathbb E u_q^2\le b_q^2/r_q^2+b_q/r_q`$, giving the claimed $O(D)$ contribution in expectation.

Condition on a positive value $`u=u_q`$ and put $`s=\lceil w_*/u\rceil`$. Then $s\gg dm^2\gg D$. The [layer sum inequality (7)](an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) gives

~~~math
 \mathbb E_i J_q(s)\le
   \rho_q r_q\left(E_G(2q(s+q))+Dqh\right),
 \quad
 \rho_q=\begin{cases}e&2\le e<1/\eta,\\1+O(\eta)&\text{otherwise}.\end{cases}
~~~

Here the first case uses just the single term in the sum and the case $e=1$ follows directly. Write $y=2q(s+q)/n$. For $y\le1$ we can use $`E_G(n)`$, and for $y>1$ the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
 E_G(2q(s+q))\le E_G(n)+O(D)+O\left((Z/L)(1+\ln y)\right).
~~~

In fact $\ln(n/D)\gg L$. Crucially $y\le C' A B/(\Lambda u)+o(1)$ since $Y^2/n=o(1)$. Thus the logarithmic loss is at worst $`O_A(\ln L)`$, even for $u=1$.

On averaging, the coefficient of $`E_G(n)`$ before normalization is at most $`\sum \rho_q(b_q^2/r_q+b_q)`$. This is at most $`\sum b_q^2+o(B^2m^2/L)`$ since $`e/r_q=e^2/q`$ is negligible when $`2\le e<1/\eta`$, and $`\rho_q/B=O(L^{-8})`$. Furthermore $Dqh=o(Z/L)$. For the width error, the exceptional $`2\le e<1/\eta`$ terms and the linear rounding terms $`\rho_q b_q`$ likewise contribute $o(Z/L)$ after normalization, even with the $`O_A(\ln L)`$ loss.

For the remaining quadratic terms put $`f_q=f(q/Y)>0`$. Every positive rounding satisfies $`u\ge b_q/(2r_q)`$. Consequently for $y>1$ we have $`1\le C'' A r_q/(\Lambda f_q)`$ and $`1+\ln y\le 1+\ln(C'' A r_q/(\Lambda f_q))`$ for a suitable absolute constant. The corresponding normalized error divided by $Z/L$ is bounded by a constant times

~~~math
 \frac1{m^2}\sum_{q:\ C'' A r_q\ge\Lambda f_q}
       \frac{f_q^2}{r_q}
          \left(1+\ln\frac{C'' A r_q}{\Lambda f_q}\right) .
~~~

The sum here runs only over $`f_q>0`$. It is $`O_A(1)`$ after the displayed normalization and tends to zero if $\Lambda\to\infty$. Indeed $`f_q`$ is bounded, there are $O(m^2)$ primes, and $(1+\ln t)/t$ is bounded for $t\ge1$. This proves the expectation bound on the last line of (7). Conditioning on the first three lines increases it by a factor at most $1+o(1/L)$ by nonnegativity, proving (7).

## Ordering the resultant contributions

Start with $G^\ell$ and adjoin the $`B_q^{u_q}`$ by least common multiple in **decreasing** order of $q$. Write $`g_q`$ for the successive increases of degree and $w$ for the final degree, so $`\sum g_q=w-\ell D`$. Apply [the shift index inequality (8) and resultant bound (10)](an-explicit-fourth-root-constant-at-every-degree.md#auxiliary-polynomials-with-controlled-loss) in total width $w$. The possible unpaid degree summed over all primes is at most

~~~math
 \frac{R_2(G)}{\eta^3\ell^2}\sum u_q^3 r_q
        \ll B R_2(G)/\eta^3=o(Bdm^2/L)
~~~

since $`\max u_q=O(B)`$ and $`R_2(G)\ll dm`$. Applying the [Toeplitz power inequality (6)](an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) at each prime gives

~~~math
 \begin{aligned}
 (1-\eta)\ell\sum g_q\ln q
 &\le V_w(G^\ell)+w\sum u_q K_q
 \\ &\quad+\sum u_q^2\left(J_q(\lceil w/u_q\rceil)+D_q/2+K_q\right)
                       +o(B^2m^2 Z/L).
 \end{aligned}                                                       \tag{8}
~~~

The $`K_q`$ in parentheses accounts for rounding up and contributes $O(B^2mL)$ in total.

We check that $A$ can indeed be fixed so that $`w\le w_*`$. Initially
$`w\le\ell D+\sum u_q v_q\ll B m^2D/\eta=o(n)`$.
If $`w>w_*`$ then the width comparison gives

~~~math
      J_q(\lceil w/u_q\rceil)
          \ll J_q(\lceil w_*/u_q\rceil)+D_q .
~~~

For $e>1$ compare widths $`\lceil w_*/u_q\rceil+q`$ and $`\lceil w/u_q\rceil+q`$ for $`G_i`$, and for $e=1$ compare widths multiplied by $q$ for $G$. The smaller width divided by the relevant degree has log $\gg L$, and the log ratio of widths is $O(L)$, independently of $A\ge1$. Also $`V_w(G^\ell)\le w\ell h+O(\ell^2 Z)`$ by the power inequality. Since $(1-\eta)\ell\min\ln q\sim(2a/3)BmL$ while $`\sum u_q K_q\le(\mu+o(1))BmL`$ with $\mu=a/6$, (7)–(8) imply

~~~math
            w\ll \ell D+B m Z/L\ll Bdm^2 .
~~~

The implied constants are independent of fixed $A$, for all sufficiently small $h$ depending on $A$. Choosing $A$ larger proves $`w\le w_*`$, so (7) now applies directly in (8).

Put $v=\lceil w/\ell\rceil\ll dm$. With $`\lambda'=\min(1,\lambda_0)`$ take $k=\lfloor\lambda' Z/(hv L^3)\rfloor$. Then $kv\le n$, $kvh=o(Z/L)$ and $\ln k\ge L-O(\ln L)$. The [disjoint block determinant bound](an-explicit-fourth-root-constant-at-every-degree.md#the-gain-from-disjoint-windows-at-the-first-polynomial) and the power inequality give

~~~math
 \begin{aligned}
 V_v(G)+(D/2)\ln k&\le V_{kv}(G)\le E_G(n)+o(Z/L),
 \\ V_w(G^\ell)&\le\ell^2\big(E_G(n)-DL/2+O(D\ln L)+o(Z/L)\big).
 \end{aligned}                                                       \tag{9}
~~~

Write $`K=\sum u_q K_q`$. Each coefficient $(1-\eta)\ell\ln q-K$ is positive. The final polynomial contains all the $`U_q^{u_q}`$, which have disjoint root sets. At most $`D\max u_q=O(BD)`$ of the marked degrees were already in $G^\ell$. Every other marked copy at $q$ was added either at $q$ or at a larger prime, hence at least at its own coefficient. Therefore

~~~math
 \sum g_q\big((1-\eta)\ell\ln q-K\big)
    \ge d\sum u_q r_q\big((1-\eta)\ell\ln q-K\big)-O(BD\ell L).
~~~

The last error is $o(B^2m^2 Z/L)$. Move $wK$ to the left of (8), using $`w=\ell D+\sum g_q`$, and insert (7) and (9). After division by $B^2m^2$ this gives

~~~math
 (aR_1-WU)Z
   \le(a^2+J)E_G(n)-\big(a^2/2-a\mu-o(1)\big)DL+\mathcal E .
~~~

Here $D\ln L=o(DL)$ and $\eta=o(1/L)$. Since $(a^2/2-a\mu)/(a^2+J)\to 2/9$, equation (6) proves (4).

## Keeping the collision error below the second term

We explain the transfer with enough precision for the constant $`C_0`$. Suppose $`h_0\to0`$, $`L_0=\ln(1/h_0)`$, $`X_0=dh_0^{-1/3}L_0`$ and

~~~math
   1\ll nh_0/X_0\ll L_0,\qquad
   u_n\ll nh_0,\qquad u_n\le nH+O(X_0).                              \tag{10}
~~~

Here the lower comparison only requires a fixed positive lower bound. There exists a monic unit polynomial $G$ divisible by $P$ such that

~~~math
 \begin{aligned}
  &H_G\ll h_0,\qquad DL_0\ll X_0,\qquad E_G(n)\ll X_0,
  \\ &u_n\ge nH_G+E_G(n)-O(D\ln L_0)-o(X_0/L_0).
 \end{aligned} \tag{11}
~~~

To see this use $`t=u_n/n`$ and the [projected lattices and slice estimate (5)](the-quadratic-collision-exponent-to-within-one-integer.md#two-thresholds-after-projection). Use one threshold $`v=-\ln L_0`$ in place of the two there. In detail, the early fitting polynomial $Q$ has degree $`d'\ll u_n/\ln(1/t)`$ and its fitting shifts occur from a width $O(n\sqrt t)$ onwards. Project ordinary relations off these shifts in every such width, minimizing log determinant plus $v$ times deficiency from $d'$ with greatest rank at ties. Padding on either side contracts the projected spaces injectively, so the minimizing ranks are nondecreasing as in the cited proof. Take their last tie from $j$ to $j+1\le n$. The lift at $j$ consists of the fitting shifts of some monic $G$ with $P\mid G\mid Q$, since the integer kernel is saturated. Its degree $D$ is the deficiency at $j$, giving $n-j\le D+1$. Comparison with the ordinary minimizer at threshold $\ln\sqrt2$, which contains the fitting shifts of $Q$, gives

~~~math
      V_j(G)\le48u_n+O(d'\ln L_0)\ll u_n .
~~~

In particular $`H_G\ll t`$. Write $J'$ for the orthogonal quotient of the projected lattice $J$ of relations by the minimizing sublattice $\Gamma$ at $j$. Thus $`\ln\det\Gamma=V_j(G)-V_j(Q)`$. By optimality $`L_0 J'`$ and $`L_0^{-1}\Gamma^\vee`$ are weakly stable, of ranks at most $D,d'$ respectively. Write $`\Theta(J)=\sum_{y\in J}e^{-\|y\|^2}`$. The [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) and Poisson summation yield

~~~math
 \begin{aligned}
 \ln\Theta(J)&\le\ln\Theta(\Gamma)+\ln\Theta(J')
 \\ &\le \tfrac12(d'-D)\ln\pi-\ln\det\Gamma+
                    O(d'e^{-c' L_0^2}+D\ln L_0).
 \end{aligned}
~~~

Here $c'>0$ is absolute. The cited slice estimate gives
$`u_n\ge V_j(Q)+(d'/2)\ln\pi-\ln\Theta(J)-O(n e^{-c'/\sqrt t})`$.
Both exponential errors are $`o(X_0/L_0)`$ by (10). Concavity and $`V_j(G)\ll u_n`$ allow replacing $j$ by $n$ at cost $O(Dt)$, then changing $`E_G(n-D)`$ to $`E_G(n)`$ at the same cost. This proves the inequality in (11).

So far $`D\le d'\ll X_0`$ by (10). Taking $`k=\lfloor n/(DL_0^4)\rfloor`$ consecutive bases in (9) with block length $D$ gives

~~~math
 E_G(n)\ge (D/2)\ln k-kD H_G
            \ge DL_0/2-O(D\ln L_0)-o(X_0/L_0).
~~~

Since $`H_G\ge H`$, (10) and the inequality in (11) now give $`DL_0\ll X_0`$ and $`E_G(n)\ll X_0`$, proving (11).

## Optimizing and passing to later widths

For (1) use $`h_0=(\ln R/R)^{3/4}`$ and assume $`u_n=O(nh_0)`$, which suffices. Then $`X_0\asymp nh_0`$ and (10) holds. In (11) the ratio $`x=H_G/h_0`$ is bounded above and away from zero. Indeed, if it tended to zero along a subsequence, applying [the first order volume bound (4)](an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) with $`h=\epsilon h_0`$ for any fixed $\epsilon>0$ would contradict $`E_G(n)\ll X_0`$ upon taking $\epsilon$ small. Use (4) with $`h=H_G`$. The positive $DL$ term absorbs the degree error in (11). Since $`\ln(1/H_G)=\tfrac34(\ln R-\ln\ln R)-\ln x`$, we obtain

~~~math
 \frac{u_n}{nh_0}\ge x+
      \tfrac34 c_* x^{-1/3}
             \left(1+\frac{\ln\ln R-O(1)}{\ln R}\right).
~~~

Minimizing over $x>0$ gives (1), as the minimum of $`x+(3/4)c_*b x^{-1/3}`$ for $b>0$ equals $24^{-1/4}b^{3/4}$.

For (2) first use lengths $n$ with $`c_*/3\le nH/X\le 2L_H`$. It suffices to consider $`u_n\le nH+O(X)`$, so (10) holds with $`h_0=H`$. In (11) put $`y=H_G/H`$, so $1\le y\ll1$. Apply (4) with $`h=H_G`$. The ratio $nh/Z$ is comparable to $nH/X$, and again the positive degree term absorbs $`O(D\ln L_H)`$. Thus

~~~math
 \frac{u_n-nH}{X}\ge \frac{nH}{X}(y-1)+c_* y^{-1/3}
     \left(1+\frac{(3/2)\ln L_H+C_0-\ln y}{L_H}\right)
            -O(1/L_H),                                               \tag{12}
~~~

with error $`o(1/L_H)`$ when $nH/X\to\infty$. On the bounded range of $y$ the first two main terms $`(nH/X)(y-1)+c_* y^{-1/3}`$ are at least $`c_*+c''(y-1)^2`$ for some $c''>0$ by convexity. The correction differs from its value at one by $`O((y-1)\ln L_H/L_H)`$. Completing the square loses only $`o(1/L_H)`$ even at the endpoint. This also works when $nH/X$ falls below $`c_*/3`$ by $`O(1/L_H)`$.

To include pure substitutions write $`P(T)=P_0(T^r)`$ with maximal $r$. The $r$ independent residue classes give independent readings at $\alpha^r$ of degree $d/r$ and log measure $H$, and the combined reading determines each class by linear independence over $\mathbb Q(\alpha^r)$. Thus collision costs add. Each class has at least $\lfloor n/r\rfloor$ positions, and the cost is nondecreasing in length. The ratio $R$ changes by $O(1)$ and $X$ is divided by $r$. The change of $nH/X$ is at most $`rH/X=o(1/L_H)`$ and the aggregate linear loss at most $`rH=o(X/L_H)`$. This proves (1) and the stated collision lower bounds for (2) in the indicated range.

Finally take $`n=\min(N,\lceil X L_H/H\rceil)`$. Use [preservation of the earlier support (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) to obtain

~~~math
         \ln |S_N|\ge (N-n)H+u_n-d\ln64.
~~~

This proves (2) with its refinement, since $`d=o(X/L_H)`$.

## The degree and discriminant

Apply (4) with $G=P$, $h=H$ and $`n=\lceil X L_H/H\rceil`$. If $`E_P(n)>X`$ we already have the required lower bound. In a pure substitution the excess at $r\lfloor n/r\rfloor$ is exactly $`r E_{P_0}(\lfloor n/r\rfloor)`$ by orthogonality across the residue classes, so the same estimate applies by monotonicity. The [Hadamard bound (5)](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width) gives $`E_P(n)\le d\Delta/2+O(d L_H)`$. Hence for $m=H^{-1/3}$,

~~~math
    \Delta\ge c m\left(3\ln m+\tfrac32\ln(3\ln m)+C_0-o(1)\right).
~~~

The right side without the error is eventually increasing. Its inverse at $\Delta$ is

~~~math
  \frac{\Delta}{3c}\left(
      \ln\Delta-\tfrac12\ln\ln\Delta-\ln(3c)
                  +\tfrac12\ln3+C_0/3+o(1)\right)^{-1},
~~~

as follows by substitution, unchanged in this precision if a vanishing constant is subtracted in the preceding bound. Since $(3c)^3=9/4$ and $z=1/(3c)$, this proves (3).
