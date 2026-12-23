# The divisibility law at a small angular energy

At the leading degree bound for ordinary binary growth, the indices carrying the angular energy must exhibit the same joint small-prime divisibility law as a uniformly sampled integer. The total variation distance tends to zero. A quantitative version charges a nonzero discrepancy to the leading constant in the degree bound. We also obtain the reverse comparison for sets of positive density throughout any bounded multiple of that scale.

## Setup and consequences

Let $P$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$, with no quotient of distinct roots a root of unity. Put

~~~math
   H=\ln M(P),\qquad Z=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad W=ZL,
   \qquad T=\lceil dZ\rceil,\qquad R=\lceil dZ^3L^2\rceil .
~~~

Suppose $H\to0$. For $n\ge1$ write

~~~math
 \begin{aligned}
  s_n&=\sum_{P(z)=0}\left(\frac{z}{\max(1,|z|)^2}\right)^n,
  \\ w_n(t)&=n\int_0^1\frac{r^{n-1}-r^{2t-n-1}}{(1+r^t)^2}\,dr
                  \quad(1\le n\lt t),\qquad w_n(t)=0\quad(n\ge t),
  \\ E(t)&=\sum_{n\ge1}\frac{w_n(t)|s_n|^2}{dn},\qquad
  \mathbb P_*(n)=\frac{w_n(T)|s_n|^2}{dn E(T)} .
 \end{aligned}
~~~

Write $`\mathbb P_0`$ for ordinary periodic averaging of the indices, taking any common period of the functions being tested. Set $a=E(T)/W$, $b=E(R)/W$. We assume that $b$ stays bounded. The [diagonal discriminant estimate (3)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) gives

~~~math
       a\le b\le\frac{D+O(L)}W,\qquad
       D=\ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|\le\ln d .
~~~

For any real $y\ge2$ with $\ln y=o(L)$ let $`\mathcal P_y(n)`$ be the set of primes at most $y$ dividing $n$. Under $`\mathbb P_0`$ these are independent inclusions with probabilities $1/p$. For **any event** on this set let $\pi$ be its probability under $`\mathbb P_0`$ and $\mu$ its probability under $`\mathbb P_*`$.

**Theorem.** Uniformly over events,

~~~math
 \boxed{\begin{aligned}
           a\sqrt b &\ge 1-o(1),
          \\ |\mu-\pi| &\le
             \sqrt{\pi(1-\pi)(1-1/(a\sqrt b))_+}+o(1),
               \\ \mu &\ge \frac{\pi^2}{a\sqrt b}-o(1).
 \end{aligned}}                                                      \tag{1}
~~~

In particular if $D\sim W$, then $a,b\to1$ and the two laws have total variation distance $o(1)$. Even if $D/W$ is unbounded, the same conclusion holds under $a\sqrt b\to1$ with $b$ bounded. The [earlier comparison (8)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#arbitrary-events-on-the-set-of-small-prime-divisors) gave the upper estimate $2\pi+o(1)$ on a smaller range of primes without the bounded-energy assumption.

If the total variation distance has lower limit $\delta>0$ and $\ln d/W$ is bounded, then $`4\delta^2<1`$ and

~~~math
      \boxed{\displaystyle
        \liminf H\left(\frac{\ln d}{\ln\ln d}\right)^3
                          \ge \frac{9}{4(1-4\delta^2)^2}.}            \tag{2}
~~~

Indeed $\pi(1-\pi)\le1/4$ and $a\sqrt b\le b^{3/2}$, while $\ln\ln d\sim L$. The same conclusion applies with $H,d$ replaced on the left by the log support per bit $g$ and bit length $n$ of an ordinary prime-cycle example when its [lift](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers) has this discrepancy. The lift has $H\le g$ and degree at most $n$ after taking products within classes of torsion quotients. If $\ln d/W$ is unbounded on a subsequence tending to infinity, the normalized left side there tends to infinity by monotonicity of $t/\ln t$ and comparison with any fixed multiple of $W$.

## A prime average and the part left over

Use real vectors $`v_p`$ indexed by $n\ge1$ with entries $`s_{pn}\sqrt{w_n(T)/(dn)}`$, including $`v=v_1`$. The [two-cutoff inequalities (2), (4) and (5)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md) at this common width give, for different primes $p,q$,

~~~math
  \begin{aligned}
      \langle v,v_p\rangle&\le (p+1)H+d(\ln2)/T-\ln p,
      \\ \langle v_p,v_q\rangle&\le(p+q)H+d(\ln2)/T,
          \\ \|v_p\|^2&\le E(pT)+2pH+d(\ln2)/T .
  \end{aligned}                                                       \tag{3}
~~~

The negative term uses the congruence of the powered polynomial to $P$ modulo $p$. Its roots are distinct by the hypothesis on quotients.

For fixed $c>0$ take primes up to $Y=cZ^2L$ and put $`u_p=(1-p/Y)/Z`$. Then $pT\le R$ eventually. By the prime number theorem and partial summation,

~~~math
 \sum u_p\sim cZ/4,\qquad \sum p u_p\sim c^2 Z^3 L/12,\qquad
 \sum u_p^2\sim c/6,\qquad \sum u_p\ln p\sim cW/2 .
~~~

Write $`V=\sum u_p v_p`$. Consequently

~~~math
   -\langle v,V\rangle\ge (c/2-o(1))W,\qquad
   \|V\|^2\le (cb/6+3c^3/32+o(1))W.                                 \tag{4}
~~~

Indeed the term $3c^3/32$ comes from $`2H(\sum u_p)(\sum p u_p)/W`$. The total cutoff cost in the squared norm is $O(Z)=o(W)$. Taking $c=1$ first, Cauchy–Schwarz shows that $a$ and $b$ are bounded away from zero. The asymptotics are uniform for $c$ in compact subintervals of $(0,\infty)$, so we can now take

~~~math
        c=4\sqrt b/3,\qquad B=\frac{3}{2b}V,\qquad U=v+B.
~~~

We obtain

~~~math
 -\langle v,B\rangle\ge W/\sqrt b-o(W),\qquad
 \|B\|^2\le W/\sqrt b+o(W),\qquad
 \|U\|^2\le E(T)-W/\sqrt b+o(W).                                     \tag{5}
~~~

In particular $a\sqrt b\ge1-o(1)$. The norm of $U$ will bound how much the divisibility law can change.

## Testing the residual vector with rotations

Put $`c_j(n)=\sum_{1\le k\le j,\ (k,j)=1} e^{2\pi i kn/j}`$, so $`c_1=1`$. For any finite family $\mathcal J$ of orders larger than one, write $`M=\sum_{j\in\mathcal J}\varphi(j)`$ and suppose $M=o(Z^2)$. Then

~~~math
      \boxed{\displaystyle
       \sum_{j\in\mathcal J}\frac{|\mathbb E_*c_j|^2}{\varphi(j)}
                       \le 1-\frac1{a\sqrt b}+o(1).}                 \tag{6}
~~~

For a real polynomial $`f=\sum t_j c_j`$ including possibly order one, write
$`\|f\|_0^2=\mathbb E_0 f^2=\sum\varphi(j)t_j^2`$ and
$`A(f)=\sum\varphi(j)|t_j|`$. The norm identity follows by orthogonality of distinct reduced frequencies. Write $`f^+=\sum |t_j|c_j`$ for the polynomial with absolute coefficients. Put $\Delta=2H+d(\ln2)/T\ll1/Z$. We use

~~~math
 \begin{aligned}
      \langle v,c_j v\rangle&\le\Delta\varphi(j) &&(j>1),
      \\ \|f^+ v\|^2 &\le E(T)\|f\|_0^2+\Delta A(f)^2 ,
      \\ \|fv\|^2 &\ge\|f^+v\|^2-2\Delta A(f)^2 ,
      \\ \langle B,c_jv\rangle&\le O(L)\varphi(j) &&(j>1).
 \end{aligned}                                                       \tag{7}
~~~

All products with functions in this proof act by multiplying the coordinates. The first inequality is the [rotated resultant estimate (5)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#the-arithmetic-inequalities). In each product $`c_jc_k`$ the coefficient of $`c_1`$ is $`\mathbf1_{j=k}\varphi(j)`$ and all coefficients are nonnegative, since one counts sums of reduced fractions and multiplication by units permutes the numerators. This proves the two norm bounds by expanding the squares. In their difference only products from opposite signs need bounding from above.

For the last bound, pair the roots of the powered polynomial at $p$ with all primitive $`j`$th rotations of the roots of $P$. The lists are disjoint since a power of a conjugate cannot be a root-of-unity multiple of another conjugate for $p>1$. Indeed taking a power to kill the torsion would give conjugate lists having different largest moduli. The product of resultants is a nonzero rational algebraic integer, so the same minorant as in (3) bounds the pairing by $\varphi(j)((p+1)H+d(\ln2)/T)$. Sum with the positive weights in $B$.

To prove (6) set $`x_j=\langle v,c_jv\rangle`$. The positive parts contribute at most $\Delta^2 M=o(W^2)$ before division by $E(T)^2$. On the negative parts set

~~~math
       t_j=\frac{(-x_j)_+}{\varphi(j)},\qquad
       f=\sum_{j\in\mathcal J}t_jc_j,\qquad
       N=\|f\|_0 .
~~~

Then $A(f)\le\sqrt M N$ and $\langle v,fv\rangle=-N^2$. By (7),

~~~math
        N^2\le\|U\|\sqrt{E(T)+\Delta M}\,N+O(L\sqrt M)N .
~~~

Here $\Delta M=o(W)$ and $L\sqrt M=o(W)$. Dividing when $N>0$, squaring and applying (5) proves (6).

## A reverse inequality and a harmonic mean

If $f$ has orders in $`\mathcal J\cup\{1\}`$, $`\|f\|_0=O(1)`$, then (7) and (5) give

~~~math
         \boxed{\displaystyle
          \mathbb E_* f^2\ge \frac{(\mathbb E_0 f)^2}{a\sqrt b}-o(1).} \tag{8}
~~~

In fact $A(f)=o(Z)$, so $`-\langle B,f^+v\rangle\ge |t_1|W/\sqrt b-o(W)`$. Use Cauchy–Schwarz, (5) and the lower comparison in (7). More generally this proof works whenever $`\mathbb E_0 f=1`$ and $A(f)=o(Z)$, even with unbounded $`\|f\|_0`$.

For any positive integer $m=o(Z)$, let $`\pi_g=\varphi(m/g)/m`$ for $g\mid m$, and let $`\mu_g=\mathbb P_*(\gcd(n,m)=g)`$. Then

~~~math
     \boxed{\displaystyle
       \sum_{g\mid m}\frac{\pi_g^2}{\mu_g}\le a\sqrt b+o(1).}          \tag{9}
~~~

Indeed every function of the gcd is a linear combination of $`c_j`$ for $j\mid m$, by the identity $`\sum_{j\mid l}c_j(n)=l\mathbf1_{l\mid n}`$. For nonnegative $f$ of mean one every ordinary Fourier coefficient has magnitude at most one. Hence $A(f)\le m=o(Z)$, uniformly. A missing class would contradict (8) with its normalized indicator. Minimize $`\mathbb E_* f^2`$ by taking the values proportional to $`\pi_g/\mu_g`$ to obtain (9). In the forward direction (6) also gives $`\sum_{g\mid m}(\mu_g-\pi_g)^2/\pi_g\le1-1/(a\sqrt b)+o(1)`$ for $m=o(Z^2)$ by Parseval on this space. The reverse bound detects an exceptional class of very small weight.
## Arbitrary events on all primes through a subpower of Z

Here is the sieve step needed for (1). Counting only subsets with at most a prescribed **total** number of primes would shorten the range of $y$. Instead partition the primes into the nonempty blocks

~~~math
            y^{2^{-j-1}}\lt p\le y^{2^{-j}},\qquad j=0,1,\ldots .
~~~

The sum of $1/p$ in each block is bounded by an absolute constant, by $`\sum_{p\le x}(\ln p)/p\le 2\ln x`$ and the lower endpoint. Take an integer $l\to\infty$ so slowly that $X=y^{2l+2}\le Z^{1/4}$, and put $`l_j=l+j`$. Every squarefree product using at most $`l_j`$ primes in block $j$ is at most $X$.

Let $f$ be the indicator of any event on the selected primes, $D$ the actual set of divisors on a given input, and $`v_j`$ its counts in each block. Put

~~~math
    u_A=\sum_{B\subseteq A}(-1)^{|A|-|B|}f(B),\qquad
    G=\sum_{\substack{A\subseteq D\\|A\cap\text{block }j|\le l_j
                                    \ \text{ for every }j}}u_A .
~~~

By inclusion-exclusion $G=f(D)$ unless some $`v_j>l_j`$. Call the latter event bad. In $G$ sum first over the full sets of choices from all blocks with $`v_j\le l_j`$. This evaluates $f$ at their actual selections, leaving just the inclusion-exclusion coefficients in the bad blocks. Those coefficients are bounded by two to the power of the size chosen there, hence

~~~math
                 |G|\le\prod_{j:v_j>l_j}3^{v_j}.
~~~

Under $`\mathbb P_0`$ the block variables are independent and $`\mathbb E_0 A^{v_j}\le\exp(O_A(1))`$ for each fixed $A\ge1$ by the reciprocal-prime bound. Thus $`\mathbb E_0[9^{v_j}\mathbf1_{v_j>l_j}]\ll e^{-l_j}`$, and multiplication over the blocks gives $`\mathbb E_0[(G-f)^2]=o(1)`$ uniformly.

Both $G$ and $`G_j=\binom{v_j}{l_j}`$ are combinations of $`c_k`$ through $k\le X$, by the product bound and the divisibility identity. On that span (7) gives $`\mathbb E_* h^2\le (2+o(1))\mathbb E_0 h^2`$ by splitting the coefficients into positive and negative parts, since $`\sum_{k\le X}\varphi(k)\le X^2`$. As $`\mathbb E_0 G_j^2\le\mathbb E_0[4^{v_j}\mathbf1_{v_j\ge l_j}]\ll e^{-l_j}`$, summing shows $`\mathbb P_*(\text{bad})=o(1)`$. We also have $`\mathbb E_*G^2=O(1)`$, so $`\mathbb E_*G=\mu+o(1)`$ by Cauchy–Schwarz. Applying (6) to the expansion of $G$ and using $`\mathop{\mathrm{Var}}_0(G)=\pi(1-\pi)+o(1)`$ gives the first probability bound of (1).

For the reverse bound we need the second moment on the bad set to be small. Use $G^2$, which has orders at most $X^2$ by the product rule. The same argument with $81$ in place of $9$ gives $`\mathbb E_0 G^4=O(1)`$, so $`\mathbb E_* G^4=O(1)`$ by the preceding norm bound with $X^2$ in place of $X$. Therefore $`\mathbb E_*G^2=\mu+o(1)`$. Apply (8) to $G$. This proves (1).

The proof does not require estimating a single residue class modulo the product of all the primes. A uniform lower bound for a discrepancy contradicting (1) has not been established. The [lower estimate for individual patterns](forcing-angular-energy-into-a-prescribed-divisibility-pattern.md) also works without any upper bound on $b$.
