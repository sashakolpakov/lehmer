# The fourth moment deficit and the covariance window at a fixed left end

Let $p$ be prime, $x\in\mathbb F_p^\times$, $Q=\ln p$ and $n=\lceil\log_2p\rceil$. Use independent fair bits $B_i$ and set
~~~math
   X_i=2B_i-1,\qquad Y_r=\sum_{i=0}^{r-1}B_i x^i,\qquad
   s_r=\mathsf H(Y_r),\qquad i_r=s_r-s_{r-1},\qquad b_r=s_r/r
~~~
with $s_0=0$. Entropy uses nats. Use the [covariance statistic at the original prime](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md). At a given $Y_{k+1}$ keep the table of $(B_0,B_k)$ if each row and column has conditional probability at least $1/16$. Write
~~~math
          D_k=\mathbb E\left[
              \mathbf1_{\{\text{kept}\}}
              \mathop{\mathrm{Cov}}(X_0,X_k\mid Y_{k+1})^2\right].
~~~
All results also hold if every table is kept.

## Two estimates valid at every prime

Write $U_j=\mathbb E(X_0\mid Y_j)$ and $V_j=\mathbb E(X_{j-1}\mid Y_j)$ for the posterior means of the two signs at the ends of a word of width $j$. Uniformly for every nonzero multiplier and every $j\ge1$,
~~~math
        0\le 2i_j-\sum_{k\ge j}D_k
           \asymp \mathbb E(U_j^4+V_j^4)\ll b_j^2.                      \tag{1}
~~~
The comparisons allow both sides to be zero. The deficit in the first moment satisfies
~~~math
     \frac{s_n^2}{n}\le \sum_{j\ge1}i_j^2
             \asymp 2Q-\sum_{k\ge1}kD_k,\qquad
             \sum_{j\ge1}i_j^2\ll s_n.                                 \tag{2}
~~~
In particular if $s_n=o(n)$ then $\sum kD_k=(2-o(1))Q$.

## A sharp threshold for the right end of an interval

At large arguments put
~~~math
   F(t)=\left(\frac{\ln t}{\ln\ln t}\right)^3,\qquad
   \mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)
~~~
over nontorsion algebraic units, with $M$ the Mahler measure. The [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives $\mathcal D\ge9/4$. The value $+\infty$ is allowed.

Fix $0<c<1$ and $K>0$. Put $\ell=\lceil cn\rceil$ and $R=\lfloor KnF(n)\rfloor$. Then
~~~math
   \liminf_{p\to\infty}
       \min_{x:\,\mathop{\mathrm{ord}}_p(x)\ge n}
           F(n)\sum_{k=\ell}^{R}D_k
       =
       \begin{cases}
          2\mathcal D,& K>\ln2/\mathcal D,
          \\ 0,&0\lt K<\ln2/\mathcal D .
       \end{cases}                                                      \tag{3}
~~~
We take $\ln2/\infty=0$ and make no assertion at equality. In particular, since $4\ln2/9<1/3$, at all sufficiently large primes and all eligible multipliers,
~~~math
          \sum_{k=\lceil cn\rceil}^{\lfloor nF(n)/3\rfloor}D_k
                   \ge\frac{9/2-o(1)}{F(n)} .                          \tag{4}
~~~
This allows a fixed left end as close to $n$ in relative terms as desired. The [fixed interval question](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md) asks for a positive constant lower bound with a right end only a constant times $n$. That remains open.

## The deficit in one table

For $-1\le z\le1$ define
~~~math
  \psi(z)=\frac{(1+z)\ln(1+z)+(1-z)\ln(1-z)}2,\qquad
  f(z)=2\psi(z)-z^2 .
~~~
Use $0\ln0=0$. The series
~~~math
            f(z)=\sum_{r\ge2}\frac{z^{2r}}{r(2r-1)}
~~~
converges also at the endpoints. Thus $f(z)-z^4/6$ is convex and
~~~math
            z^4/6\le f(z)\le(2\ln2-1)z^4.                              \tag{5}
~~~

Fix one table at $Y_{k+1}=y$. In this paragraph all expectations are conditional on that sum. Write $u,v$ for the means of $X_0,X_k$, $w$ for their covariance and $h$ for their mutual information. On revealing $X_k$ let $P$ be the posterior mean of $X_0$. Then $\mathbb E P=u$ and
~~~math
      h=\mathbb E\psi(P)-\psi(u),\qquad
      w^2=(1-v^2)\mathop{\mathrm{Var}}(P).
~~~
For the second identity $P$ is affine in the two-valued $X_k$, and its covariance with $X_k$ equals $w$. When $X_k$ is deterministic both sides vanish.

Set $`A=\mathbb E f(P)-f(u)=2h-\mathop{\mathrm{Var}}(P)`$, and define $B$ by interchanging the ends. Convexity after removing the quartic term gives
~~~math
 \begin{aligned}
 A &\ge \tfrac16\mathbb E\big[(P-u)^2(P^2+2Pu+3u^2)\big]
   \\ &\ge \tfrac13 u^2\mathop{\mathrm{Var}}(P).
 \end{aligned}
~~~
Indeed the first line subtracts the tangent to $z^4/6$ at $u$, and $P^2+2Pu+3u^2\ge2u^2$. Substituting $`\mathop{\mathrm{Var}}(P)=2h-A`$ gives $A\ge u^2h/2$, and likewise $B\ge v^2 h/2$.

We obtain the tablewise comparison
~~~math
          \frac{A+B}{2}
             \le 2h-\mathbf1_{\{\text{kept}\}}w^2
             \le \frac{256}{49}(A+B).                                 \tag{6}
~~~
Indeed $`2h-w^2=A+v^2\mathop{\mathrm{Var}}(P)`$ is at least $A$, at least $B$ by symmetry, and at most $A+4B$ since $`\mathop{\mathrm{Var}}(P)\le2h`$. For a discarded table at least one of $|u|,|v|$ exceeds $7/8$, so $2h\le(256/49)\max(A,B)$. This also proves (6) for deterministic margins.

## Telescoping the fourth moments

For any width $r$, conditioning on the first bit leaves a translated and rescaled shorter word. Conditioning on the last bit leaves a translated shorter word. Consequently
~~~math
                 i_r=\mathbb E\psi(U_r)=\mathbb E\psi(V_r).
~~~
The $i_r$ decrease by data processing as independent bits are appended. At step $k$, revealing the last bit together with $Y_{k+1}$ is equivalent to observing $Y_k$ and that independent bit. Thus averaging over the tables gives
~~~math
         \mathbb E h=i_k-i_{k+1},\qquad
         \mathbb E A=\mathbb E f(U_k)-\mathbb E f(U_{k+1}).
~~~
The same identity for $B$ uses $V_k,V_{k+1}$, since removing the first bit and dividing by $x$ restores the word law on $k$ positions. The fourth moments at the two ends need not be identified.

Put $G_j=\mathbb E[f(U_j)+f(V_j)]$. For $T>j$, summing (6) gives
~~~math
    \tfrac12(G_j-G_T)
        \le 2(i_j-i_T)-\sum_{k=j}^{T-1}D_k
        \le \tfrac{256}{49}(G_j-G_T).                                  \tag{7}
~~~
As $0\le i_T\le Q/T$ and $0\le G_T\le4i_T$, both terminal terms vanish. This proves the comparison in (1) by (5). The [subgaussian estimate (5)](the-cost-of-unbalanced-first-and-last-bit-tables.md#a-subgaussian-bound-for-the-first-sign) gives $\mathbb E\exp(U_j^2/(512 b_j))\le4$. It also applies to $V_j$ by reversing at $x^{-1}$. Expanding the exponential proves the upper bound in (1). For a lower bound, $\psi(z)\le z^2$ by the chi-squared bound against the fair bit. Hence both fourth moments are at least $i_j^2$ by Jensen.

At a fixed prime, $Y_j$ tends to uniform since each nontrivial Fourier coefficient has modulus at most $\cos(\pi/p)^j$. Thus $\sum i_j=Q$. Summing (1) and using the lower bound just proved gives
~~~math
  \sum_{j\ge1}i_j^2\ll 2Q-\sum_{k\ge1}kD_k
                    \ll\sum_{j\ge1}b_j^2\ll\sum_{j\ge1}i_j^2.
~~~
The last inequality follows by Cauchy–Schwarz,
~~~math
   s_j^2\le 2\sqrt j\sum_{r\le j}\sqrt r\,i_r^2,\qquad
   \sum_{j\ge r}j^{-3/2}\le3/\sqrt r.
~~~
Also $\sum_{j\le n} i_j^2\ge s_n^2/n$, and the sum over all $j$ is at most $(\ln2)s_n+b_n Q$ by monotonicity. Since $Q\le n\ln2$, this proves (2).

## Recovering a unit from a small interval sum

Consider any sequence of eligible pairs with $p\to\infty$ on which $F(n)\sum_{\ell\le k\le R}D_k$ stays bounded. Write $F_n=F(n)$. The [tail comparison (8)](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md#the-mass-and-its-location) gives
~~~math
        i_\ell/64\le\sum_{k\ge\ell}D_k,\qquad
        \sum_{k>R}D_k\le2i_{R+1}\le 2Q/(R+1).
~~~
Hence $i_\ell=O(1/F_n)$. Since $c<1$ is fixed,
~~~math
         s_n\le\ell\ln2+(n-\ell)i_\ell\le(c+o(1))Q,\qquad
         g=i_{n+1}\le i_\ell=O(1/F_n).
~~~
In particular $Q-s_n\ge(1-c)Q/2$ eventually and $g\ln n\to0$. These are the two quantitative hypotheses of the [inverse from one extra bit](../2026-12-12/when-one-extra-bit-determines-the-later-prime-cycle-growth.md#recovering-a-factor-from-one-bit). We use its [extension to orders at least $n$](../2026-12-16/one-bit-growth-in-terms-of-the-measured-curvature-of-ordinary-subset-sums.md#the-width-scale-result-at-every-eligible-order). More explicitly, the construction gives an irreducible unit polynomial of degree $d\ll_c ng$ preserving all word equalities through width $2n$ at a root $\alpha$ and reducing to zero at $x$. A cyclotomic factor would require degree at least $`\varphi(\mathop{\mathrm{ord}}_p x)\gg n/\ln\ln n`$, exceeding this bound.

Put $H=\ln M(\alpha)$. At every width the native entropy increment is at least
~~~math
       I(H)=\psi\left(\sqrt{1-e^{-2H}}\right)=H+O(H^2)\quad(H\to0).
~~~
Indeed the [largest-atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) gives a lower bound $I(H)$ on entropy per site at every width, and the native increments decrease to the limiting entropy per site. Equality of partitions through $n+1$ gives $I(H)\le g$. Since $I$ is positive and increasing on the positive axis, $H=O(1/F_n)$. The degrees must tend to infinity by finiteness in bounded degree at bounded measure. Since $d\le n$ and $F(t)$ is eventually increasing, we get
~~~math
           \liminf F(n)H\ge\mathcal D.                                  \tag{8}
~~~
This rules out a bounded scaled interval sum if $\mathcal D=\infty$. In the finite case we have $H\asymp1/F_n$ on the sequence.

## The interval containing the entropy transition

For the recovered units let $`t_*=Q/H`$. This is comparable to $nF_n$. The [embedding count (8)](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale) gives
~~~math
                    s_t\le tH+d\ln(2+4t) .                             \tag{9}
~~~
For each fixed $0<\eta<1$, put $`t_-=\lfloor(1-\eta)t_*\rfloor`$ and $`t_+=\lceil(1+\eta)t_*\rceil`$. If a binary difference polynomial $W$ of width $t$ has $W(\alpha)\ne0$, its log absolute norm is at most $d\ln t+(t-1)H$. A vanishing reduction at $x$ would force $p$ to divide that norm. Since $`d\ln(2+t_*)=O(n\ln n/F_n)=o(Q)`$, every word equality through $t_-$ agrees at $x$ and $\alpha$. The same argument transfers through $`t_0=\lfloor(1-\eta_n)t_*\rfloor`$ for some $\eta_n\to0$ with $`\eta_n Q>d\ln(2+t_*)`$.

At $t_-$ the native lower bound and (9) give
~~~math
       H-O(H^2)\le i_{t_-}\le b_{t_-}
                      \le H+o(H).
~~~
Also $s_{t_0}\ge t_0 I(H)=(1-o(1))Q$. By decreasing increments,
~~~math
          i_{t_+}\le\frac{Q-s_{t_0}}{t_+-t_0}=o(H).
~~~
Consequently (1) at $t_-$ and the trivial upper bound $2i_{t_+}$ for the later tail yield
~~~math
                 \sum_{k=t_-}^{t_+-1}D_k=(2+o(1))H.                    \tag{10}
~~~
In particular the full first moment is concentrated there in the sense that
~~~math
                 \sum_{k=t_-}^{t_+-1}kD_k=(2+o(1))Q .
~~~
Indeed use (10) first with any fixed $0<\eta'<\eta$ to get a lower limit of at least $2(1-\eta')$ after division by $Q$, then let $\eta'$ tend to zero. The upper bound $2Q$ follows from (2).

If $K>\ln2/\mathcal D$, choose $\eta$ small enough that $(1+\eta)\ln2<K\mathcal D$. By (8), eventually $t_+-1\le R$, while $\ell\le t_-$ since $H\to0$. Equations (8) and (10) give the lower bound in the first case of (3) along every sequence where the scaled interval sum stays bounded.

## Matching reductions on either side

Suppose $\mathcal D$ is finite. Use the [degree-scale reducing primes](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale) for nontorsion units with $d\to\infty$ and $F(d)H\to\mathcal D$. These have
~~~math
           Q=d(\ln d)^4+O(1),\qquad
           \mathop{\mathrm{ord}}_p(x)>2n^2,\qquad F(n)\sim F(d).
~~~
Then $F(n)d\ln(2+4\ell)/\ell=o(1)$. By (9),
~~~math
      \sum_{k=\ell}^{R}D_k\le2i_\ell\le2b_\ell
                                     \le 2H+o(1/F(n)).
~~~
This proves the matching upper bound in the first case.

If $K<\ln2/\mathcal D$, these same inputs satisfy $(R+1)H/Q\to K\mathcal D/\ln2<1$ and $d\ln(R+1)=o(Q)$. The norm argument transfers all binary words through width $R+1$. Therefore $i_{R+1}\ge I(H)=H-o(1/F(n))$. Summing the lower inequality in (6), or just using Pinsker on each table, gives
~~~math
             0\le\sum_{k=\ell}^{R}D_k
                         \le2(i_\ell-i_{R+1})=o(1/F(n)).
~~~
This proves the second case and completes (3).
