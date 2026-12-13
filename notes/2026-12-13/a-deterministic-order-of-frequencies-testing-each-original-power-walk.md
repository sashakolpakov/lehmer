# A deterministic order of frequencies testing each original power walk

For $n=\lceil\log_2p\rceil$ and every $x\in\mathbb F_p^\times$ of order greater than $2n^2$, write

```math
 \Phi_x(h)=\frac1n\sum_{j=0}^{n-1}e^{2\pi i h x^j/p},\qquad
 A_x=\{h\ne0:|\Phi_x(h)|\ge1-1/n\},\qquad
 \Delta_x=\ln\frac{p}{1+|A_x|}.
```

There is a deterministic procedure at each prime giving a single ordered list of distinct directions. Let $t_x$ be the length of its first prefix $U$ for which no $h\ne0$ satisfies $hU\subseteq A_x$. For every sequence of eligible multipliers with $\Delta_x=o(n)$, this list satisfies

```math
 t_x\le 1+\left\lfloor\frac{\ln p}{\Delta_x}+
       O\!\left(\frac{\Delta_x}{n}+\frac{\ln n}{\Delta_x}\right)\right\rfloor.
                                                                    \tag{1}
```

The error inside the floor tends to zero uniformly along such sequences. The same prefix sequence thus attains the first-moment threshold separately at each slow multiplier. At every prime the procedure is finite and uses the original power list. For fixed $c>0$, it clears all marks satisfying $\Delta_x\ge cn$ in $O_c(1)$ initial directions.

## A weighted choice that works for every prefix

Write $G=\mathbb F_p^\times$. Discard marks with empty annulus for the selection rule, since every nonempty prefix tests them. Order the remaining $N$ marks by decreasing $\beta_x=|A_x|/(p-1)$, breaking ties by their least positive representatives. Let $r_x$ be their position, starting at one. Put $H_N=\sum_{r=1}^N1/r$ and $w_x=1/(r_x H_N)$. For large $p$ one has $\beta_x<1$. In fact orthogonality and distinct powers give $p^{-1}\sum_h|\Phi_x(h)|^2=1/n$, below the squared annulus threshold at large $n$. When all annuli are empty one direction suffices. If there are no eligible marks the empty list suffices.

Initialize $S_0(x)=G$. Given $j$ directions let $S_j(x)$ be the starting frequencies passing them all. If some set remains nonempty, choose the least positive representative $u\in G$ minimizing the rational quantity

```math
     \sum_x w_x\beta_x^{-(j+1)} |S_j(x)\cap u^{-1}A_x| .
```

Append $u$ and replace each $S_j(x)$ by its intersection with $u^{-1}A_x$. The average of the quantity over $u\in G$ equals $\sum_x w_x\beta_x^{-j}|S_j(x)|$. Therefore the minimum never exceeds the preceding value, initially $p-1$. An already chosen direction leaves every intersection unchanged and would strictly raise the value as long as at least one $S_j(x)$ is nonempty. The construction consequently selects distinct directions and satisfies, for every mark and every prefix,

```math
             |S_j(x)|\le (p-1) r_x H_N\,\beta_x^j.                     \tag{2}
```

In particular the mark is cleared as soon as the right side is strictly below one. All operations after membership in the annuli is determined are finite integer or rational operations. For an exact version of the membership test, form the integer polynomial

```math
 Q(T)=\sum_{i,j\lt n}T^{[h(x^i-x^j)]_p}-(n-1)^2,
```

where $[a]_p$ is the least nonnegative representative. At $\zeta_p=e^{2\pi i/p}$ its value is real, and its sign decides membership. It cannot vanish for $p>2n-1$, since divisibility by the $`p`$th cyclotomic polynomial would imply $p\mid Q(1)=2n-1$. Rational enclosures of the root of unity and its powers thus decide the sign after finitely many refinements. Also $|Q(\zeta_p)|\ge(2n^2)^{-(p-2)}$, because its nonzero algebraic norm is an integer and every conjugate has absolute value at most $2n^2$. This gives a polynomial precision bound in $p$. A direct implementation of each selection step uses at most $N(p-1)^2$ intersection-membership operations. It does not search over lists of directions.

## The price of testing all multipliers together

The annulus density gives $-\ln\beta_x\ge\Delta_x$. Every mark preceding $x$ in the ordering has deficit at most $\Delta_x$. If $\Delta_x\le c_0 n$ for a sufficiently small absolute $c_0$, the number of such marks admits the bound

```math
              \ln r_x\le C_0(1+\Delta_x^2/n).                          \tag{3}
```

Indeed integration of the Riesz product on a largest dissociated subset bounds its size by $(\Delta_x+C)/\ln(3/2)$. The rank census bounds the number of all eligible marks of such rank by the right side of (3) after taking logarithms. These inequalities apply to every mark of density at least that of $A_x$. [Riesz product at the original annulus](one-multiplicative-pattern-testing-every-unsigned-power-walk-at-a-prime.md#a-direct-counting-argument-for-a-shared-test-set) · [Rank census, inequality (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

Now $\ln H_N=O(\ln n)$ because $N<p$. Substituting (3) in (2) proves (1). The scalar annulus bound gives $\Delta_x\gg n/F(n)$, where $F(v)=(\ln v/\ln\ln v)^3$ on large inputs. Thus the second error term in (1) tends to zero. At $\Delta_x\ge c n$ use $r_x\le p$ in (2) instead. [Every-prime scalar bound](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md#counting-the-eigenvalues-in-one-shrinking-outer-annulus)

Let $E_p=\min_x\Delta_x$, let $L_p=\max_x t_x$, and let $m_p$ be the smallest possible size of a set testing all the marks. Along any sequence with $E_p=o(n)$ one has

```math
 L_p\le 1+\left\lfloor\frac{\ln p}{E_p}+o(1)\right\rfloor,
 \qquad L_p\sim m_p\sim\frac{\ln p}{E_p}.                             \tag{4}
```

For $\Delta_x\le3E_p$, (1) gives the uniform upper bound in (4). Above $3E_p$, (2) with $r_x\le p$ already clears the mark strictly before $\ln p/E_p$ for large $p$. The pointwise converse at a minimizing mark shows that every set of size at most $(1-\epsilon)\ln p/E_p$ has a successful dilation there, for each fixed $\epsilon>0$. It follows by Fourier positivity of the autocorrelation of a small centered ball inside the original annulus. The same converse with $\Delta_x$ in place of $E_p$ gives $t_x\sim\ln p/\Delta_x$ along individual slow sequences. Formula (4) yields $L_p/m_p\to1$ along every sequence with $m_p\to\infty$, since a subsequence with $E_p\ge c n$ would have bounded $L_p$. [Pointwise converse](one-multiplicative-pattern-testing-every-unsigned-power-walk-at-a-prime.md#how-many-prescribed-directions-can-always-align)

In particular the deterministic length is bounded over the primes if and only if Lehmer's conjecture holds. Its sharp growing coefficient is

```math
 \limsup_{p\to\infty}\frac{L_p}{F(n)}=\frac{\ln 2}{\mathcal D},
 \qquad \mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha),
```

over nontorsion algebraic units, with the right side zero for $\mathcal D=+\infty$. This follows from (4), boundedness when $E_p\ge cn$, and the corresponding theorem for $m_p$. At each fixed $k$ with $`kH_*>\ln2`$, where $`H_*=\inf_\alpha\ln M(\alpha)`$, the greedy list also ends within $k$ directions at all sufficiently large primes. Indeed $k\ge5$ by Lehmer's degree-ten unit. Choose $\epsilon>0$ so that $k(1-\epsilon)>2$. At marks with $\Delta_x\ge(1-\epsilon)\ln p$ the bound (2) tends to zero with $j=k$. The remaining marks have $r_x\le\exp(O(n/\ln n))$ by the scalar census at this fixed cutoff, and $`\Delta_x\ge n H_*-o(n)`$ uniformly. Substitution in (2) again gives a bound tending to zero. When $`kH_*<\ln2`$ no $k$-set can clear every mark along certain infinite prime sequences. The equality case is open. [Shared thresholds and their converse](one-multiplicative-pattern-testing-every-unsigned-power-walk-at-a-prime.md#choosing-the-same-directions-for-all-multipliers)
