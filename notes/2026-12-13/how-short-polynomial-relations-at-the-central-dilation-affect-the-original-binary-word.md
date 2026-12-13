# How short polynomial relations at the central dilation affect the original binary word

Put $m=\lceil\log_2 p\rceil=2s$ and assume $x$ has order greater than $2m^2$. Write $S_w(x)$ for the binary subset sums on its first $w$ powers, $A=S_s(x)-S_s(x)$, and $z=x^s$. Let $\Delta_w$ be the additive diameter with generators $S_w(x)-S_w(x)$. The step set at twice the width is $A+zA$. Use natural logarithms and put
```math
       L=\ln\Delta_s,\qquad \delta=1-\frac{\ln\Delta_m}{L},
             \qquad Q=\ln p .
```
Consider sequences with $\ln\Delta_m/\ln m\to\infty$. For **every prime** on such a sequence, a nonzero polynomial $F\in\mathbb Z[T]$ of degree $k\ge2$ returning at $z$ satisfies one of two conditions. There is a nontorsion algebraic unit of degree at most $k$ and positive logarithmic Mahler measure at most $`2\ln2\,\delta/(1+\delta)+O(\ln m/\ln\Delta_m+1/m)`$, or
```math
            \ln\|F\|_1\ge [1-(k-1)\delta]L-O(k\ln m).                  \tag{1}
```
The first possibility arises only from an exact characteristic-zero equation. In particular, if $`\ln\|F\|_1=o(\ln\Delta_m)`$, it is always the second inequality that applies. For fixed $k$ the same return then certifies
```math
 \delta\ge\frac1{k-1}-o(1),\qquad
 \frac{\ln |S_m(x)|}{\ln p}\ge
        \frac{I(2\ln2/k)}{\ln2}-o(1),                                   \tag{2}
```
where $`I(H)=v\,\mathop{\mathrm{arctanh}}(v)-H`$ and $v=\sqrt{1-e^{-2H}}$. These assertions include arbitrary signed or integer coefficients with the stated one-norm. The first bound in (2) at $k=2$ permits $\ln\Delta_m=o(L)$.

## The resultant at the specified dilation

The full-width inverse supplies a nontorsion marked unit $\alpha$ of degree $d$ and logarithmic measure $H<\ln2$. The full binary equality partition agrees with its native partition. In the same power basis the native grid at every width $w$ gives $d[\ln\Delta_w+O(\ln(2w))]\ge Q-wH$. The full-width pencil gives $d[\ln\Delta_m-O(\ln m)]\le Q-mH$. In particular $d=o(m/\ln m)$. [Full-width inverse and native grid](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#the-exact-diameter-change-when-the-word-doubles-in-length)

Set $u=(Q-sH)/d$ and $v_0=(Q-mH)/d$. These satisfy $u\le L+O(\ln m)$ and $v_0\ge(1-\delta)L-O(\ln m)$. Dividing the pencil by the half-width grid also gives $`H\le 2\ln2\,\delta/(1+\delta)+O(\ln m/\ln\Delta_m+1/m)`$, since $Q-sH\gg m$. If $F(\alpha^s)\ne0$, the nonzero norm of this algebraic integer is divisible by $p$. The conjugate bounds give $`Q\le d\ln\|F\|_1+ksH`$. Hence
```math
 \ln\|F\|_1\ge (2-k)u+(k-1)v_0\ge[1-(k-1)\delta]L-O(k\ln m).
```
For $k=1$ the lower bound instead follows from the rational-height estimate on the half width. [Linear relations at the dilation](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#a-small-rational-dilation-cannot-account-for-the-large-diameter)

If $F(\alpha^s)=0$ put $E=\mathbb Q(\alpha^s)$, $e=[\mathbb Q(\alpha):E]$, and $\eta=N_{\mathbb Q(\alpha)/E}(\alpha)$. The identity $\eta^s=(\alpha^s)^e$ implies that $\eta$ is a nontorsion unit of absolute logarithmic height $e h(\alpha)$. As $[E:\mathbb Q]\le k$, its logarithmic Mahler measure is at most $[E:\mathbb Q]e h(\alpha)=H$. This proves the alternative.

Furthermore some conjugate of $\alpha$ has modulus at least $2^{1/(4d)}$ by Dimitrov. At that embedding the logarithm of the modulus of $\alpha^s$ is at least $(1/8-o(1))\ln\Delta_m$, by the full-width pencil and $Q=m\ln2+O(1)$. The house of a root of a nonconstant integral polynomial is at most $`1+\|F\|_1`$. Therefore subpower coefficient one-norm excludes the native equation, even when $k$ grows. Now $`d\ln\|F\|_1=o(m)`$, so the norm gives $H\ge(2\ln2-o(1))/k$. The native atom bound and the full partition yield the support conclusion (2). [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975) · [Finite native atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Rational functions giving slow dilations at the same mark

If $F,G$ have degree less than $j$, coefficients of absolute value at most $B\ge1$, and $G(z)\ne0$, put $y=F(z)/G(z)$. Then the diameter $D(y)$ with steps $A+yA$ satisfies, for $j\ge2$,
```math
          \ln D(y)\ge[1-(j-1)\delta]L-\ln(2B)-O(j\ln(2jm)).            \tag{3}
```
Indeed $G(z)A+F(z)A\subset 2B(S_{js}(x)-S_{js}(x))$ by concatenating the signed words on the disjoint blocks. Reduction by the nonzero $G(z)$ is invertible. The larger width has $\ln\Delta_{js}\ge (2-j)u+(j-1)v_0-O(\ln(2js))$, which gives (3).

For instance take any fixed $j\ge2$ and $0<b<1/2$. If $\delta\to0$, then at $B=\lfloor e^{bL}\rfloor$ the formal rational functions $F/G$ described above all give well-defined and **distinct** slopes for distinct rational functions with nonzero formal denominator. Indeed a nonzero denominator or cross product has degree at most $2(j-1)$ and one-norm $O_j(B^2)$. The small-degree unit in the native alternative is excluded by Northcott finiteness and the bound $H\to0$. Inequality (1) excludes every remaining vanishing polynomial of degree at least two; for degree one use the rational-height bound, and a nonzero constant has magnitude below $p$ once $L=o(\ln p)$. This last condition holds along $\delta\to0$: the bound $H\to0$ forces $d\to\infty$, and the full pencil gives $\ln\Delta_m=o(\ln p)$. Thus (3) holds on a copy of a formal rational-function set evaluated at the actual dilation.

There are $\gg_j B^{2j}$ such distinct slopes. One may take ordered pairs of distinct, primitive Eisenstein polynomials of degree exactly $j-1$ with positive leading coefficient. Their coefficient vectors in the positive cube up to $B$ number $\gg_j B^j$: choose an odd leading coefficient, choose the constant twice an odd integer coprime to the leading coefficient, and choose even interior coefficients. The coprime pairs of odd integers in these boxes have positive lower density by Möbius inversion. Irreducibility at two and unique factorization make the ratios distinct. Hence this many slopes simultaneously have log diameter at least $(1-b-o(1))L$. The assertion describes the arithmetic structure of a subset of the slow slopes at a nearly unchanged word.

## The same ordinary growth with opposite relation heights for its dilation

Here is an unconditional comparison at the same primes. Fix a nontorsion algebraic unit $\beta$ of degree $d_0$ and logarithmic Mahler measure $0<H_0<\ln2$. Write
```math
     \delta_0=\frac{H_0}{2\ln2-H_0},\quad
     C_k(y)=\min_{0\ne F\in\mathbb Z[T],\ \deg F\le k,\ F(y)=0\bmod p}
                          \|F\|_1.
```
There are arbitrarily large even widths $m$ at which a positive proportion of primes in the dyad admit two marks $x_1,x_2$, each of order above $p^{1/3}$. Both marks have $|\ln\Delta_s-(\ln m)^2|\le \ln m+\ln\ln m$, both diameter ratios tend to $1-\delta_0$, and both ordinary support exponents $m^{-1}\ln|S_m(x_i)|$ tend to the native binary rate at $\beta$. Put $z_i=x_i^s$. Uniformly for all $1\le k\le m$,
```math
 \begin{aligned}
    \ln C_k(z_2)&=Q/(k+1)+O_\beta(\ln m),
    \\ \ln C_k(z_1)&=
        \begin{cases}
         Q/(k+1)+O_\beta(\ln m),& k\lt d_0,
         \\ \min\{Q/(k+1),\ d_0\delta_0(\ln m)^2\}+O_\beta(\ln m),& k\ge d_0 .
        \end{cases}
 \end{aligned}                                                          \tag{4}
```
In particular at the fixed degree $d_0$, one central dilation satisfies a relation of height $\exp(O_\beta((\ln m)^2))$ while the other needs $p^{1/(d_0+1)+o(1)}$. Taking $\beta$ close to the Mahler infimum places the common diameter ratio close to its sharp supremum.

To construct the two marks, let $t$ be the least common multiple of the orders of the root-of-unity quotients of distinct conjugates of $\beta$, taking one for the empty list. For every sufficiently large prime $q$ choose $n\equiv1\bmod t$ with
```math
              \frac{2\ln2-H_0}{d_0}n=(\ln(2qn))^2+O_\beta(1).
```
A real equality has a solution $n\asymp_\beta(\ln q)^2$ by continuity, and rounding to that congruence changes the discrepancy by a bounded amount. Put $s=qn$, $m=2s$. Take a second prime $q'>q$ with relative difference $O((\ln q)^{-2})$. Then $q'\nmid s$ and $\gcd(s,t)=1$, so $\beta^n$ and $\beta^s$ both generate $\mathbb Q(\beta)$. For $a=q,q'$ consider $\gamma_a^a=\beta$. The unit group and prime-degree norm argument give $[\mathbb Q(\gamma_a):\mathbb Q(\beta)]=a$. Start with primes splitting completely in the fixed normal closure of $\mathbb Q(\beta)$ and remove primes for which $q$ or $q'$ divides $p-1$. Brun–Titchmarsh bounds their proportion in these dyads by $O(1/q)$. The norms of the nonzero $\beta^i-1$ through $i\le2^{m/3}$ exclude a vanishing fraction of primes. At each remaining prime the unique $`q`$th and $`q'`$th roots of one chosen reduction of $\beta$ give $x_1,x_2$. The binary lane partition and the two diameter estimates give the asserted common rates, since $d_0 q'\ln m=o(m)$ and $q'/q=1+O((\ln q)^{-2})$. In particular the predicted half-width log diameter for each mark equals $(\ln m)^2+O_\beta(1)$ before the at most $\ln m+O_\beta(1)$ geometric error. [Two-width diameter estimates and the dyadic prime sieve](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#one-prescribed-diameter-range-retains-the-worst-ordinary-exponent) · [Dusart's prime interval, Proposition 6.8](https://arxiv.org/pdf/1002.0442#page=8)

The first central native lift $y_1=\beta^n$ has degree $d_0$ and log measure $nH_0$. The second $y_2=\gamma_{q'}^s$ generates $\mathbb Q(\gamma_{q'})$: its $`q'`$th power $\beta^s$ generates $\mathbb Q(\beta)$, and Bezout applied to $s,q'$ then recovers $\gamma_{q'}$. Thus it has degree $d_0q'$ and log measure $sH_0$. The least one-norm of a polynomial vanishing at an algebraic unit of degree $d$, over all degrees at most $k\ge d$, lies between its measure $M$ and $2^d M$, by Gauss's lemma and the elementary coefficient bound on its monic minimal polynomial. For $y_1$ this gives the second cap in (4). For $y_2$ the native height bound $e^{sH_0}$ is already much larger than $p^{1/(k+1)}$ whenever $k\ge d_0q'$.

For the modular lower bounds take $X=2^{m-1}$, and at each $k$ put $B_k=X^{1/(k+1)}/m^{10}$. When $B_k\ge1$ enumerate all integral polynomials of degree at most $k$ with coefficients bounded by $B_k$. Their number is at most $(3 B_k)^{k+1}\le X(3/m^{10})^{k+1}$. For each and for both lifts, omit prime divisors of the norm of $F(y_i)$ whenever nonzero. Its absolute logarithm is bounded by $d_0q'\ln((k+1)B_k)+ksH_0=O_\beta(m^2)$, enough to bound the number of dyadic prime divisors by $O_\beta(m)$. The union over all $1\le k\le m$ removes $o(X/\ln X)$ primes. For $B_k<1$ the lower bound $\ln C_k\ge0$ already suffices at the precision in (4). Therefore at every remaining prime each relation below the stated generic threshold comes from a native equation. Conversely ordinary coefficient-box pigeonholing at the $k+1$ powers always gives a nonzero modular relation of one-norm at most $(k+1)\lceil p^{1/(k+1)}\rceil$. This proves (4).

The comparison permits relation heights at the central dilation to vary across almost the entire Dirichlet range with the original binary rate and the double-width diameter ratio fixed asymptotically. The requested uniform positive exponent for the ordinary single word remains open.

## Restricting the conjecture to dilations with maximal relation heights

The second profile in the sense of the mark $z_2$ can also be imposed on **every** sufficiently large even-width dyad. Thus the sharp diameter limsup, its equivalence to Lehmer, and the sharp ordinary support exponent on the narrow diameter range stay the same under the additional restriction
```math
            C_k(x^s)\ge p^{1/(k+1)}/m^{11}\qquad(1\le k\le m).          \tag{5}
```
For each fixed source $\beta$, take a prime $q$ within a relative $O_\beta(1/(\ln m)^2)$ of $(m\ln2-sH_0)/(d_0(\ln m)^2)$ that does not divide $s$. There are at least two possible primes in this window, by applying the short-interval bound twice with successive starting values. At most one divides $s$ because the product of any two exceeds $s$. For $\gamma^q=\beta$ the native central lift $y=\gamma^s$ has degree at least $q$, since $\mathbb Q(\beta,y)=\mathbb Q(\gamma)$ by Bezout and the latter has relative degree $q$. Its absolute logarithmic measure is at least $sH_0/d_0$ by the field degree formula for height. Thus when $k\ge q$ any native equation has one-norm at least $e^{sH_0/d_0}$, far greater than $p^{1/(k+1)}$. For $k<q$ there are no native equations. The simultaneous norm sieve above yields (5) on a positive fraction of this dyad. The other assertions follow by taking fixed sources approaching the respective infima. This restriction concerns the dilation itself; further information on the first $s$ consecutive powers is still needed for (9) of the diameter criterion.

## How much the power field can shrink on the restricted family

Assume (5), $\ln\Delta_m/\ln m\to\infty$, and let the marked unit $\alpha$ of the full-width inverse have degree $d$ and logarithmic measure $H$. Put $d'=[\mathbb Q(\alpha^s):\mathbb Q]$ and $e=d/d'$. The monic minimal polynomial of $\alpha^s$ gives a returning polynomial at the actual $z$, since its substitution by $T^s$ is an integral multiple of the minimal polynomial of $\alpha$. Its log one-norm is at most $d'\ln2+sH/e$. Applying (5) at degree $d'\le d\le m$ gives the explicit inequality
```math
       H\ \ge\ \frac{e}{s}\left[\frac{Q}{d'+1}-d'\ln2-11\ln m\right]. \tag{6}
```
If $d\to\infty$ and $e\ge c\sqrt d$ for a fixed $c>0$, this forces $H\ge2c^2\ln2-o(1)$. Indeed $e Q/(s(d'+1))=(2\ln2+O(1/m))d/(d'(d'+1))$, whose liminf is at least $2c^2\ln2$ also if $d'$ is bounded, in which case the ratio diverges. Both subtractions tend to zero since $e\le d$ and $d\ln m=o(m)$. Combining with the full-width inverse forces a fixed decrease in the log diameter ratio in this case. Thus a sequence tending to ratio one in the generic family must satisfy $e=o(\sqrt d)$ even though $s$ itself is of order $m$. In the sharp example with the second prime radical, $e\le d_0$ indeed remains bounded for the fixed source.
