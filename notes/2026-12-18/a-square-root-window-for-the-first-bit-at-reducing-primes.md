# A square root window for the first bit at reducing primes

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2 p\rceil$, and $r=\lceil\log_2 n\rceil$. Test only $x\in\mathbb F_p^\times$ of order at least $n$ for which two different subsets of $1,x,\ldots,x^{r-1}$ have the same sum. At each length $k+1$ sort the binary words by their sum at $x$. Within each sum form the two-by-two table $A$ of counts according to the first and last bits, and let $l$ be its total. Define the rational number
~~~math
              D_k=\frac{16}{2^{k+1}}\sum_A\frac{(\det A)^2}{l^3},
~~~
summing over positive totals with every row and column total at least $l/16$. One can also include all positive totals.

## A test on individual coefficients

**Theorem.** The following assertions are equivalent.

1. There is a $\delta>0$ such that the first $n$ powers have at least $e^{\delta n}$ distinct ordinary subset sums for every sufficiently large prime and **every** multiplier of order at least $n$.
2. For all sufficiently large fixed integers $L$, on a density-one set of primes, every tested multiplier satisfies
~~~math
                 D_k\ll_L \frac{\ln n}{n}\qquad(k\ge Ln).
                                                                         \tag{1}
~~~
3. For arbitrarily large fixed integers $L$, on a density-one set of primes, every tested multiplier satisfies
~~~math
                   D_k\le n^{-2/3}\qquad(Ln\le k\le 2Ln)                 \tag{2}
~~~
at every sufficiently large prime in that set.

In fact if assertion 1 fails, for **each** sufficiently large fixed $L$ a positive proportion of primes have a tested multiplier with
~~~math
              \max_{Ln\le k\le 2Ln} D_k\ge \frac{c}{L^2\sqrt n}            \tag{3}
~~~
for an absolute $c>0$. Thus any $o_L(n^{-1/2})$ in place of the right side of (2) suffices. Even a bound $D_k\le 1/(L^3\sqrt n)$ suffices along arbitrarily large fixed $L$. The pointwise inequality (2) remains open. The unconditional version below allows $L$ to grow with $n$.

We establish a normal limit for the transition producing (3). A second rational statistic, the decrease in the squared first-bit predictor, has an exact cumulative profile there. The proof of (3) only needs concentration in the window. It makes no claim of a local limit for a given individual $D_k$.

## Information and first-bit predictors

Let $Y_m=\sum_{j=0}^{m-1}B_j x^j$ with independent fair bits. Set $s_m=\mathsf H(Y_m)$ in nats, $s_0=0$, $i_m=s_m-s_{m-1}$, $V_m=\mathbb E(2B_0-1\mid Y_m)$ and $R_m=\mathbb E V_m^2$. Then
~~~math
 i_m=\mathbb E\psi(V_m),\qquad
 \psi(u)=\tfrac12\big((1+u)\ln(1+u)+(1-u)\ln(1-u)\big),
 \qquad u^2/2\le\psi(u)\le u^2 .
~~~
Indeed conditioning on the first bit leaves a translated and scaled shorter sum. Both $i_m,R_m$ decrease by data processing. For the [conditional covariance coefficients](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md#the-mass-and-its-location),
~~~math
           i_j/64\le\sum_{k\ge j}D_k\le 2i_j,\qquad D_j\le2i_j .          \tag{4}
~~~
The other rational statistic is $J_k=R_k-R_{k+1}\ge0$. A fiber of $u$ words starting with zero and $v$ starting with one contributes $(u-v)^2/(2^m(u+v))$ to $R_m$. Since $R_m\to0$, its tail $\sum_{k\ge m}J_k$ is exactly $R_m$. Consequently (1) through (3) also hold with $J_k$ in place of $D_k$.

## Reduction clips the information at the log prime

Write $Y_m^\alpha$ for the sum at an algebraic unit $\alpha$ of degree $d$, $H=\ln M(\alpha)$, $\mu_m$ for its law and
~~~math
              Z_m=-\ln\mu_m(Y_m^\alpha),\qquad s_m^\alpha=\mathbb E Z_m .
~~~
Use a reduction $x$ of $\alpha$ and the same bits to define $\widetilde Z_m$ for the modular law. Let $A_m$ denote the total probability of other native endpoints having the same reduction as $Y_m^\alpha$. Thus
~~~math
            e^{-\widetilde Z_m}=e^{-Z_m}+A_m.
~~~

First fix $\alpha$ and a constant $C$. In a dyad $X<p<2X$ with $X$ a power of two, off $o(X/\ln X)$ primes, at all reductions and for all $1\le m\le Cn$,
~~~math
                   \mathbb E A_m\le n^b/p                               \tag{5}
~~~
for example with $b=6$. To see this, two distinct native values can merge only at a prime dividing a nonzero norm of size at most $m^d e^{(m-1)H}$. For each pair there are $O_{\alpha,C}(1)$ such primes in the dyad and at most $d$ roots per prime. Weight by the product of the two probabilities and sum over pairs, roots, primes and widths. The sum is $O_{\alpha,C}(n)$, proving (5) by Markov. This refines the [fixed-source entropy profile](../2026-12-13/where-the-primitive-return-span-mass-goes-at-reducing-primes.md#an-entropy-profile-from-the-norms-of-pairs).

The same statement holds simultaneously for all the irreducible factors other than $T$ of nonzero polynomials of width at most $r$ with coefficients $0,\pm1$, with $b=10$. Remove monomials and adjust signs so the polynomials are monic units. There are at most $r3^r$ factors, $d\le r$ and $H\le(\ln r)/2$ by Jensen and Parseval. This costs at most $O_C(r^2 3^r n\ln(2r))$ in the sum. The proof still applies if $C$ grows as any fixed power of $\ln n$.

For $t>0$ the event $\widetilde Z_m>\min(Z_m,Q)+t$ has probability at most $e^{-t}$ since there are only $p$ residues and $\widetilde Z_m\le Z_m$. The opposite error greater than $t$ forces $A_m>(e^t-1)/p$. By (5) its probability is at most $n^b/(e^t-1)$. Integrating gives, uniformly on the indicated sets,
~~~math
     \|\widetilde Z_m-\min(Z_m,Q)\|_2\ll\ln n,\qquad
     s_m=\mathbb E\min(Z_m,Q)+O(\ln n).                                  \tag{6}
~~~

## When exponential growth holds

A tested multiplier comes from one of the short factors in (5). It cannot come from a cyclotomic factor. Indeed its order would divide the cyclotomic index $a$ and hence $r\ge\varphi(a)\ge\sqrt{a/2}\ge\sqrt{n/2}$, impossible for large $n$.

Assertion 1 implies $H\gg1$ for all nontorsion units. For each fixed unit there are eligible reductions at arbitrarily large primes, while the [embedding bound](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale) bounds the log support above by $nH+d\ln(2+4n)$. The eligible reductions may be obtained by taking split primes and excluding small orders as below. Conversely a uniform positive lower bound on $H$ implies assertion 1 by the [all-prime inverse estimate (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability).

The [native entropy lower bound](the-fourth-moment-deficit-and-the-covariance-window-at-a-fixed-left-end.md#recovering-a-unit-from-a-small-interval-sum) and [binary variance inequality](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md) give
~~~math
        s_m^\alpha\ge m\psi(\sqrt{1-e^{-2H}}),\qquad
        \mathop{\mathrm{Var}}Z_m\le2s_m^\alpha .                            \tag{7}
~~~
For $L$ sufficiently large and $m=\lfloor Ln/2\rfloor$ we have $s_m^\alpha\ge 2Q$. Thus $`\mathbb E(Q-Z_m)_+\le\mathop{\mathrm{Var}} Z_m/(s_m^\alpha-Q)\le4`$. From (6) we get $Q-s_m\ll\ln n$. For $k\ge Ln$, $i_k\le(Q-s_m)/(k-m)$, proving (1) by (4). Assertion 2 implies assertion 3.

Unconditionally the [Dobrowolski bound](https://arxiv.org/pdf/1211.3110#page=2) and bounded-degree finiteness give $H\gg(\ln\ln r/\ln r)^3$ for all these units at large $r$. Thus the same proof gives $D_k\ll(\ln n)/(Ln)$ for
~~~math
             L=\left\lceil C_0(\ln r/\ln\ln r)^3\right\rceil,\qquad
             k\ge Ln
~~~
on a density-one set, with $C_0$ sufficiently large. Any prescribed integer $r=r(n)\to\infty$ no larger than $\lceil\log_2 n\rceil$ works throughout the theorem, including the converse below.

## A central limit theorem for the native word

Now fix a nontorsion algebraic unit. Write $h=\lim s_m^\alpha/m$ and $`\sigma_m=\sqrt{\mathop{\mathrm{Var}}Z_m}`$. By (7) and the embedding bound, $0<h\le H$. There is $v\in[0,2h]$ such that
~~~math
 \begin{aligned}
       s_m^\alpha&=mh+O_\alpha(\ln(2m)),
       \\ \sigma_m&=\sqrt{mv}+O_\alpha(\ln(2m)),
       \\ (Z_m-mh)/\sqrt m&\ \Longrightarrow\ \mathcal N(0,v).
 \end{aligned}                                                          \tag{8}
~~~
Variance zero means a point mass. No positive variance assumption is made.

For two consecutive blocks of lengths $a,b$ the independent block informations satisfy
~~~math
             Z_{a+b}=Z_a+Z'_b-E,\qquad E\ge0,\qquad
                      \|E\|_2\ll_\alpha\ln(2(a+b)).
~~~
Indeed $E$ is the negative log conditional probability of that pair of native endpoints given their combined endpoint. There are at most $(2(a+b)+1)^d$ compatible pairs. For two pairs let $D$ be the difference of their second endpoints. At each conjugate $z$ with $|z|\le1$, $|D(z)|\le b$. For $|z|>1$ compute it from the first endpoints divided by $z^a$, giving $|D(z)|\le a$. Distinct second endpoints are at distance at least one in the maximum conjugate norm by integrality, and the first endpoint is then determined. The stated bound follows by packing balls of radius $1/2$ in real dimension $d$. The conditional mean of $e^E$ equals the number of compatible pairs, giving the claimed norm estimate.

Taking expectations and iterating at dyadic doubles gives the first estimate in (8) by subadditivity. By the triangle inequality for centered variables,
~~~math
       |\sigma_{a+b}-(\sigma_a^2+\sigma_b^2)^{1/2}|
                                \ll_\alpha\ln(2(a+b)).
~~~
For each $a$, $c_a=\lim_{j\to\infty}2^{-j/2}\sigma_{2^j a}$ exists since the successive differences are summable, and $|c_a-\sigma_a|\ll_\alpha\ln(2a)$. Applying the inequality to $2^j a,2^j b$ gives $c_{a+b}^2=c_a^2+c_b^2$. Thus $c_a^2=av$, with $v\le2h$ by (7).

Split a word of length $m$ into $\lfloor m^{1/4}\rfloor$ almost equal blocks. Successive joins cost $O_\alpha(m^{1/4}\ln m)=o(\sqrt m)$ in $L^2$. The sum of independent centered block informations has variance $mv+o(m)$. The [exponential tails for binary information](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md) give third absolute centered moment $O(l^{3/2})$ for a block of length $l$, by integration using $s_l^\alpha\le l\ln2$. The sum of these third moments is $o(m^{3/2})$. Lyapunov's central limit theorem proves (8) for $v>0$, and the variance bound suffices for $v=0$.

## The transition of the first bit

For real $a$ let
~~~math
 m(a)=\left\lfloor\frac{Q+a\sqrt Q}{h}\right\rfloor,\qquad
 G\sim\mathcal N(0,v/h),\qquad P(a)=\Pr(a+G<0).
~~~
Take primes satisfying (5) for this fixed unit with $C>2/h$. For each fixed $a$, (6) and (8) give
~~~math
 \frac{\widetilde Z_{m(a)}-Q}{\sqrt Q}
        \Longrightarrow\min(a+G,0),\qquad
 \frac{s_{m(a)}-Q}{\sqrt Q}\longrightarrow\mathbb E\min(a+G,0).           \tag{9}
~~~
Convergence of means follows from the bounded second moments after scaling. Since $i_m$ decreases, the two difference quotients with steps $\pm\epsilon$ in $a$ bound $i_{m(a)}/h$ in the limit. The derivative of the limiting mean is $P(a)$ wherever $\Pr(a+G=0)=0$. Therefore at every such $a$,
~~~math
                        i_{m(a)}\longrightarrow hP(a).                   \tag{10}
~~~
This includes all $a\ne0$ and includes zero when $v>0$.

There is also an exact limit for $R_m$. Let $U_m=\mathbb E(2B_0-1\mid Y_m^\alpha)$ on one infinite tape. For $j\le m$ we have $\mathbb E(U_j\mid Y_m^\alpha)=U_m$ by independence of the suffix. Thus $\mathbb E(U_j-U_m)^2=\mathbb E U_j^2-\mathbb E U_m^2$ and the sequence converges in $L^2$ to $U_\infty$. Write $q=\mathbb E U_\infty^2$. We have $\mathbb E\psi(U_\infty)=h$ by decreasing native increments, so $h\le q\le 2h$.

For $m=m(a)$ and the exponent $b$ of (5) put
~~~math
             E_m=\{Z_m\le Q-(b+3)\ln n\}.
~~~
Jointly with $U_\infty$, $(Z_m-Q)/\sqrt Q$ converges in law to $a+G$ independent of $U_\infty$. Indeed first use $U_j$ at a fixed prefix. Removing that prefix changes $Z_m$ by $O_{\alpha,j}(\ln m)$ in $L^2$ by the two-block estimate, leaving the independent suffix. Then let $j\to\infty$. In particular $\mathbb E[\mathbf1_{E_m}\psi(U_m)]\to hP(a)$ at the continuity points above.

The reduced predictor is the average of native predictors over endpoints in one residue. Thus on $E_m$,
~~~math
      |V_m-U_m|\le 2 A_m e^{Z_m}\le 2 A_m p n^{-b-3}.
~~~
The expected error there tends to zero by (5). Uniform continuity of $\psi$ and (10) imply $\mathbb E[\mathbf1_{E_m^c}\psi(V_m)]\to0$. Using $\psi(u)\ge u^2/2$ gives
~~~math
           V_m-\mathbf1_{E_m}U_\infty\longrightarrow0\text{ in }L^2,
           \qquad
           \sum_{k\ge m(a)}J_k=R_{m(a)}\longrightarrow qP(a).             \tag{11}
~~~
Thus the fall in the tail is Gaussian on this scale, with a step when $v=0$. In that case (6) and (8) even give the two one-sided limits whenever the absolute displacement from $Q/h$ divided by $\ln Q$ tends to infinity and the length stays comparable to $Q$. For a displacement $w$ in that range use chords of length $\lfloor |w|/2\rfloor$ on the same side, since the mean differs from $\min(mh,Q)$ by $O_\alpha(\ln Q)$.

## Forcing a large individual coefficient

Let $j_-=m(-10)$ and $j_+=m(10)$. Since $`\mathop{\mathrm{Var}}G\le2`$, the Gaussian exponential bound gives $P(10)\le e^{-25}$ and $P(-10)\ge1-e^{-25}$, also for the point mass. From (4) and (10), at sufficiently large reducing primes satisfying (5),
~~~math
            \sum_{j_-\le k\lt j_+}D_k\ge
                 i_{j_-}/64-2i_{j_+}\ge h/100 .
~~~
The same lower bound follows for $J_k$ by (11). There are at most $21\sqrt Q/h$ indices here. Consequently some individual coefficient in each case is at least $h^2/(2100\sqrt Q)$.

Suppose now that assertion 1 fails. The log measures $H$ of nontorsion units then come arbitrarily close to zero. In fact these log measures are dense on the positive axis under this hypothesis. For a unit $\beta$, if a positive power $\beta^j$ has smaller degree, replace $\beta$ by its relative norm to $\mathbb Q(\beta^j)$. The new unit has smaller degree, is nontorsion since it is a root of unity times $\beta^{[\mathbb Q(\beta):\mathbb Q(\beta^j)]}$, and has no greater log measure. The last assertion follows by grouping the conjugates in the norm and using $\ln^+|\prod z_i|\le\sum\ln^+|z_i|$. Iterate to a unit whose powers retain the degree. Its positive powers multiply the log measure exactly by their exponent. The starting log measure can be arbitrarily small, proving density.

For any sufficiently large fixed $L$, choose one such unit $\alpha$ with
~~~math
                    0.65\ln2/L \lt H<0.70\ln2/L .
~~~
By (7), $H-O(H^2)\le h\le H$. Thus $0.60\ln2/L<h<0.70\ln2/L$ and the whole interval from $j_-$ to $j_+$ lies in $[Ln,2Ln]$ for large primes. This unit has a fixed binary collision, since the native log support is at most $mH+d\ln(2+4m)<m\ln2$ for large $m$. It therefore gives a collision within the first $r$ sites for all sufficiently large primes.

Primes splitting completely in the normal closure have positive density by Chebotarev. Of these, the primes with a reduction of order below $n$ in the dyad divide one of the nonzero norms of $\alpha^j-1$ for $1\le j\le n$. Their number is polynomial in $n$ since each log absolute norm is at most $jH+d\ln2$. The exclusions in (5) have density zero. Thus (3) holds on a positive proportion of primes, for example with $c=10^{-5}$. This contradicts assertion 3 and finishes the proof.
